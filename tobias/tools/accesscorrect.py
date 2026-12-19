"""DddSs editing bias correction for per-base ACCESS-ATAC counts."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, nullcontext
from functools import partial
from itertools import islice
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyBigWig
import pysam

from tobias.parsers import add_accesscorrect_arguments
from tobias.utils.logger import TobiasLogger
from tobias.utils.regions import RegionList
from tobias.utils.sequences import SequenceMatrix, nuc_to_num
from tobias.utils.utilities import check_cores


TRACKS = ("uncorrected", "bias", "expected", "corrected")
# Numeric bases in tobias.utils.sequences are A, T, C, G, N.
COMPLEMENT = np.array([1, 0, 3, 2, 4], dtype=np.int64)


def _regions(path, sizes, extend=0):
    """Merge overlaps, including contained peaks, in bigWig header order."""
    order = {chrom: i for i, chrom in enumerate(sizes)}
    intervals = []
    for region in RegionList().from_bed(path):
        chrom = region.chrom
        if chrom not in sizes or region.end > sizes[chrom]:
            raise ValueError(f"BED interval outside the signal reference: {region}")
        intervals.append((chrom, max(0, region.start - extend), min(sizes[chrom], region.end + extend)))
    if not intervals:
        raise ValueError(f"No intervals in {path}")
    merged = []
    for chrom, start, end in sorted(intervals, key=lambda r: (order[r[0]], r[1])):
        if merged and chrom == merged[-1][0] and start < merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(end, merged[-1][2]))
        else:
            merged.append((chrom, start, end))
    return merged


def _batches(regions, limit=50000):
    """Bound the number of output bases and open files per task."""
    batch, length = [], 0
    for chrom, start, end in regions:
        for left in range(start, end, limit):
            right = min(left + limit, end)
            batch.append((chrom, left, right))
            length += right - left
            if length >= limit:
                yield batch
                batch, length = [], 0
    if batch:
        yield batch


def _map(pool, func, regions, cores):
    batches = _batches(regions)
    if pool is None:
        yield from map(func, batches)
    else:
        # Keep the number of completed, unwritten bigWig chunks bounded.
        while group := list(islice(batches, 2 * cores)):
            yield from pool.map(func, group)


def _counts(bw, chrom, start, end, missing):
    data = np.asarray(bw.values(chrom, start, end, numpy=True), dtype=float)
    if data.size == 0:  # pyBigWig can return an empty array for an empty file
        data = np.full(end - start, np.nan)
    valid = ~np.isnan(data)
    data[~valid] = 0
    if not np.all(np.isfinite(data)) or np.any(data < 0) or np.any(data != np.floor(data)):
        raise ValueError(f"Expected nonnegative integer edit counts in {chrom}:{start}-{end}")
    if missing == "zero":
        valid[:] = True
    return data, valid


def _strands(fasta, chrom, start, end, flank, counts, valid):
    """Orient both C>T and G>A contexts around a cytosine, without a cut shift."""
    if fasta is None:
        yield "both", None, valid
        return
    left, right = start - flank, end + flank
    sequence = nuc_to_num(fasta.fetch(chrom, max(0, left), right))
    pad_left = max(0, -left)
    sequence = np.pad(sequence, (pad_left, right - left - len(sequence) - pad_left), constant_values=4)
    bases = sequence[flank : flank + len(counts)]
    invalid = (counts > 0) & (bases != 2) & (bases != 3)
    if invalid.any():
        pos = start + np.flatnonzero(invalid)[0]
        raise ValueError(
            f"Non-C/G edit at {chrom}:{pos} (0-based). Check the genome "
            "and use unshifted, unextended edit counts."
        )
    yield "forward", sequence, valid & (bases == 2)
    yield "reverse", COMPLEMENT[sequence[::-1]], valid & (bases == 3)


def _estimate(batch, args):
    """Compare edit-weighted contexts with local opportunities on each strand."""
    k = args.k_flank
    model = SequenceMatrix.create(2 * k + 1, args.score_mat) if args.genome else None
    total = 0
    with (
        pyBigWig.open(args.signal) as bw,
        pysam.FastaFile(args.genome) if args.genome else nullcontext() as fasta,
    ):
        for chrom, start, end in batch:
            counts, valid = _counts(bw, chrom, start, end, args.missing)
            total += counts.sum()
            if model is None:
                continue
            for strand, seq, mask in _strands(fasta, chrom, start, end, k, counts, valid):
                if strand == "reverse":
                    mask = mask[::-1]
                    signal = counts[::-1]
                else:
                    signal = counts
                # Discard incomplete contexts symmetrically from both samples.
                positions = np.flatnonzero(mask & (_rolling_sum(seq == 4, 2 * k + 1)[k:-k] == 0))
                if not len(positions):
                    continue
                weight = signal[positions].mean()
                if weight == 0:
                    continue
                for i in positions:
                    context = seq[i : i + 2 * k + 1]
                    model.add_background(context, weight)
                    if signal[i]:
                        model.add_sequence(context, signal[i])
    return total, model


def _rolling_sum(data, width):
    """Use truncated windows at chromosome ends, including the current base."""
    sums = np.empty(len(data) + 1)
    sums[0] = 0
    np.cumsum(data, dtype=float, out=sums[1:])
    left = np.arange(len(data)) - width // 2
    return sums[np.minimum(left + width, len(data))] - sums[np.maximum(left, 0)]


def _correct(counts, bias, window):
    """Distribute local edits by bias and rescale positive residuals as in ATACorrect."""
    observed_sum = _rolling_sum(counts, window)
    bias_sum = _rolling_sum(bias, window)
    expected = np.divide(observed_sum * bias, bias_sum, out=np.zeros_like(bias), where=bias_sum > 0)
    residual = counts - expected
    # Avoid amplifying floating-point noise in locally constant tracks.
    residual[np.isclose(residual, 0, atol=1e-10)] = 0
    positive = _rolling_sum(np.maximum(residual, 0), window)
    negative = _rolling_sum(np.maximum(-residual, 0), window)
    scale = np.divide(
        observed_sum - negative, positive, out=np.ones_like(positive), where=positive > 1e-10
    )
    above = residual > 0
    residual[above] *= np.maximum(1, scale[above])
    return expected, residual


def _score_batch(batch, args, model, factor):
    results = []
    with (
        pyBigWig.open(args.signal) as bw,
        pysam.FastaFile(args.genome) if args.genome else nullcontext() as fasta,
    ):
        sizes = bw.chroms()
        k = args.k_flank
        for chrom, start, end in batch:
            # Two rolling operations need two half-windows of real context.
            left = max(0, start - args.window)
            right = min(sizes[chrom], end + args.window)
            keep = slice(start - left, end - left)
            counts, valid = _counts(bw, chrom, left, right, args.missing)
            tracks = {}
            for strand, seq, mask in _strands(fasta, chrom, left, right, k, counts, valid):
                weights = mask.astype(float)
                if model is not None:
                    scores = model.score_sequence(seq)[k:-k]
                    if strand == "reverse":
                        scores = scores[::-1]
                    # Matrix scores are log2 ratios. Missing flanks get neutral weight.
                    weights[mask] = np.exp2(np.nan_to_num(scores[mask], nan=0.0))
                observed = counts * mask
                expected, corrected = _correct(observed, weights, args.window)
                for name, values in zip(TRACKS, (observed, weights, expected, corrected)):
                    if name in args.track_off:
                        continue
                    key = (name, strand if args.split_strands else "both")
                    values = values[keep] * (1 if name == "bias" else factor)
                    if not np.isfinite(values).all():
                        raise ValueError(f"Invalid {name} values at {chrom}:{start}-{end}")
                    tracks[key] = tracks.get(key, 0) + values
            results.append((chrom, start, tracks))
    return results


def _run(args, logger):
    if args.extend < 0 or args.window < 2 or args.cores < 1 or not 1 <= args.k_flank <= 12:
        raise ValueError("Use --extend >= 0, --window >= 2, --cores >= 1 and --k-flank 1 to 12")
    if not args.genome:
        if args.split_strands or args.regions_in:
            raise ValueError("--split-strands and --regions-in require --genome")
        logger.warning(
            "No --genome supplied. Using a uniform local background across bases. "
            "This mode does not correct C/G availability or DddSs sequence bias."
        )
    args.cores = check_cores(args.cores, logger)
    prefix = args.prefix or Path(args.signal).stem
    if prefix in (".", "..") or Path(prefix).name != prefix:
        raise ValueError("Use --outdir for the output directory and a file name for --prefix")
    outdir = Path(args.outdir)
    strands = ("forward", "reverse") if args.split_strands else ("both",)
    outputs = {
        (name, strand): outdir
        / ("_".join([prefix, name] + ([] if strand == "both" else [strand])) + ".bw")
        for name in TRACKS
        if name not in args.track_off
        for strand in strands
    }
    if not outputs:
        raise ValueError("At least one output track is required")
    inputs = {Path(p).resolve() for p in (args.signal, args.genome, args.peaks, args.regions_in) if p}
    if inputs.intersection(path.resolve() for path in outputs.values()):
        raise ValueError("Output would overwrite an input file. Choose another --prefix")
    logger.output_files(outputs.values())
    with pyBigWig.open(args.signal) as bw:
        if not bw.isBigWig():
            raise ValueError("--signal must be a bigWig")
        sizes = bw.chroms()
        peaks = _regions(args.peaks, sizes)
        training = _regions(args.regions_in, sizes) if args.regions_in else peaks
        output = _regions(args.peaks, sizes, args.extend) if args.extend else peaks
        peak_total = None
        if args.regions_in:
            peak_total = sum(
                _counts(bw, *region, args.missing)[0].sum()
                for batch in _batches(peaks)
                for region in batch
            )
    if args.genome:
        with pysam.FastaFile(args.genome) as fasta:
            lengths = dict(zip(fasta.references, fasta.lengths))
            for chrom in {r[0] for r in peaks + training}:
                if lengths.get(chrom) != sizes[chrom]:
                    raise ValueError(f"FASTA and bigWig disagree on chromosome {chrom}")

    with ExitStack() as stack:
        pool = None
        if args.cores > 1:
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=args.cores))
        logger.info("Counting edits and estimating the editing background")
        model, total = None, 0
        for count, part in _map(pool, partial(_estimate, args=args), training, args.cores):
            total += count
            if model is None:
                model = part
            elif part is not None:
                model.add_counts(part)
        if peak_total is None:
            peak_total = total
        if model is not None:
            if model.no_bias == 0:
                logger.warning("No edits with complete sequence contexts. Using equal C/G weights.")
            model.prepare_mat()
        factor = 1.0 if args.norm_off or not peak_total else 1e7 / peak_total
        logger.stats(f"Edits in peaks: {peak_total:g}, normalization factor: {factor:g}")
        logger.info(f"Correcting {len(output)} merged regions")
        outdir.mkdir(parents=True, exist_ok=True)
        # Do not leave plausible-looking truncated tracks after validation errors.
        tmp = Path(stack.enter_context(TemporaryDirectory(dir=outdir)))
        with ExitStack() as files:
            writers = {}
            for key, path in outputs.items():
                writer = files.enter_context(pyBigWig.open(str(tmp / path.name), "w"))
                writer.addHeader(list(sizes.items()))
                writers[key] = writer
            task = partial(_score_batch, args=args, model=model, factor=factor)
            for batch in _map(pool, task, output, args.cores):
                for chrom, start, tracks in batch:
                    for key, values in tracks.items():
                        writers[key].addEntries(chrom, start, values=values.tolist(), span=1, step=1)
        for path in outputs.values():
            (tmp / path.name).replace(path)


def run_accesscorrect(args):
    logger = TobiasLogger("ACCESSCorrect", args.verbosity)
    logger.begin()
    logger.arguments_overview(add_accesscorrect_arguments(argparse.ArgumentParser()), args)
    try:
        _run(args, logger)
    except (ValueError, OSError, RuntimeError) as exc:
        raise SystemExit(f"ACCESSCorrect: {exc}") from exc
    logger.end()
