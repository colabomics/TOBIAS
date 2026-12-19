"""Integration checks for ACCESSCorrect with real FASTA, BED and bigWig files."""

import argparse
import subprocess
import sys

import numpy as np
import pyBigWig
import pysam
import pytest

from tobias.parsers import add_accesscorrect_arguments
from tobias.tools.accesscorrect import run_accesscorrect
from tobias.utils.signals import tobias_footprint_array


def inputs(tmp_path, counts, seq=None, bed=None):
    signal = tmp_path / "edits.bw"
    with pyBigWig.open(str(signal), "w") as bw:
        bw.addHeader([("chr1", len(counts))])
        positions = [i for i, count in enumerate(counts) if count is not None]
        bw.addEntries("chr1", positions, values=[float(counts[i]) for i in positions], span=1)
    peaks = tmp_path / "peaks.bed"
    peaks.write_text(bed or f"chr1\t0\t{len(counts)}\n")
    args = ["--signal", str(signal), "--peaks", str(peaks), "--outdir", str(tmp_path)]
    if seq:
        genome = tmp_path / "genome.fa"
        genome.write_text(">chr1\n" + seq + "\n")
        pysam.faidx(str(genome))
        args.extend(["--genome", str(genome)])
    return args


def run(args, *options):
    parser = add_accesscorrect_arguments(argparse.ArgumentParser())
    run_accesscorrect(parser.parse_args(args + list(options)))


def read(tmp_path, track):
    with pyBigWig.open(str(tmp_path / f"edits_{track}.bw")) as bw:
        return np.array(bw.values("chr1", 0, bw.chroms()["chr1"]))


def test_cli_and_signed_footprint(tmp_path):
    seq = "ATCG" * 250
    raw = [0, 0, 10, 10] * 250
    raw[490:510] = [0] * 20
    args = inputs(tmp_path, raw, seq, "chr1\t300\t700\n")
    subprocess.run(
        [sys.executable, "-m", "tobias.TOBIAS", "ACCESSCorrect", *args, "--norm-off", "--cores", "2"],
        check=True,
        timeout=90,
    )
    obs = read(tmp_path, "uncorrected")
    np.testing.assert_array_equal(obs[200:800], raw[200:800])
    assert np.isnan(obs[199]) and np.isnan(obs[800])
    assert read(tmp_path, "expected")[498] == pytest.approx(8)
    corrected = read(tmp_path, "corrected")
    assert corrected[498] == pytest.approx(-8)
    assert corrected[502] < 0 and corrected[350] == 0
    assert corrected[500] == 0  # A at the centre
    scores = tobias_footprint_array(np.nan_to_num(corrected), 10, 30, 20, 50)
    assert scores[500] == scores.max() > scores[350]


@pytest.mark.parametrize("matrix", ["PWM", "DWM"])
def test_oriented_bias_and_strand_sums(tmp_path, matrix):
    left = "AACAAATCAA" * 10
    seq = left + left.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    counts = [0, 0, 1, 0, 0, 0, 0, 9, 0, 0] * 10
    args = inputs(tmp_path, counts + counts[::-1], seq)
    run(args, "--score-mat", matrix, "--k-flank", "1", "--split-strands", "--norm-off")
    forward = read(tmp_path, "bias_forward")
    reverse = read(tmp_path, "bias_reverse")
    assert forward[7] > forward[2] > 0
    assert np.all(forward[len(left) :] == 0)
    np.testing.assert_allclose(forward, reverse[::-1])
    assert read(tmp_path, "uncorrected_reverse")[-8] == 9
    run(args, "--score-mat", matrix, "--k-flank", "1", "--norm-off")
    for track in ("bias", "uncorrected", "expected", "corrected"):
        np.testing.assert_allclose(
            read(tmp_path, track),
            read(tmp_path, track + "_forward") + read(tmp_path, track + "_reverse"),
        )


def test_opportunity_mask_preserves_explicit_zero(tmp_path):
    args = inputs(tmp_path, [6, None, 0, 0, 0, 6], "CCCANC")
    run(args, "--norm-off", "--missing", "mask")
    np.testing.assert_allclose(read(tmp_path, "expected"), [4, 0, 4, 0, 0, 4])
    run(args, "--norm-off", "--missing", "zero")
    np.testing.assert_allclose(read(tmp_path, "expected"), [3, 3, 3, 0, 0, 3])


def test_count_only_nested_peaks_and_normalization(tmp_path):
    args = inputs(tmp_path, [2] * 15, bed="chr1\t5\t8\nchr1\t2\t12\nchr1\t3\t4\n")
    run(args, "--extend", "0", "--track-off", "bias")
    observed = read(tmp_path, "uncorrected")
    np.testing.assert_allclose(observed[2:12], 1e6)
    assert np.isnan(observed[1]) and np.isnan(observed[12])
    np.testing.assert_array_equal(read(tmp_path, "corrected")[2:12], 0)
    assert not (tmp_path / "edits_bias.bw").exists()


def test_zero_counts_and_chromosome_ends(tmp_path):
    args = inputs(tmp_path, [0] * 10, "CGATNCGAGC")
    run(args)
    for track in ("uncorrected", "expected", "corrected"):
        np.testing.assert_array_equal(read(tmp_path, track), np.zeros(10))


@pytest.mark.parametrize(
    "counts,seq,reason",
    [
        ([0, -1, 0], "ACG", "nonnegative"),
        ([0, 0.5, 0], "ACG", "integer"),
        ([1, 0, 0], "ACG", "Non-C/G"),
        ([0, 1, 0], "ACGG", "disagree"),
    ],
)
def test_reject_invalid_input(tmp_path, counts, seq, reason):
    args = inputs(tmp_path, counts, seq)
    with pytest.raises(SystemExit, match=reason):
        run(args)
    assert not list(tmp_path.glob("edits_*.bw"))


def test_invalid_halo_does_not_replace_existing_output(tmp_path):
    args = inputs(tmp_path, [1, 0, 2, 0, 0], "AACGT", bed="chr1\t2\t4\n")
    existing = tmp_path / "edits_corrected.bw"
    existing.write_bytes(b"previous file")
    with pytest.raises(SystemExit, match="Non-C/G"):
        run(args)
    assert existing.read_bytes() == b"previous file"
    assert not (tmp_path / "edits_expected.bw").exists()


def test_separate_training_regions_and_peak_depth(tmp_path):
    seq = "AACAAATCAA" * 20
    counts = [0, 0, 1, 0, 0, 0, 0, 9, 0, 0] * 10 + [0, 0, 4, 0, 0, 0, 0, 4, 0, 0] * 10
    args = inputs(tmp_path, counts, seq, "chr1\t100\t200\n")
    training = tmp_path / "training.bed"
    training.write_text("chr1\t0\t100\n")
    run(args, "--regions-in", str(training), "--extend", "0", "--k-flank", "1")
    assert read(tmp_path, "bias")[107] > read(tmp_path, "bias")[102]
    assert np.nansum(read(tmp_path, "uncorrected")) == pytest.approx(1e7)


def test_chunk_boundary_and_parallel_consistency(tmp_path):
    raw = np.arange(50100) % 7
    args = inputs(tmp_path, raw)
    run(args, "--window", "11", "--norm-off")
    expected = read(tmp_path, "expected")
    corrected = read(tmp_path, "corrected")
    assert expected[49999] == pytest.approx(raw[49994:50005].mean())
    assert expected[50000] == pytest.approx(raw[49995:50006].mean())
    run(args, "--window", "11", "--norm-off", "--cores", "2")
    np.testing.assert_array_equal(read(tmp_path, "corrected"), corrected)
