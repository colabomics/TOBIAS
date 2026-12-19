TOBIAS - Transcription factor Occupancy prediction By Investigation of ATAC-seq Signal 
=======================================


[![PyPI Version](https://img.shields.io/pypi/v/tobias.svg?style=plastic)](https://pypi.org/project/tobias/)
[![PyPI download month](https://img.shields.io/pypi/dm/tobias.svg?style=plastic)](https://pypi.python.org/pypi/tobias/)
[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=plastic)](http://bioconda.github.io/recipes/tobias/README.html)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg?style=plastic)](https://GitHub.com/loosolab/TOBIAS/graphs/commit-activity)
[![publication](https://img.shields.io/badge/Publication-NatComm-blue.svg?style=plastic)](https://doi.org/10.1038/s41467-020-18035-1)

Introduction 
------------

ATAC-seq (Assay for Transposase-Accessible Chromatin using high-throughput sequencing) is a sequencing assay for investigating genome-wide chromatin accessibility. The assay applies a Tn5 Transposase to insert sequencing adapters into accessible chromatin, enabling mapping of regulatory regions across the genome. Additionally, the local distribution of Tn5 insertions contains information about transcription factor binding due to the visible depletion of insertions around sites bound by protein - known as _footprints_. 

**TOBIAS** is a collection of command-line bioinformatics tools for performing footprinting analysis on ATAC-seq data, and includes:

<img align="right" width=150 src="/figures/tobias.png">

- Correction of Tn5 insertion bias
- Calculation of footprint scores within regulatory regions
- Estimation of bound/unbound transcription factor binding sites
- Visualization of footprints within and across different conditions

For information on each tool, please see the [wiki](https://github.com/loosolab/TOBIAS/wiki/).

Although TOBIAS was originally developed for bulk experiments, it can also be applied to single-cell resolution data. To do that, we recommend generating individual pseudobulk BAM files from scATAC-seq cell type clusters. This can be done using the [sc-framework](https://github.com/loosolab/SC-Framework), which also contains a [notebook](https://github.com/loosolab/SC-Framework/blob/main/atac_analysis/notebooks/0A_tobias.ipynb) specifically designed for scATAC-seq TOBIAS analyses. It is important to note that the quality of the single cells and the cell clustering is paramount for achieving a clean footprinting analysis. Therefore, we recommend using [PEAKQC](https://github.com/loosolab/PEAKQC) for cell quality assessment beforehand.

Installation
------------
TOBIAS is written as a python package and can be quickly installed via pip:
```bash
$ pip install tobias
```

TOBIAS is also available as a conda package on the Bioconda channel:
```bash
$ conda install tobias -c bioconda
```
Please see the [installation](https://github.com/loosolab/TOBIAS/wiki/installation) page for more info.

Usage
------------
All tools are available through the command-line as ```TOBIAS <TOOLNAME>```, for example:
``` 
$ TOBIAS ATACorrect
__________________________________________________________________________________________

                                   TOBIAS ~ ATACorrect
__________________________________________________________________________________________

ATACorrect corrects the cutsite-signal from ATAC-seq with regard to the underlying
sequence preference of Tn5 transposase.

Usage:
TOBIAS ATACorrect --bam <reads.bam> --genome <genome.fa> --peaks <peaks.bed>

Output files:
- <outdir>/<prefix>_uncorrected.bw
- <outdir>/<prefix>_bias.bw
- <outdir>/<prefix>_expected.bw
- <outdir>/<prefix>_corrected.bw
- <outdir>/<prefix>_atacorrect.pdf

(...)
```

Overview and command-line examples
-------------

* [ACCESSCorrect](#access-atac-edit-counts): Correct DddSs editing signal from ACCESS-ATAC
* [ATACorrect](https://github.com/loosolab/TOBIAS/wiki/ATACorrect): Bias correction of ATAC-seq reads in open chromatin
* [ScoreBigwig](https://github.com/loosolab/TOBIAS/wiki/ScoreBigwig): Calculate footprint scores from corrected cutsites
* [BINDetect](https://github.com/loosolab/TOBIAS/wiki/BINDetect): Estimation of differentially bound motifs based on scores, sequence and motifs
* [PlotAggregate](https://github.com/loosolab/TOBIAS/wiki/PlotAggregate): Plot aggregated ATAC-seq signals in combinations of .bed/.bw to visualize footprints
* [PlotHeatmap](https://github.com/loosolab/TOBIAS/wiki/PlotHeatmap): Plot heatmaps and aggregates of ATAC-seq signals in combinations of .bed/.bw to visualize footprints
* [PlotTracks](https://github.com/loosolab/TOBIAS/wiki/PlotTracks): Plot IGV-style genomic signals such as cutsites and footprints across a selection of regions
* [FormatMotifs](https://github.com/loosolab/TOBIAS/wiki/FormatMotifs): A utility to convert and join/split across different motif-file formats
* [ClusterMotifs](https://github.com/loosolab/TOBIAS/wiki/Additional) : Cluster motifs and create consensus motifs based on similarity
* [CreateNetwork](https://github.com/loosolab/TOBIAS/wiki/CreateNetwork): Create TF-TF binding network from annotated TFBS
* [FilterFragments](https://github.com/loosolab/TOBIAS/wiki/Additional): Filter fragments from a .bam-file using a .bed-file of regions
* [Additional utility tools](https://github.com/loosolab/TOBIAS/wiki/Additional)


ACCESS-ATAC edit counts
-----------------------

The `ACCESS-ATAC` branch adds `ACCESSCorrect`. Install this checkout with
`python -m pip install -e .` in a fresh environment. Use one combined bigWig
of raw C→T and G→A edit counts at their original genomic positions. Counts
must be nonnegative integers. Use unshifted, unextended, unsmoothed events,
a matching 0-based half-open peak BED, and preferably an indexed reference FASTA.

```bash
TOBIAS ACCESSCorrect --signal edits.bw --peaks peaks.bed --genome genome.fa \
    --outdir access --prefix sample --cores 4
TOBIAS ScoreBigwig --signal access/sample_corrected.bw --regions peaks.bed \
    --output access/sample_footprints.bw --cores 4
TOBIAS BINDetect --signals access/sample_footprints.bw --peaks peaks.bed \
    --genome genome.fa --motifs motifs.jaspar --outdir access/binding --cores 4
```

For a Tn5 comparison, run `ATACorrect` on the corresponding BAM and keep
the BED and downstream settings identical. `ScoreBigwig` still uses the
original TOBIAS scoring algorithm and width defaults. To examine narrower
footprints, set `--fp-min`, `--fp-max`, `--flank-min` and `--flank-max`
explicitly. The resulting track contains continuous footprint scores.

### How the correction works

* With `--genome`, C and reverse-complemented G contexts contribute to a
  shared cytosine-centred TOBIAS sequence matrix (DWM by default, PWM via
  `--score-mat PWM`). The starting context is ±3 bp. For each training
  interval and strand, observed contexts are weighted by edit count. The
  background distributes the same total across all eligible contexts,
  including cytosines with zero edits. Training uses merged peaks by default.
  Use `--regions-in background.bed` to learn from other measured regions.
  Peak-derived weights can reflect both enzyme preferences and biology.
* Matrix log2 enrichment is converted to a positive weight. Incomplete
  contexts get unit weight at editable bases. A/T and ambiguous bases
  get zero weight. Positive counts outside C/G trigger an error. Each
  strand's local edit total is distributed in proportion to its weights
  over a sliding 100 bp window (`--window`). Positive residuals are
  rescaled as in ATACorrect. Negative residuals indicate depletion.
* Omitting `--genome` runs a local background subtraction with uniform
  weights across bases. This baseline cannot correct sequence bias.
  Unrecorded positions default to zero edits. Use `--missing mask` when
  unrecorded positions are unmeasured and all measured zeroes are stored.
  Explicit zeroes always contribute to the background at eligible sites.
  A count track alone cannot distinguish lack of coverage from lack of editing.

The output tracks are `_uncorrected.bw`, `_bias.bw` (relative weights),
`_expected.bw` and `_corrected.bw`. The default output extends 100 bp
on both sides of each peak. Count tracks are scaled to 10 million observed
edits in the union of unextended peaks. Use `--norm-off` for count units,
`--split-strands` for separate forward and reverse tracks, or `--track-off`
to omit tracks. The combined corrected track is the input to `ScoreBigwig`.

Pipelines
----------------
While each TOBIAS tool can be run independently, they are developed to be run as part of an analysis pipeline. We provide ready-made pipelines for performing bias-correction, footprinting, differential binding and visualization for multiple conditions automatically.

**Snakemake pipeline**  
We provide a pre-set snakemake workflow which is found [here](https://github.com/loosolab/TOBIAS_snakemake).

**Nextflow pipeline**  
You can also run the TOBIAS tool as a nextflow pipeline. The pre-set workflow can be found [here](https://github.molgen.mpg.de/loosolab/TOBIAS-nextflow).

**Nextflow kubernetes/de.NBI cloud aware pipeline**  
We also provide the TOBIAS nextflow pipeline for a cloud computing environment. One version utilizes a [kubernetes framework](https://github.molgen.mpg.de/loosolab/TOBIAS-nextflow/tree/master/TOBIAS_MAPOKS), and a second version utilizing a webbased job scheduler, started automatically within a local TOBIAS run, making use of the de.NBI [cloud](https://github.molgen.mpg.de/loosolab/TOBIAS-nextflow/tree/master/TOBIAS_MACSEK).

Help 
--------
In case of any issues/questions/comments, please check out the [FAQ](https://github.com/loosolab/TOBIAS/wiki/FAQ). Otherwise, please write an issue [here](https://github.com/loosolab/TOBIAS/issues).

How to cite
------------

Bentsen, M., Goymann, P., Schultheis, H. et al. ATAC-seq footprinting unravels kinetics of transcription factor binding during zygotic genome activation. Nat Commun 11, 4267 (2020). 

DOI: https://doi.org/10.1038/s41467-020-18035-1

License
------------
This project is licensed under the [MIT license](LICENSE). 
