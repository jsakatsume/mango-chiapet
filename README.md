# Mango ChIA-PET

English | [日本語](README.ja.md)

A Python and Rust port of Mango. Starting from paired ChIA-PET FASTQ files, it removes linkers, maps reads, removes PCR duplicates, calls peaks, and detects significant chromatin interactions. [Original Mango paper](https://doi.org/10.1093/bioinformatics/btv336)

## Installation

Mango ChIA-PET runs on Linux x86_64 with CPython 3.12. You need Git, uv, rustup, a C linker, and GNU sort. The example below uses Conda to install Bowtie 1.3.1, BEDTools 2.30.0, MACS2 2.2.6, and SRA Toolkit for downloading data. [Installing uv](https://docs.astral.sh/uv/getting-started/installation/) · [Installing rustup](https://rustup.rs/) · [Setting up Conda](https://github.com/conda-forge/miniforge)

```bash
conda create -n mango-tools --override-channels -c conda-forge -c bioconda \
  bowtie=1.3.1 bedtools=2.30.0 macs2=2.2.6 sra-tools
conda activate mango-tools
git clone https://github.com/jsakatsume/mango-chiapet.git
cd mango-chiapet
uv sync --locked --no-editable --python 3.12
source .venv/bin/activate
mango-chiapet --help
```

## Quick start

This example analyzes biological replicate 1 of K562 RAD21 (GSM1436264 / ENCSR000FDB) from the original paper, about 254 million read pairs, with the default settings. Prepare the paired FASTQ files and the hg19 reference, then run the following five commands in order from the repository root. [Preparing the inputs](docs/guide/en/inputs.md) · [Usage and arguments of each stage](docs/guide/en/index.md)

Stage 2 and later stages find the previous stage's results from the output directory and file prefix, so use the same `--outdir results --prefix sample` in all five commands.

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
```

Significant interactions are written to `results/sample.interactions.fdr.mango`. [Checking the results](docs/guide/en/inputs.md#check) · [Comparison with legacy Mango](docs/guide/en/comparison.md)
