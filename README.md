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

Prepare paired FASTQ files, a Bowtie 1 index, and a chromosome sizes file, then run the following five commands in order. Replace the file names with your own.

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/genome --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
```

- `R1.fastq.gz`, `R2.fastq.gz`: paired FASTQ files (R1 and R2 in the same order, with the same number of reads)
- `refs/genome`: the Bowtie 1 index prefix (the part before `.1.ebwt` and so on)
- `refs/genome.sizes`: chromosome sizes from the same reference (two tab-separated columns, chromosome name and length in bp)
- `--outdir`, `--prefix`: Stage 2 and later stages find the previous stage's results from these two, so keep them the same in all five commands

The defaults are set for libraries with two half-linkers and for the human genome. For bridge-linker libraries or other species, add a few arguments. [Analyze your own data](docs/guide/en/own-data.md)

Significant interactions are written to `results/sample.interactions.fdr.mango`. [Output columns](docs/guide/en/stage5.md#pairs) · [Try it on public data (K562)](docs/guide/en/inputs.md) · [Comparison with legacy Mango](docs/guide/en/comparison.md)

## Development

With `prek` on your PATH, run these commands after cloning. Repeat the `uv sync` command when the development dependencies change.

```bash
uv sync --locked --no-editable --group lint --python 3.12
prek install
prek run --all-files
```

Write a short English commit subject such as `fix(cli): handle empty input`. Keep changes that explain each other together and commit bulk formatting separately. [Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/)

## License

Copyright (C) 2026 jsakatsume

Licensed under the GNU General Public License, version 2 or later (`GPL-2.0-or-later`). See [LICENSE](LICENSE) for the terms.

Mango ChIA-PET is a port of [Mango](https://github.com/dphansti/mango) by Douglas H. Phanstiel, which is licensed under `GPL (>= 2)`. It was rewritten in Python and Rust based on commit `f6be5b9` of the modified version [nakatolab/mango_multithreads_wang](https://github.com/nakatolab/mango_multithreads_wang/tree/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2).
