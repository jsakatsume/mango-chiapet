# Installation

Mango ChIA-PET runs on Linux x86_64 with CPython 3.12. You need Git, uv, rustup, a C linker, and GNU sort. The analysis uses Bowtie 1.3.1, BEDTools 2.30.0, and MACS2 2.2.6. The example below uses Conda to install these tools and SRA Toolkit for downloading data, then installs Mango ChIA-PET. [Installing uv](https://docs.astral.sh/uv/getting-started/installation/) · [Installing rustup](https://rustup.rs/) · [Setting up Conda](https://github.com/conda-forge/miniforge)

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

Installation is complete when the last command lists the Stage 1–6 commands. SRA Toolkit is needed only to download the FASTQ files in [Try it on K562](inputs.md). Next, go to [Try it on K562](inputs.md) or [Analyze your own data](own-data.md).
