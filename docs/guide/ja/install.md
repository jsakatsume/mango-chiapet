# インストール

対象は Linux x86_64、CPython 3.12 です。Git、uv、rustup、C リンカー、GNU sort を用意してください。解析には Bowtie 1.3.1、BEDTools 2.30.0、MACS2 2.2.6 を使います。次はこれらとデータ取得用の SRA Toolkit を Conda で導入し、移植版をインストールする例です。[uv の導入](https://docs.astral.sh/uv/getting-started/installation/) · [rustup の導入](https://rustup.rs/) · [Conda 環境の準備](https://github.com/conda-forge/miniforge)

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

最後のコマンドで Stage 1〜6 のコマンド一覧が表示されれば完了です。SRA Toolkit は [K562 で試す](inputs.md) ときに FASTQ を取得するためだけに使います。次は [K562 で試す](inputs.md) か [自分のデータで解析する](own-data.md) に進みます。
