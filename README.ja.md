# Mango ChIA-PET

[English](README.md) | 日本語

Mango の Python・Rust 移植版です。ChIA-PET のペア FASTQ からリンカーを取り除き、マッピング、PCR 重複除去、ピーク検出を経て、有意なクロマチン相互作用を検出します。[Mango 原著](https://doi.org/10.1093/bioinformatics/btv336)

## インストール

対象は Linux x86_64、CPython 3.12 です。Git、uv、rustup、C リンカー、GNU sort を用意してください。次は Bowtie 1.3.1、BEDTools 2.30.0、MACS2 2.2.6 とデータ取得用の SRA Toolkit を Conda で導入する例です。[uv の導入](https://docs.astral.sh/uv/getting-started/installation/) · [rustup の導入](https://rustup.rs/) · [Conda 環境の準備](https://github.com/conda-forge/miniforge)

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

原著で使われた K562 RAD21（GSM1436264／ENCSR000FDB）の生物学的反復1、約2.54億ペアをデフォルト設定で解析します。ペア FASTQ と hg19 の参照を用意し、リポジトリのルートから次の5コマンドを順に実行します。[入力の準備](docs/guide/ja/inputs.md) · [各 Stage の使い方・引数](docs/guide/ja/index.md)

Stage 2 以降は出力先とファイル名の接頭辞から前段の結果を探すため、5コマンドで同じ `--outdir results --prefix sample` を使います。

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
```

有意なピーク対は `results/sample.interactions.fdr.mango` に出力されます。[結果の確かめ方](docs/guide/ja/inputs.md#check) · [旧版 Mango との比較](docs/guide/ja/comparison.md)
