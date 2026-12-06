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

ペア FASTQ、Bowtie 1 のインデックス、染色体長ファイルを用意し、次の5コマンドを順に実行します。ファイル名は手元のものに置き換えてください。

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/genome --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
```

- `R1.fastq.gz`、`R2.fastq.gz`：ペア FASTQ（R1 と R2 は同じ順序・同じ件数）
- `refs/genome`：Bowtie 1 インデックスの共通名（`.1.ebwt` などを除いた部分）
- `refs/genome.sizes`：同じ参照の染色体長（染色体名と長さ（bp）のタブ区切り2列）
- `--outdir`、`--prefix`：Stage 2 以降は前段の出力をこの2つから探すので、5コマンドでそろえる

既定値は、2種類のハーフリンカーを使うライブラリとヒトのゲノムに合わせてあります。ブリッジリンカーのライブラリやヒト以外の生物種では、引数を追加します。[自分のデータで解析する](docs/guide/ja/own-data.md)

有意なピーク対は `results/sample.interactions.fdr.mango` に出力されます。[出力の列](docs/guide/ja/stage5.md#pairs) · [公開データ（K562）で試す](docs/guide/ja/inputs.md) · [旧版 Mango との比較](docs/guide/ja/comparison.md)

## 開発

`prek` に PATH が通った環境で、クローン後に次を実行します。開発依存が変わったら `uv sync` を再実行してください。

```bash
uv sync --locked --no-editable --group lint --python 3.12
prek install
prek run --all-files
```

コミット件名は `fix(cli): handle empty input` のような短い英語で書きます。一緒に読むと理由が分かる変更をまとめ、一括整形は独立したコミットにします。[Conventional Commits](https://www.conventionalcommits.org/ja/v1.0.0/)・[導入計画](docs/pre-commit-plan.md)

## ライセンス

Copyright (C) 2026 jsakatsume

GNU General Public License バージョン2以降（`GPL-2.0-or-later`）で公開しています。条件は [LICENSE](LICENSE) を参照してください。

Mango ChIA-PET は、Douglas H. Phanstiel による [Mango](https://github.com/dphansti/mango)（`GPL (>= 2)`）の移植版です。その改変版 [nakatolab/mango_multithreads_wang](https://github.com/nakatolab/mango_multithreads_wang/tree/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2) のコミット `f6be5b9` を基準に、Python と Rust で書き直しました。
