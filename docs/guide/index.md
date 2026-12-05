# 入力を準備する

README の Quick start には K562 RAD21 の生物学的反復1（ライブラリ ENCLB555ABA）を使います。以下はリポジトリのルートで Bash から実行します。[GEO の試料情報](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1436264) · [ENCODE の実験情報](https://www.encodeproject.org/experiments/ENCSR000FDB/)

## ペア FASTQ

| 技術反復 | SRA ラン | ペア数 |
|---|---|---:|
| 1 | SRR1514665 | 115,140,018 |
| 2 | SRR1514666 | 138,473,050 |

SRA Toolkit でこの2ランを取得し、各ランを R1・R2 に分けます。全量は展開した FASTQ だけで約145 GB です。SRA、インデックス、解析中の SAM や一時ファイルにも空き領域を用意してください。[SRA Toolkit の取得手順](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)

```bash
(
  set -e
  mkdir -p inputs/k562
  for run in SRR1514665 SRR1514666; do
    prefetch --max-size u "$run"
    fastq-dump --split-files --gzip --outdir inputs/k562 "$run"
  done
)
```

`inputs/k562` に各ランの `_1.fastq.gz` と `_2.fastq.gz` が計4本そろえば準備完了です。Stage 1 の `--fastqdir` はラン名順に両端を組み合わせます。このディレクトリには反復1の4本だけを置きます。

手元の試料が1組なら、Quick start の `--fastqdir inputs/k562` を `--fastq1 R1.fastq.gz --fastq2 R2.fastq.gz` に置き換えます。この指定は非圧縮の FASTQ にも使えます。

## hg19 の参照

解析と比較に使う配列は chr1〜22、chrX、chrY、chrM の25本です。次のコマンドは UCSC の染色体別 FASTA をこの順でまとめ、Bowtie 1 インデックスを作ります。同じ構成のインデックスがあれば、最後の `bowtie-inspect` で染色体長を取り出すだけです。[UCSC hg19 FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/)

```bash
(
  set -eo pipefail
  mkdir -p refs
  for chrom in {1..22} X Y M; do
    curl -fsSL --retry 3 "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr${chrom}.fa.gz" | gzip -dc
  done > refs/hg19.fa
  bowtie-build --threads 4 refs/hg19.fa refs/hg19
  bowtie-inspect -s refs/hg19 |
    awk -F '\t' '$1 ~ /^Sequence-[0-9]+$/ {print $2 "\t" $3}' > refs/hg19.sizes
  test "$(wc -l < refs/hg19.sizes)" -eq 25
)
```

この状態で README の Stage 1〜5 に進めます。[Quick start](https://github.com/jsakatsume/mango-chiapet#quick-start)

ガイドをローカルで読むには、リポジトリのルートで `uvx --python 3.12 --from zensical==0.1.5 zensical serve` を実行し、表示される URL を開きます。`serve` を `build` に変えると `site/` に HTML を生成できます。
