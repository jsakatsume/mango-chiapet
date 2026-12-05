# K562 で試す

原著で使われた K562 RAD21 の生物学的反復1（ライブラリ ENCLB555ABA、約2.54億ペア）を既定の設定で解析し、動作を確かめます。README の Quick start と同じ手順です。以下はリポジトリのルートで Bash から実行します。[GEO の試料情報](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1436264) · [ENCODE の実験情報](https://www.encodeproject.org/experiments/ENCSR000FDB/)

## K562 RAD21 のペア FASTQ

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

## Stage 1〜5 を実行する

入力がそろったら、次の5コマンドを順に実行します。Stage 2 以降は出力先とファイル名の接頭辞から前段の結果を探すため、5コマンドで同じ `--outdir results --prefix sample` を使います。

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
```

有意なピーク対は `results/sample.interactions.fdr.mango` に出力されます。

<a id="check"></a>

## 結果を確かめる

各 Stage の成否は `results/sample.mango.log` に1行1件の JSON で残ります。`event` が `end` の行で `status` が `success` か確かめます。同じ行に所要時間も入ります。失敗した行には、止まった処理が `operation`、原因が `error` に入ります。ログには各 Stage の実行引数と外部ツールの版も残ります。

```bash
grep '"event": "end"' results/sample.mango.log
```

件数は `results/sample.stats.txt` にまとまります。この5コマンドでは次の値になります。各行の意味は、その行を書く Stage のページにあります。

| `sample.stats.txt` の行 | K562 の値 | 見ること |
|---|---:|---|
| [Stage 1](stage1.md) の `same PETs` ÷ `total PETs` | 194,737,154 ÷ 253,613,068（76.8%） | 両端で同じリンカーが見つかったペアの割合 |
| [Stage 3](stage3.md) の `nonduplicate PETs` ÷ `aligned PETs` | 9,424,280 ÷ 61,316,670（15.4%） | PCR 重複を除いた後に残った PET の割合 |
| [Stage 4](stage4.md) の `peaks`、`mergedpeaks` | 34,957、32,564 | 検出したピーク数と、拡張・統合後の区間数 |
| [Stage 5](stage5.md) の `putative interactions`、`significant interactions` | 25,487、1,554 | 検定した候補対の数と、有意なピーク対の数 |

有意なピーク対の表の先頭は次のとおりです。列の意味は [Stage 5 の出力](stage5.md#pairs)、個々の PET の見方は [Stage 3 の出力](stage3.md#bedpe) にあります。

```console
$ head -n 3 results/sample.interactions.fdr.mango
chr1	40166904	40168394	chr1	40185260	40186537	7	0.0425300833981763
chr1	40384772	40386103	chr1	40438675	40440063	9	4.94310848383443e-05
chr1	41313792	41315129	chr1	41417580	41419109	10	0.000287186805192351
```

手元のデータに置き換えるときは [自分のデータで解析する](own-data.md) に進みます。[各 Stage の入力と出力](index.md)
