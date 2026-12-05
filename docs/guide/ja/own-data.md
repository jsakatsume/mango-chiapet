# 自分のデータで解析する

手元のペア FASTQ から有意なピーク対を得るまでの手順です。[インストール](install.md)を済ませてから、上から順に進めてください。

## 用意するもの

- **ペア FASTQ**：R1 と R2 が同じ順序・同じ件数で、対応するリード名を持つこと。`.gz` でも非圧縮でも使えます。同じ試料の複数ランをまとめる場合は [Stage 1 の `--fastqdir`](stage1.md) を使います。
- **Bowtie 1 のインデックス**：Bowtie 2 のインデックスは使えません。
- **染色体長ファイル**：インデックスと同じ参照から作った、染色体名と長さ（bp）のタブ区切り2列。

インデックスと染色体長がなければ、参照ゲノムの FASTA から次のように作ります。`genome.fa` を手元の FASTA に置き換えてください。

```bash
mkdir -p refs
bowtie-build --threads 4 genome.fa refs/genome
bowtie-inspect -s refs/genome |
  awk -F '\t' '$1 ~ /^Sequence-[0-9]+$/ {print $2 "\t" $3}' > refs/genome.sizes
```

<a id="library"></a>

## ライブラリの型を確認する

Stage 1 と Stage 2 の設定は、ライブラリで使ったリンカーの型によって変わります。作製法を確認し、下表から選んでください。リンカー配列が表と異なる場合は、`--linkerA`・`--linkerB` に手元の配列を指定します。

| リンカーの型 | Stage 1 に追加する引数 | Stage 2 に追加する引数 | 確認したデータ |
|---|---|---|---|
| 2種類のハーフリンカー（A・B） | なし（既定値） | なし（既定値） | K562 RAD21（GSM1436264） |
| ブリッジリンカー | `--linkerA CGCGATATCTTATCTGACT --singlelinker TRUE --keepempty TRUE --maxlength 1000` | `--shortreads FALSE` | ENCSR404FPI 反復1 |

ブリッジリンカーでは、R1 と R2 がリンカーを互いに逆向きに読みます。そこで正方向の配列だけを探し、片側でだけ見つかったペアも残します。見つからなかった側は全長のまま残るため、長さの上限を広げ、Stage 2 では長いリード向けの整列条件を使います。[Stage 1 の引数](stage1.md#linkers) · [Stage 2 の引数](stage2.md)

ENCSR404FPI 反復1（hg38、151 bp）の先頭1,000万ペアをこの設定で解析すると、`same PETs` は4,547,876（45.5%）、重複除去後の PET は2,587,349、統合後のピークは10,915区間で、有意なピーク対は291対でした。

<a id="trial"></a>

## まず先頭100万ペアで試す

全量を流す前に、先頭100万ペアで Stage 1 だけを実行し、リンカーの設定が合っているか確かめます。ブリッジリンカーの場合は、上表の Stage 1 の引数を `stage1` の行に追加してください。

```bash
mkdir -p trial
for mate in 1 2; do
  gzip -dc "R${mate}.fastq.gz" | head -n 4000000 > "trial/R${mate}.fastq"
done
mango-chiapet stage1 --fastq1 trial/R1.fastq --fastq2 trial/R2.fastq --outdir trial --prefix trial
```

Stage 1 は終了時に件数を表示し、同じ内容を `trial/trial.stats.txt` に保存します。`same PETs` を `total PETs` で割った割合を、次の実測値と比べてください。0 に近い場合は、リンカーの型か配列が合っていません。

| データと設定 | `same PETs` の割合 |
|---|---:|
| K562 RAD21、既定値 | 84.1% |
| ENCSR404FPI 反復1、ブリッジリンカーの設定 | 45.7% |
| ENCSR404FPI 反復1、既定値（型が合わない） | 0%（全ペアが `ambigious PETs`） |

<a id="commands"></a>

## 5つのコマンドで解析する

設定が決まったら、全量で Stage 1〜5 を順に実行します。

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/genome --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
```

| 箇所 | 例の値 | 指定するもの |
|---|---|---|
| `--fastq1`、`--fastq2` | `R1.fastq.gz`、`R2.fastq.gz` | 手元の FASTQ |
| `--bowtieref` | `refs/genome` | Bowtie 1 インデックスの共通名（`.1.ebwt` などを除いた部分） |
| `--bedtoolsgenome` | `refs/genome.sizes` | インデックスと同じ参照から作った染色体長 |
| `--outdir`、`--prefix` | `results`、`sample` | 任意。Stage 2 以降は前段の出力をこの2つから探すので、5コマンドでそろえる |
| ライブラリの型で変わる引数 | ― | Stage 1・2 に[上表](#library)の引数を追加する |
| 生物種で変わる引数 | ― | ヒト以外では Stage 4 に `--gsize` を追加する（`mm` マウス、`ce` 線虫、`dm` ショウジョウバエ、ほかは有効ゲノムサイズの bp） |

Stage 2 に `--threads` を指定すると、Bowtie と並べ替えのスレッド数を増やせます。

## 結果を確かめる

確かめ方は K562 と同じです。`sample.mango.log` で各 Stage の成否を、`sample.stats.txt` で件数を見ます。[K562 で試すの「結果を確かめる」](inputs.md#check)

<a id="troubleshooting"></a>

## うまくいかないとき

| 症状 | 確認すること |
|---|---|
| `same PETs` がごくわずか | ライブラリの型とリンカーの設定。[ライブラリの型を確認する](#library) · [まず先頭100万ペアで試す](#trial) |
| Stage 4 で MACS2 が失敗する、または `MACS2 called no peaks` で止まる | Stage 1 の `same PETs` と Stage 3 の `nonduplicate PETs`。PET が少ないとピークを検出できない。 |
| `significant interactions` が 0 | PET 数が少ない可能性。Stage 3 の `nonduplicate PETs` を比べる。K562 全量は約942万 PET で1,554対、上のブリッジリンカーの例は約259万 PET で291対だった。 |
