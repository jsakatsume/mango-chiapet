# Stage 4　ピークの検出と統合

`stage4` は MACS2 でピークを検出し、各ピークを左右に拡張して、重なる区間や端が接する区間を統合します。Stage 5 はこの統合ピークを使って PET を数えます。

## 実行例

Stage 3 の後、hg19 の染色体長を指定してピークを検出します。

```bash
mango-chiapet stage4 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

手元で用意したピークを使う場合は、[既存のピークで Stage 5 まで進める](#custom-peaks) の手順に従います。

## 入出力

以下の `sample` で始まるファイルはすべて `results/` 内にあります。

| | MACS2 で検出する場合 | `--peakinput` で既存ピークを使う場合 |
|---|---|---|
| 指定する入力 | 染色体長 | 染色体長と既存ピーク |
| 自動で読む入力 | Stage 3 の `sample.rmdup.bedpe` | なし |
| 生成物 | `sample.tagAlign`、検出した `sample_peaks.narrowPeak`、統合した `sample_peaks.slopPeak` | 統合した `sample_peaks.slopPeak` |

両方の場合で、`sample.stats.txt` に次の2行を追加します。`peaks` は MACS2 で検出した、または `--peakinput` で渡したピークの数です。`mergedpeaks` は拡張・統合し、`--blacklist` の区間と重なるものを除いた後の区間数です。既存ピークから Stage 5 に進むときは、同じ試料の `sample.rmdup.bedpe` と、それから作った `sample.tagAlign` も必要です。[既存のピークで Stage 5 まで進める](#custom-peaks)

## 引数

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--bedtoolsgenome` | 必須 | タブ区切り2列（染色体名、長さ bp） | ピークの拡張を染色体の端で止める。Stage 2 の参照と染色体名・長さをそろえる。 |
| <a id="peakinput"></a>`--peakinput` | 任意 | ピーク名を第4列に持つ BED または narrowPeak。既定は省略 | 指定した座標から拡張・統合を始める。省略時は MACS2 でピークを検出する。 |
| `--peakslop` | 任意 | 整数 bp、既定 `500` | 各ピークを左右それぞれこの幅だけ広げてから統合する。`0` なら元の幅で統合する。 |
| `--blacklist` | 任意 | 除外区間の BED、既定は省略 | 拡張・統合した後で、除外区間と重なるピークを丸ごと取り除く。 |
| `--bedtoolspath` | 任意 | 実行ファイル名またはパス、既定 `NULL` | 既定では PATH 上の `bedtools` で拡張・統合・除外を行う。 |
| `--outdir` | 任意 | ディレクトリ、既定 `.` | Stage 3 の出力を探し、ピークと集計を書き込む場所。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 入出力名に使う。Stage 3、5 とそろえる。 |

次の引数は MACS2 でピークを検出する場合に使います。

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--gsize` | 任意 | 有効ゲノムサイズ（bp）または MACS2 の略号、既定 `hs`（ヒト） | MACS2 が背景を見積もるための値。染色体別の長さは上の `--bedtoolsgenome` に渡す。 |
| `--MACS_qvalue` | 任意 | 数値、既定 `0.05` | MACS2 がピークを検出する際の Q 値の閾値。ピーク対の有意判定は Stage 5 の `--FDR` で設定する。 |
| `--MACS_shiftsize` | 任意 | 断片長（整数 bp）、既定 `NULL` | 既定では MACS2 が断片長を推定する。値を指定すると `--nomodel --extsize` で長さを固定する。 |
| `--macs2path` | 任意 | 実行ファイル名またはパス、既定 `NULL` | 既定では PATH 上の `macs2` を使う。 |

<a id="custom-peaks"></a>

## 既存のピークで Stage 5 まで進める

Stage 3 まで実行し、同じ参照ゲノム上のピーク（第4列に名前のある BED または narrowPeak）を用意します。次の例は `peaks.bed` を左右各500 bp 拡張して統合します。元の座標のまま統合するには `--peakslop 0` を追加します。[`--peakinput` の引数](#peakinput)

```bash
mango-chiapet stage4 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes \
  --peakinput peaks.bed
```

Stage 5 にはピークの深さを数えるための `results/sample.tagAlign` も必要です。今回の `sample.rmdup.bedpe` を使って通常の Stage 4 をすでに実行した場合は、その tagAlign を使えます。初めて作る場合は、通常の Stage 4 と同じように、マップした各端を1行ずつ出力し、鎖を反転します。

```bash
awk -F '\t' 'BEGIN {OFS="\t"}
  $1 != "*" {print $1, $2, $3, $7, 0, ($9  == "-" ? "+" : "-")}
  $4 != "*" {print $4, $5, $6, $7, 0, ($10 == "-" ? "+" : "-")}
' results/sample.rmdup.bedpe > results/sample.tagAlign
```

統合ピーク、tagAlign、重複除去後の BEDPE がそろったら Stage 5 を実行します。

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```
