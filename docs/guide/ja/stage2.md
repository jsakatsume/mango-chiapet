# Stage 2　Bowtie 1 でマッピングする

`stage2` は Stage 1 の `same` リードを R1・R2 別々に Bowtie 1 でマッピングし、複数箇所にマップするリードを除きます。

## 実行例

```bash
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
```

16 CPU を割り当てたジョブでは、上のコマンドに `--threads 16` を追加できます。GM12878 RAD21 の先頭2,000万ペアを16物理コアで測定したところ、Stage 2 の中央値（各3回）は1スレッドで348秒、8で67秒、16で38秒でした。両 mate の SAM は全条件で一致しました。

## 入出力

`--bowtieref` には Bowtie 1 インデックスの共通名を渡します。たとえばファイルが `refs/hg19.1.ebwt`、`refs/hg19.2.ebwt` などなら、指定する値は `refs/hg19` です。[インデックスの準備](own-data.md)

上の例では、Stage 1 が書いた `results/sample_1.same.fastq` と `results/sample_2.same.fastq` を自動で読みます。それぞれをソートしたヘッダーなしの `results/sample_1.same.sam` と `results/sample_2.same.sam` が Stage 3 の入力です。

## 引数

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--bowtieref` | 必須 | Bowtie 1 インデックスの共通名 | マッピング先の参照を選ぶ。パスにはインデックスの番号や拡張子を付けない。 |
| `--bowtiepath` | 任意 | 実行ファイル名またはパス、既定 `bowtie` | 使用する Bowtie 1 を指定する。 |
| `--quality-encoding` | 任意 | `phred33`（既定）、`phred64`、`solexa`、`legacy` | 両端の FASTQ の品質形式。旧版の挙動を再現する `legacy` では、各端の先頭最大1万件のヘッダーから個別に推定する。 |
| `--shortreads` | 任意 | `TRUE` / `FALSE`、既定 `TRUE` | 既定は完全一致（`-v 0`）。`FALSE` は先頭50 bp のシードで最大2ミスマッチを許す設定（`-n 2 -l 50 --best`）。ブリッジリンカーのライブラリでは `FALSE` にする。[ライブラリの型](own-data.md#library) |
| `--threads` | 任意 | 1以上の整数、既定 `1` | Bowtie と、その後の GNU sort に渡すスレッド数。 |
| `--outdir` | 任意 | ディレクトリ、既定 `.` | Stage 1 の FASTQ を読み、SAM を書く場所。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 入出力名に使う。Stage 1 とそろえる。 |
