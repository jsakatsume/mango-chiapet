# Stage 6　中間ファイルの圧縮（任意）

`stage6` は解析後に中間ファイルを gzip 圧縮してディスク容量を空けます。有意なピーク対は Stage 5 の終了時に得られます。

## 実行例

```bash
mango-chiapet stage6 --outdir results --prefix sample
```

## 入出力

次のファイルを `results/` から探し、各ファイルの隣に `.gz` を作ります。ファイルごとに `gzip -t` で圧縮結果を確認してから元ファイルを削除します。

| 圧縮するファイル | 解析を再開するとき |
|---|---|
| `sample_1.same.fastq`、`sample_2.same.fastq` | Stage 2 を再実行するなら両方を展開する。 |
| `sample_1.chim.fastq`、`sample_2.chim.fastq` | キメラと分類されたリードを読みたいときに展開する。 |
| `sample_1.same.sam`、`sample_2.same.sam` | Stage 3 を再実行するなら両方を展開する。 |
| `sample.bedpe` | 重複除去前の PET を読みたいときに展開する。 |
| `sample.tagAlign` | Stage 5 を再実行するなら展開する。 |

空ファイルと欠けているファイルはスキップします。重複除去後の `sample.rmdup.bedpe`、ピーク、相互作用表はそのまま読めます。

圧縮後に再開するときは、必要なファイルを展開してから実行します。たとえば Stage 5 の再実行は次の2コマンドです。[途中から再開する](index.md#resume)

```bash
gzip -dk results/sample.tagAlign.gz
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

## 引数

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--outdir` | 任意 | ディレクトリ、既定 `.` | 圧縮する中間ファイルを探す場所。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 指定した試料のファイルだけを圧縮する。 |
