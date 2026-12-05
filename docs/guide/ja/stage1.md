# Stage 1　リンカーの分類とトリミング

`stage1` は両端のリードでリンカー配列を探し、最初に一致した位置より手前を残します。両端が同じリンカーの PET を `same`、異なるリンカーの PET を `chim` に分類します。Stage 2 に進むのは `same` のペアです。

## 実行例

手元の試料が1組なら R1 と R2 を明示します。ファイル名は任意です。

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
```

同じ試料を複数ランで読んだ場合は、ペアを入れたディレクトリを指定します。[K562 RAD21 の入力準備](inputs.md)

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
```

## 入出力

R1 と R2 は同じ順序・件数で、対応するリード名を持つ FASTQ を用意します。出力は `results/` に作成します。

| 出力 | 内容 |
|---|---|
| `sample_1.same.fastq`、`sample_2.same.fastq` | `same` に分類され、両端が長さの条件を満たしたペア。 |
| `sample_1.chim.fastq`、`sample_2.chim.fastq` | `chim` に分類され、両端が長さの条件を満たしたペア。 |
| `sample.stats.txt` | 全ペア数と分類別の件数（下表）。 |

`sample.stats.txt` には次の4行を書きます。件数はいずれも長さで絞る前の値です。Stage 1 は終了時に同じ内容を表示します。

| 行 | 内容 |
|---|---|
| `total PETs` | 入力した全ペア数。 |
| `same PETs` | 両端で同じリンカーが見つかったペア。`--keepempty TRUE` では、片端だけで1種類のリンカーが見つかったペアも含む。 |
| `chimeric PETs` | 両端で異なるリンカーが見つかったペア。 |
| `ambigious PETs` | それ以外のペア。リンカーが見つからない端があるペアや、1本のリードに A と B の両方が見つかったペア。 |

## 引数

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--fastq1` | 1組を指定する場合は必須 | R1 の FASTQ（非圧縮または `.gz`） | `--fastq2` と組にして渡す。 |
| `--fastq2` | `--fastq1` と併用必須 | R2 の FASTQ（非圧縮または `.gz`） | R1 と対応するもう一方のリード。 |
| `--fastqdir` | ディレクトリ指定の場合は必須 | ペア FASTQ を置いたディレクトリ | R1・R2 の個別指定に代えて使う。直下の全ペアを `*_1.fastq.gz`・`*_2.fastq.gz`、または `*_R1.fastq.gz`・`*_R2.fastq.gz` のどちらかに統一すると、ラン名順に読む。 |
| <a id="linkers"></a>`--linkerA` | 任意 | 配列、既定 `GTTGGATAAG` | リード内で完全一致を探すリンカー A。既定値は2種類のハーフリンカーを使うライブラリ向け。ブリッジリンカーなどの設定は[ライブラリの型](own-data.md#library)を参照。 |
| `--linkerB` | 任意 | 配列、既定 `GTTGGAATGT` | 2種類目のリンカー。 |
| `--singlelinker` | 任意 | `TRUE` / `FALSE`、既定 `FALSE` | `TRUE` で A だけを検索する。 |
| `--keepempty` | 任意 | `TRUE` / `FALSE`、既定 `FALSE` | `TRUE` なら片端だけに1種類のリンカーが見つかったペアも `same` に含める。リンカーのない側は全長で長さを判定する。 |
| `--minlength` | 任意 | 整数 bp、既定 `15` | トリミング後に必要な各端の最短長。下限を含む。 |
| `--maxlength` | 任意 | 整数 bp、既定 `25` | 各端に許す最長長。上限を含む。片端でも範囲外のペアは出力しない。`0 ≤ minlength ≤ maxlength` を指定する。 |
| `--outdir` | 任意 | ディレクトリ、既定 `.` | FASTQ と集計の出力先。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 出力名に使う。Stage 2 にも同じ値を渡す。 |
