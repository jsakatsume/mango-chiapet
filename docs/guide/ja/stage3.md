# Stage 3　PET の照合と重複除去

`stage3` は2本の SAM をリード名で照合し、1行が1 PET の BEDPE を書き出します。両端の染色体と開始位置が同じ PET は PCR 重複とみなし、最初の1件を残します。

## 実行例

```bash
mango-chiapet stage3 --outdir results --prefix sample
```

## 入出力

入力パスは Stage 2 と同じ `--outdir` と `--prefix` で決まります。上の例は `results/sample_1.same.sam` と `results/sample_2.same.sam` を自動で読みます。各 SAM 内でリード名は一意である必要があります（照合時には末尾の `/1`・`/2` などを取り除きます）。

| `results/` にできるファイル | 内容 |
|---|---|
| `sample.bedpe` | 照合でき、片端以上がマップした PET。重複を含む。 |
| `sample.rmdup.bedpe` | **重複除去後の個々の PET**。Stage 4・5 が読む10列の BEDPE。 |
| `sample.PET.distances.pdf` | PET 両端の開始位置の差の分布。集計対象に正の差が2件以上あるときに出力する。 |
| `sample.stats.txt` | PET の件数（下表）。 |

<a id="bedpe"></a>

`sample.rmdup.bedpe` は1行が1 PET です。1〜6列は両端の座標（染色体・開始・終了）、7列目はリード名、8列目は `.`、9・10列目は各端の鎖です。マップしなかった端は染色体名が `*` になります。

```bash
head -n 5 results/sample.rmdup.bedpe
```

`sample.stats.txt` には次の5行を追加します。

| 行 | 内容 |
|---|---|
| `aligned PETs` | 照合でき、片端以上がマップした PET の数。`sample.bedpe` の行数。 |
| `duplicate PETs` | PCR 重複として除いた PET の数。 |
| `nonduplicate PETs` | 重複除去後の PET の数。`sample.rmdup.bedpe` の行数。 |
| `intrachromosomal PETs` | 重複除去後の PET のうち、両端が同じ染色体のもの。 |
| `interchromosomal PETs` | 重複除去後の PET のうち、両端の染色体名が異なるもの。片端がマップしなかった（`*`）PET も含む。 |

## 引数

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--npets4dist` | 任意 | 0以上の整数または `-1`、既定 `1000000` | 距離分布図に使う重複除去後の先頭 PET 数。`-1` は全件、`0` は作図を省略する。どの値でも BEDPE は全件を処理する。 |
| `--outdir` | 任意 | ディレクトリ、既定 `.` | Stage 2 の SAM を読み、BEDPE と集計を書く場所。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 入出力名に使う。Stage 2 とそろえる。 |
