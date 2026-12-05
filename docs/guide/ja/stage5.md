# Stage 5　有意なピーク対を検出する

`stage5` は、同一染色体のピーク対を結ぶ PET を数え、ピーク間距離と各ピークのリード数を考慮した背景モデルで検定します。通常は Stage 4 の後に次の1コマンドを実行すれば、有意な対まで得られます。

## 実行例

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

Q 値が 0.01 未満の対だけを出すには `--FDR 0.01` を追加します。支持 PET 数の下限（既定2）も上げる場合は `--minPETS 3` などを併用します。[有意判定の引数](#fdr)

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes --FDR 0.01
```

## 入出力

明示する入力は染色体長です。上の例では次の3ファイルを `results/` から自動で読みます。補助コマンド2本も同じ入力を使います。

| ファイル | 用途 |
|---|---|
| `sample.rmdup.bedpe`（Stage 3） | 各行を独立した PET として、2つのピークを結ぶ支持数を求める。 |
| `sample.tagAlign`（通常の Stage 4） | 各ピークに重なるリード数（深さ）を求める。既存ピークを使った場合も、同じ試料のものを用意する。 |
| `sample_peaks.slopPeak`（Stage 4） | 拡張・統合後のピーク座標と名前。 |

**有意なピーク対は `results/sample.interactions.fdr.mango` に入ります。** 既定ではヘッダーなしの8列で、各行の末尾2列が支持 PET 数と Q 値です。件数は `sample.stats.txt`、ピークの深さは `sample_peaks.slopPeak.depth`、自己ライゲーションの距離閾値の推定に用いた集計と図は `sample.distance.txt` と `sample.distance.pdf`、背景モデルを推定できた場合の図は `sample.models.pdf` に出力します。

<a id="pairs"></a>

有意なピーク対の表は、既定でヘッダーなしのタブ区切り8列です。1行が1つのピーク対で、支持 PET 数が `--minPETS` 以上、Q 値が `--FDR` 未満の対が入ります。`--verboseoutput TRUE` では、P 値やモデルの予測値を含むヘッダー付きの18列になります。

| 列 | 内容 |
|---|---|
| 1〜3 | ピーク1の染色体・開始・終了（BED 座標、0始まり・終了位置を含まない） |
| 4〜6 | ピーク2の染色体・開始・終了（同じ座標系） |
| 7 | 両ピークを結ぶ PET 数 |
| 8 | Q 値 |

`sample.stats.txt` には次の2行を追加します。

| 行 | 内容 |
|---|---|
| `putative interactions` | 検定した候補対の数。同じ染色体にあり、中心間距離が自己ライゲーションの閾値より遠く `--maxinteractingdist` より近く、支持 PET が1件以上あるピーク対。 |
| `significant interactions` | 有意なピーク対の数。`sample.interactions.fdr.mango` の行数。 |

## 引数

### 入力と候補対の選択

この表の引数は `stage5`、`stage5-preprocess`、`stage5-model` に共通です。

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--bedtoolsgenome` | 必須 | タブ区切り2列（染色体名、長さ bp） | 対象染色体の一覧とリードを延長する際の境界。Stage 4 と同じ参照を使う。 |
| `--outdir` | 任意 | ディレクトリ、既定 `.` | 上記3ファイルを読み、各結果を書く場所。 |
| `--prefix` | 任意 | ファイル名の接頭辞、既定 `mango` | 入出力名に使う。Stage 3・4 とそろえる。 |
| `--bedtoolspath` | 任意 | 実行ファイル名またはパス、既定 `NULL` | 既定では PATH 上の `bedtools` でリードの延長とピークとの重なりを計算する。 |
| `--extendreads` | 任意 | 整数 bp、既定 `120` | 鎖の向きに沿って各リードをこの長さだけ延ばし、重なるピークを求める。 |
| `--distcutrangemin` | 任意 | 下限 bp、既定 `1000` | 自己ライゲーションの閾値を推定するために集計する PET 距離の下限。0より大きく、下限ちょうどの PET は除く。 |
| `--distcutrangemax` | 任意 | 上限 bp、既定 `100000` | 同じ集計の上限。`--distcutrangemin` より大きい値を指定し、上限ちょうどの PET は除く。 |
| `--biascut` | 任意 | 比率、既定 `0.05` | 同じ鎖向きの PET 数を S、異なる向きを D とし、`(D−S)/(D+S)` がこの値を初めて下回る距離ビンを自己ライゲーションの閾値にする。 |
| `--maxinteractingdist` | 任意 | 距離 bp、既定 `1000000` | ピーク中心間距離の上限。候補は推定した自己ライゲーション閾値より遠く、この上限より近い対。 |
| `--chrominclude` | 任意 | 染色体名のカンマ区切り、既定 `NULL` | 候補対と背景の計算対象を指定する。省略時は染色体長ファイルで名前に `_` を含まない染色体を使う。 |
| `--chromexclude` | 任意 | 染色体名のカンマ区切り、既定 `NULL` | 選択した染色体からさらに除く。例は `chrM,chrY`。 |

### 背景モデルの推定

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--numofbins` | 任意 | 整数、既定 `50` | `stage5` と `stage5-model` で距離・深さのモデルに使うビン数。候補対数が少なければその数まで減らす。推定には少なくとも4ビン、4対、4種類のピーク間距離が必要。 |

### 多重検定と有意判定

次の引数と出力設定は `stage5` で使います。

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--MHT` | 任意 | `all`（既定）または `found` | 多重検定に使う検定数。`all` は深さが得られ、距離条件を満たすすべてのピーク対、`found` は支持 PET を観測した候補対を数える。 |
| `--corrMethod` | 任意 | `BH`（既定）、`fdr`、`BY`、`bonferroni`、`holm`、`hochberg`、`hommel`、`none` | P 値の多重検定補正法。`fdr` は BH と同じ。`none` では未補正の P 値で判定する。 |
| <a id="fdr"></a>`--FDR` | 任意 | 数値、既定 `0.05` | 有意対の Q 値の上限。この値**未満**の対を出す。 |
| `--minPETS` | 任意 | 支持 PET 数、既定 `2` | 有意対に必要な支持数の下限。この値**以上**の対を出す。 |

### 出力の選択

| 引数 | 必須／任意 | 値と既定値 | 何に効くか |
|---|---|---|---|
| `--reportallpairs` | 任意 | `TRUE` / `FALSE`、既定 `FALSE` | `TRUE` で検定した全候補を `sample.interactions.all.mango` にも保存する。同じ接頭辞で `FALSE` にして再実行すると、成功時に以前の全候補表を削除する。 |
| `--verboseoutput` | 任意 | `TRUE` / `FALSE`、既定 `FALSE` | `TRUE` で相互作用表を P 値、Q 値、モデル予測値を含むヘッダー付き18列にする。 |

## stage5-preprocess

自己ライゲーションの閾値や、検定前のピーク対ごとの支持数を確認したいときに使います。受け付けるのは上の「入力と候補対の選択」の引数です。

```bash
mango-chiapet stage5-preprocess --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

ピークの深さ、距離集計とその図に加えて `results/sample.candidates.tsv` を保存し、候補作成で終了します。閾値は標準出力の `self-ligation cutoff`、各対の支持数は表の `PETs` 列にあります。

## stage5-model

背景モデルの当てはまりを調べたいときに使います。受け付けるのは「入力と候補対の選択」の引数と `--numofbins` です。どちらの補助コマンドも Stage 3・4 のファイルから直接実行できます。

```bash
mango-chiapet stage5-model --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

候補作成から2回のモデル推定まで実行します。`stage5-preprocess` の出力に加えて、`results/` に距離・深さのモデル表（`sample.*_model.1.text`、`sample.*_model.2.text`）、診断図 `sample.models.pdf`、候補対ごとの予測値 `sample.model-predictions.tsv` を保存します。
