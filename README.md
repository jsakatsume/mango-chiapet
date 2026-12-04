# Mango ChIA-PET

ChIA-PET 解析ツール Mango の Python・Rust 移植版です。Stage 1 でペア FASTQ のリンカー分類とトリミングを行い、Stage 2 で `same` の両端をマッピングします。Stage 3 で両端をペアに戻して PCR 重複を除き、Stage 4 でピークを検出・統合します。Stage 5 でピーク対の P 値・Q 値を計算して有意な相互作用を出力し、Stage 6 で中間ファイルを圧縮できます。[移植計画と旧版との比較結果](docs/porting-plan.md)

## 開発環境

対象は Linux x86_64 と CPython 3.12 です。uv、rustup、C リンカーを用意し、プロジェクトのルートで実行します。全テストの実行には Bowtie 1.3.1 の `bowtie` と `bowtie-build`、GNU `sort`、MACS2 2.2.6 の `macs2`、BEDTools 2.30.0 の `bedtools` を PATH に用意します。Rust の版は `rust-toolchain.toml`、Python と Rust の依存は `uv.lock` と `Cargo.lock` で固定しています。

```sh
uv sync --locked --python 3.12
uv run --locked mango-chiapet --help
uv run --locked python -I -m unittest discover -v -s tests
```

## 実行履歴

各ステージは `<outdir>/<prefix>.mango.log` に1行1件の JSON を追記します。`stage5-preprocess` と `stage5-model` も個別に記録します。各行の `time` は UTC、`run_id` はコマンドを1回実行するごとに付くIDです。同じ接頭辞で並行実行した場合も、同じIDの行をたどれば1回分の履歴を読めます。

| `event` | 確認できる内容 |
|---|---|
| `start` | ステージ名、移植版のバージョン、入力パス、作業ディレクトリ、既定値を含む実行パラメーター |
| `tool`・`tool_stderr` | 外部コマンドの名前・バージョンと、実行中の標準エラー出力。版を取得できなかった場合は `version` が `null` |
| `quality_encoding`・`warning` | Stage 2 が R1・R2 それぞれに採用した品質形式、移植版が出した警告 |
| `end` | 成否、所要秒数、件数、実際に書き込んだファイル（`written`）と削除したファイル（`removed`）。失敗時は処理名（`operation`）と原因（`error`） |

たとえば `jq` があれば、次のコマンドで実行順にステージ・成否・実行ID・失敗理由を一覧できます。

```sh
jq -r 'select(.event == "end") | [.stage, .status, .run_id, (.error // "")] | @tsv' results/tiny.mango.log
```

`.stats.txt` には解析件数が入ります。失敗した再実行もログに残ります。Stage 6 では一部の圧縮に成功した後で別のファイルの検証に失敗する場合があり、そのときも `written` と `removed` で完了分を確認できます。出力先がまだない場合はログ用に作成します。Stage 6 で元ディレクトリがなければ、スキップした履歴だけが残ります。

## Stage 1

合成6ペアの例をプロジェクトのルートから実行できます。

```sh
uv run --locked mango-chiapet stage1 \
  --fastq1 tests/fixtures/tiny/tiny_1.fastq --fastq2 tests/fixtures/tiny/tiny_2.fastq \
  --outdir results --prefix tiny
```

入力は4行形式の FASTQ または `.gz` です。どちらも LF・CRLF の改行を受け付け、出力 FASTQ の改行は LF に統一します。複数の組は `--fastqdir DIR` で指定します。同じ接頭辞の `*_1.fastq.gz` と `*_2.fastq.gz`（または `*_R1.fastq.gz` と `*_R2.fastq.gz`）を組にし、接頭辞の順で処理します。連結 gzip も順に読み込みます。

旧版と同じ既定値でリンカー A/B を完全一致で検索し、両端がトリミング後に15〜25 bpのペアを出力します。`--linkerA`、`--linkerB`、`--minlength`、`--maxlength` で変更できます。`--singlelinker` は A のみを検索し、`--keepempty` は片端だけでリンカーが一意に見つかったペアを `same` に含めます。

この例は `results/` に `tiny_{1,2}.{same,chim}.fastq` の4本と `tiny.stats.txt` を作成します。集計は長さフィルタ前の件数です。合成例では `same` 4組のうち3組が FASTQ に残ります。read ID・ペア数の不一致、レコードの途中終了、gzip の破損を検出した場合は終了コード 1 を返し、同じ接頭辞の既存の結果を保持します。

## Stage 2

Stage 1 と同じ `--outdir` と `--prefix` を指定します。`--bowtieref` は解析対象ゲノムの Bowtie 1 インデックスのベース名です。たとえば最初のファイルが `/refs/genome.1.ebwt` なら次のように実行します。

```sh
uv run --locked mango-chiapet stage2 \
  --outdir results --prefix tiny --bowtieref /refs/genome --threads 2
```

`tiny_{1,2}.same.fastq` を片端ずつマッピングし、GNU sort で並べたヘッダーなしの `tiny_{1,2}.same.sam` を保存します。既定は短鎖向けの完全一致（`-v 0`）で、`--shortreads FALSE` は旧版の長鎖設定（`-n 2 -l 50 --best`）を使います。`--threads` の既定は1です。Bowtie の実行ファイルは `--bowtiepath` で指定できます。

品質スコア形式の既定は Phred+33（`--quality-encoding phred33`）です。Phred+64 の入力には `--quality-encoding phred64`、Solexa の入力には `--quality-encoding solexa` を指定します。どの形式も R1・R2 の両方に適用されます。

過去の解析で使った自動判定を再現するには `--quality-encoding legacy` を指定します。R1・R2 ごとに先頭最大1万件の FASTQ ヘッダーを調べ、`0` があれば Phred+33、`0` がなく `=` があり `A` がなければ Solexa、それ以外は Phred+64 を使います。どの指定でも、両端の処理が成功してから SAM を配置するため、失敗時には既存の SAM 2本を保持します。

## Stage 3

Stage 2 のヘッダーなし SAM 2本を読み込みます。出力ディレクトリと接頭辞は Stage 2 と同じものを指定します。

```sh
uv run --locked mango-chiapet stage3 --outdir results --prefix tiny
```

正規化したリード名（QNAME）で両端を照合し、R2 の出現順で `tiny.bedpe` を書き出します。片側の SAM にしか行がないペアと両端未マップのペアは除きます。両方の行があり片端だけ未マップなら、マップされた端を先にして残します。座標は 0 始まり、終了位置は開始位置に SAM の配列長を加えた値です。

R1 と R2 に同じ名前が1件ずつあれば、通常のペアとして照合します。同じ側で正規化後の名前が重複すると、その側（R1 または R2）と名前を表示して停止し、前回の出力を保持します。

両端の染色体と開始座標が一致するペアのうち、最初の1件を `tiny.rmdup.bedpe` に残します。旧版と同じく、最初の端の染色体と 1,000 万 bp 区間でまとめ、区間が初めて現れた順に出力します。このファイルを旧版 Stage 4 に渡せます。

`tiny.stats.txt` には Stage 3 の PET 集計5項目を記録し、既存の Stage 1 集計も保持します。合成6ペアの例では BEDPE は3行、うち重複1件を除いた2行が残ります。

`tiny.PET.distances.pdf` は重複除去後の BEDPE の先頭100万行を読み、開始座標の差（5列目 − 2列目）が正の PET を使って、`log10` 距離の密度を描きます。旧版に合わせて染色体名では絞り込みません。`--npets4dist N` で読む行数を指定でき、`-1` は全行です。正の距離が2件未満なら、警告を出して PDF を省略し、BEDPE と集計を保存します。

## Stage 4

Stage 3 の `.rmdup.bedpe` と同じ出力先・接頭辞を指定します。`--bedtoolsgenome` はマッピングに使った参照の染色体名と長さをタブ区切りで記したファイルです。ヒトのデータで MACS2 に断片長を推定させる例です。

```sh
uv run --locked mango-chiapet stage4 \
  --outdir results --prefix sample --bedtoolsgenome /refs/hg38.chrom.sizes --gsize hs
```

各 PET のマップ済みの端について鎖の向きを反転し、`sample.tagAlign` を作ります。MACS2 が検出したピークは `sample_peaks.narrowPeak` に、両側を既定の 500 bp ずつ拡張して重なる区間と隣接区間を統合した結果は `sample_peaks.slopPeak` に書き出します。`--MACS_qvalue` の既定は 0.05 です。`--MACS_shiftsize 100` のように指定すると、MACS2 に `--nomodel --extsize 100` を渡せます。

既存のピークを使う場合は、名前を第4列に持つ BED または narrowPeak を `--peakinput` で渡せます。gzip 入力にも対応します。下の例はピークを拡張・統合してから、blacklist に重なる区間を丸ごと除きます。

```sh
uv run --locked mango-chiapet stage4 \
  --outdir results --prefix sample --bedtoolsgenome /refs/hg38.chrom.sizes \
  --peakinput peaks.bed --peakslop 500 --blacklist blacklist.bed
```

この経路で生成するのは slopPeak と集計です。Stage 5 に続ける場合は、同じ接頭辞の tagAlign を別途用意します。`.stats.txt` の `peaks` は拡張前の件数です。既存ピークに BED ヘッダー行があれば、旧版と同じくこの件数に含みます。`mergedpeaks` は統合・blacklist 適用後の区間数です。最終区間が空なら旧版と同じく終了コード 1 を返します。失敗時には前回成功時の結果を保持します。

## Stage 5 の前処理

`stage5-preprocess` は Stage 3 の `.rmdup.bedpe`、Stage 4 の `.tagAlign` と `_peaks.slopPeak`、同じ参照の染色体長を読み込みます。合成122 PET の比較例はリポジトリのルートから実行できます。

```sh
mkdir -p results/stage5
cp tests/fixtures/stage5/inputs/model* results/stage5/
uv run --locked mango-chiapet stage5-preprocess --outdir results/stage5 --prefix model \
  --bedtoolsgenome tests/fixtures/stage5/inputs/genome.tsv
```

| 出力 | 内容と合成例での結果 |
|---|---|
| `model_peaks.slopPeak.depth` | tagAlign の各端を鎖の向きに既定で120 bp延長し、重なったタグ数をピークごとに記録します。この例では12ピークです。 |
| `model.distance.txt` | 同一染色体上の PET を距離の対数で50ビンに分け、同鎖数・異鎖数・比・自己ライゲーションのバイアスを記録します。最初にバイアスが 0.05 を下回るビンから求めた閾値は 1,456.3 bp です。 |
| `model.distance.pdf` | 同じ50ビンについて、横軸に PET 距離（対数目盛）、左軸に同鎖・異鎖の比の `log2`、右軸に自己ライゲーションのバイアスを描きます。赤の破線は `--biascut`、黒の縦線は推定した距離閾値です。閾値が `NA` の場合は縦線を省略します。 |
| `model.candidates.tsv` | BEDPE の元の鎖で各端を延長し、両端が重なるピーク対に PET を集計します。ピーク中心間の距離が閾値を超え、上限の 1,000,000 bp 未満となる観測対は47対です。 |

候補対表の先頭11列は旧版の詳細出力と共通です。`peak1`・`peak2` は各ピークの深度、`PETs` はその対を支持する PET 数です。末尾の `depth_product` は2つの深度の積で、次のモデル当てはめに使います。

候補対の集計では BEDPE の1行を1つの PET として扱います。複数行に同じ PET 名があっても、左右の端は同じ行の中で組み合わせます。片端が複数のピークに重なる場合は、その PET が支持する各ピーク対を数えます。

`--extendreads` は両方の重なり判定に使います。距離閾値の推定範囲は `--distcutrangemin`・`--distcutrangemax`（既定 1,000〜100,000 bp、両端を除く）、バイアスの閾値は `--biascut`、候補対の距離上限は `--maxinteractingdist` で指定できます。同鎖・異鎖の両方が入るビンが1つもない場合は旧版と同じく失敗します。両方が入るビンがあってもバイアス条件を満たすビンがなければ、閾値は `NA`、候補は0対です。

候補対と背景モデルには同じ染色体を使います。既定では染色体長ファイルの順に並べ、名前に `_` を含む染色体を除きます。`--chrominclude` で対象と順序、`--chromexclude` でそこから除く名前をカンマ区切りで指定できます。名前の前後の空白と末尾のカンマを許容し、同じ染色体を複数回指定しても最初の位置で一度だけ集計します。

`--chrominclude` に染色体長ファイルにない名前を指定するとエラーになります。`--chromexclude` の名前が選択中の染色体に含まれない場合は、その名前を警告して処理を続けます。距離条件を満たす背景対がない染色体は背景に0対を加えます。深度表と距離分布は全入力から求めます。

## Stage 5 の背景モデル

`stage5-model` は上記と同じ入力・引数で前処理から2回の当てはめまでをまとめて実行します。ビン数は既定で50、保存済みの旧版との比較例では8です。

```sh
uv run --locked mango-chiapet stage5-model --outdir results/stage5 --prefix model \
  --bedtoolsgenome tests/fixtures/stage5/inputs/genome.tsv --numofbins 8
```

前処理の3表に加え、距離とピーク深度について、観測 PET と全ピーク対のモデル表を各回に出力します（`model.{distance,depth}_{IAB,combo}_model.{1,2}.text` の8本）。この例では可能な65対のうち47対に PET が観測され、初回の当てはめには118 PETを使います。強い1対の26 PETを除いて92 PETで再推定し、47対すべてに2回目のモデルを適用します。

`model.model-predictions.tsv` は候補対名、2回目の4つのスプライン予測値、二項分布の背景確率 `p_binom` を記録します。モデルを作れない入力（候補が4対未満、深度の異なるビンが不足する場合など）では、このモデル専用コマンドは終了コード1を返し、直前の出力を保持します。[合成データと比較条件](reference/README.md#stage-5-の比較基準)

## Stage 5 の相互作用出力

`stage5` は Stage 3・4 の出力から前処理、モデル推定、最終検定をまとめて実行します。上記の合成データでは次のコマンドで全47対と有意1対の詳細を確認できます。

```sh
uv run --locked mango-chiapet stage5 --outdir results/stage5 --prefix model \
  --bedtoolsgenome tests/fixtures/stage5/inputs/genome.tsv --numofbins 8 \
  --reportallpairs TRUE --verboseoutput TRUE
```

`.interactions.fdr.mango` には `Q < FDR` かつ `PETs >= minPETS` を満たす対が入ります（既定は `--FDR 0.05 --minPETS 2`）。通常はヘッダーなしの8列で、両ピークの BED 座標6列、PET 数、Q 値の順です。`--reportallpairs TRUE` で全観測対の `.interactions.all.mango` を追加し、`--verboseoutput TRUE` で各表を深度・距離・背景確率・P 値を含むヘッダー付き18列にします。

同じ出力先・接頭辞で `stage5` を再実行し、`--reportallpairs FALSE` を指定するかオプションを省略すると、正常終了時に有意対表と集計を更新し、前回の全候補表を削除します。データ不足で有意対が0件になった場合も同様です。再実行が失敗した場合は、前回の全候補表・有意対表・集計を保持します。削除したファイルや失敗理由は `.mango.log` で確認できます。

既定の `--corrMethod BH --MHT all` は距離条件を満たす全組合せを検定数とし、`--MHT found` は観測対数を使います。合成例の有意対は26 PETで、検定数65のとき Q は約 `3.76e-24`、検定数47では約 `2.72e-24` です。

深度表と距離分布を保存し、`.stats.txt` に候補数と有意対数を記録します。候補数、候補間距離の種類数、使用ビン数のいずれかが4未満なら正常終了し、通常形式は0バイト、詳細形式はヘッダー1行の相互作用表になります。モデル表8本と各対の背景確率を個別に調べるには `stage5-model` を使います。

`stage5` と `stage5-model` は `.distance.pdf` に加え、モデルを推定できた場合に `.models.pdf` を出力します。上段は距離、下段はピーク深度の積（横軸はいずれも `log10`）、左列は観測 PET、右列は比較対象の全ピーク対です。点には2回目のビンの確率、線には採点時の上下限制限をかける前のスプライン予測を使います。空ビンは描画から除きます。`stage5` がモデル不足で空の相互作用表を返した場合、以前の同名モデル PDF も取り除きます。

## Stage 6

中間ファイルを使う解析が終わったら、同じ出力先と接頭辞で実行します。必要な外部コマンドは GNU `gzip` です。

```sh
uv run --locked mango-chiapet stage6 --outdir results --prefix tiny
```

圧縮対象は `tiny_{1,2}.{same,chim}.fastq` の4本、`tiny_{1,2}.same.sam` の2本、`tiny.bedpe`、`tiny.tagAlign` です。`tiny.rmdup.bedpe`、ピーク、集計、相互作用の結果はそのまま残ります。

各ファイルを同じファイルシステム上で圧縮し、`gzip -t` が成功してから `.gz` を配置して元ファイルを削除します。空の元ファイルは残します。元ファイルと `.gz` が両方あれば、空でない元ファイルを優先します。`.gz` だけなら再検証し、両方ともなければスキップします。失敗したファイルがあっても残りを処理し、最後に終了コード 1 と対象のパスを返します。原因を解消した後は同じコマンドを再実行できます。

たとえば Stage 3 から再開するには、両端の SAM を展開します。`-k` を付けると圧縮版も手元に残ります。

```sh
gzip -dk -- results/tiny_1.same.sam.gz results/tiny_2.same.sam.gz
uv run --locked mango-chiapet stage3 --outdir results --prefix tiny
```

Stage 5 から再開する場合は、同じ要領で `.tagAlign.gz` を展開し、保存済みの `.rmdup.bedpe` と `_peaks.slopPeak` を合わせて使います。

## wheel のビルド

```sh
uv build --wheel --python 3.12
```

wheel は `dist/` に生成されます。CI は別の仮想環境にこの wheel をインストールし、CLI と Rust 拡張を確認します。

旧版との比較には[参照環境と検証手順](reference/README.md)を使います。
