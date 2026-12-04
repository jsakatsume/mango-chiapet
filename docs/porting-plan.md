# Mango の Python・Rust 移植計画

最初のマイルストーンは、固定した旧版で得た解析結果を保存し、同じ入力を新しい Python・Rust パッケージのテストに使える状態にすること。初期対象は Linux x86_64 のコマンドライン実行とする。Bowtie 1、BEDTools、MACS2 の版をそろえ、実装の置き換えによる差を段階ごとに検出する。

## 2026-12-04 時点の進捗

| 項目 | 現在地 |
|---|---|
| 旧版の動作基準 | 固定コミットを G++ 9.5／C++17 でビルドした。合成 FASTQ 6組による Stage 1〜3 の入力、4本の出力 FASTQ、重複除去前後の BEDPE、PET 集計を保存し、再実行で一致を確認した。read ID 不一致時は終了コード 1 で停止した。[入力と期待出力](../tests/fixtures/tiny/) |
| Python・Rust の基盤 | CPython 3.12／Linux x86_64 用の wheel 0.1.0 を生成した。新しい仮想環境にその wheel をインストールし、CLI のヘルプ表示と Rust 拡張の読み込みの2テストに合格した。[開発・ビルド手順](../README.md) |
| 参照用 Docker 環境 | 作業専用の rootless BuildKit で新規ビルドしたイメージ内で、合成6ペアの Stage 1〜3、ID 不一致時の停止、MACS2 単体のピーク検出を確認した。GitHub Actions での実行は未確認。[イメージ ID と検証結果](../reference/README.md#2026-12-03-の検証記録) |
| 実データの準備 | ENCODE の HUVEC CTCF ChIA-PET（ENCSR404FPI、3反復）を共用サーバーの `data/local/ENCSR404FPI/fastq` から参照できる。反復1の先頭1万ペアで旧版 Stage 1 の比較基準を作成した。[設定・件数・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-1-比較基準) |
| 解析処理の移植 | Stage 1・3 は Rust、Stage 2・4・5・6 の解析処理は Python で実装した。合成 FASTQ 446ペアから新規ピーク12件と有意な相互作用1対を旧版と通しで照合した。アーカイブと復元後の再開も別途確認した。HUVEC 反復1の全332,014,807ペアで Stage 1〜3 と tagAlign が一致し、147 bp固定の新規ピークは両版とも0件だった。先頭5,000万ペアと公開ピークを使った比較では統合32,157区間と候補550対が一致し、chr13 に限定するとモデル表8本・有意1対が一致した。[HUVEC 全量の結果](../reference/README.md#encsr404fpi-反復1の全量比較)・[公開ピークによる Stage 5 の結果](../reference/README.md#encsr404fpi-反復1の-stage-5-背景モデル) |
| K562 RAD21 の全量検証 | 生物学的反復1の253,613,068ペアから固定旧版・移植版で Stage 1〜5 を完走した。MACS2 の新規ピーク34,957件、候補25,486対の座標と PET 数、有意な1,554対が一致し、全候補の P・Q が既定の許容差内に収まった。[全量比較と再生成手順](../reference/README.md#k562-rad21-反復1の全量比較) |

### 直近の作業と完了条件

1. **参照用 Docker イメージの検証（完了）。** 新規イメージで合成6ペアの出力と異常系を再現し、イメージ ID と検証結果を記録した。
2. **実データの Stage 1 比較基準（完了）。** 反復1の先頭1万ペアについて、旧版の2回の実行で分類件数と出力4本の FASTQ が一致した。入力・集計・出力の [SHA-256](../reference/encode-rep1-stage1.sha256) を保存した。
3. **Stage 1 の Rust 移植（完了）。** 合成6ペア・ENCODE 1万ペアの双方で4本の FASTQ がバイト単位で一致し、フィルタ前の分類件数も一致した。合成データでは Rust の出力から旧版の Stage 2・3 を実行し、重複除去前後の BEDPE（3行・2行）も一致した。[比較テスト](../tests/test_stage1.py)
4. **Stage 2 の Python 移植（完了）。** 合成6ペアで Rust 版 Stage 1 と Python 版 Stage 2 を続けて実行し、両 mate の SAM が旧版とバイト単位で一致した。この SAM を旧版 Stage 3 に渡した重複除去前後の BEDPE（3行・2行）も一致した。別の合成6ペアで逆鎖・未マップ・複数箇所へのマップ・ミスマッチ・異なる品質スコア形式を含め、短鎖／長鎖と1／2スレッドの4条件でも両 SAM が旧版と一致した。片端が複数箇所にマップされると、その端の SAM 行は省かれ、一意にマップされた mate の行が残る。[Stage 2 の回帰テスト](../tests/test_stage2.py)
5. **Stage 3 の Rust 移植（BEDPE・PET 集計は完了）。** 合成6ペアから重複除去前3行、除去後2行を再現し、Stage 1・3 の集計9項目も一致した。別の SAM で行順・行数の違い、同一 QNAME の再出現、逆鎖、片端未マップ、染色体や 1,000 万 bp 区間をまたぐ出力順を照合した。診断用の距離分布 PDF は Python で移植した（項目18）。[Stage 3 の回帰テスト](../tests/test_stage3.py)
6. **Stage 4 の Python 移植（完了）。** 旧版と同じ MACS2 2.2.6 と BEDTools 2.30.0 を呼び出す。下記の40ペアで新版 Stage 1〜4 を通した tagAlign と両ピークファイルが旧版とバイト単位で一致した。別の合成 BEDPE 3,600ペアで MACS2 に断片長を推定させ、180件の narrowPeak と slopPeak が旧版と一致した。未ソートの既存ピーク3件は既定の拡張・統合後に2区間、blacklist 適用後に1区間となり、座標・名前・集計とも一致した。全区間除外時は旧版と同じく終了コード 1 になる。[Stage 4 の回帰テスト](../tests/test_stage4.py)
7. **Stage 6 の Python 移植（完了）。** 合成43ペアの Stage 1〜4 出力を複製し、旧版と新版の Stage 6 を各2回実行した。対象8本の gzip がバイト単位で一致し、各展開結果も元ファイルと一致した。空・欠損・既存アーカイブ破損を含む場合の処理と終了コードも照合した。SAM 2本を復元した新版 Stage 3 は重複除去前後の BEDPE を再現した。tagAlign を復元した旧版 Stage 5 は圧縮前と同じ距離表・相互作用出力を生成した（有意な対は0件）。[Stage 6 の回帰テスト](../tests/test_stage6.py)
8. **Stage 5 の比較基準（完了）。** 合成122 PET・12ピークで固定版の Stage 5 を2回実行し、ピーク深度、距離分布、モデル表8本、候補47対と有意1対の詳細出力を保存した。P・Q の比較許容差を定め、通常の8列出力が詳細出力の対応列と一致することも確認した。[基準値・数値比較の条件・再生成手順](../reference/README.md#stage-5-の比較基準)
9. **Stage 5 の前処理（完了）。** 合成122 PETでピーク深度表12行と距離分布表50ビンが旧版と一致した。距離閾値は 1,456.3 bp。距離条件を満たす65組合せのうち、観測された47対の座標・順序・両ピークの深度・PET 数・距離が旧版の詳細出力と一致した（計118 PET）。別の合成染色体を加えた比較でも、複数ピークへの重なり、同じ PET 名の再出現、深度0のピークを含む53対が旧版の前処理と一致した。[回帰テスト](../tests/test_stage5.py)
10. **Stage 5 の背景モデル（完了）。** NumPy・SciPy で旧版のビン分け、平滑化スプライン、初回の二項上側確率による強い対の除外を再現した。合成122 PET・8ビンで初回118 PET、2回目92 PETのモデル表8本がバイト単位で一致した。47対の4つの予測値と二項分布の背景確率も相対許容差 `1e-8` で一致した。2染色体・12ビンの例でも中間表8本、95対の予測値と背景確率を照合した。[モデルの回帰テスト](../tests/test_stage5.py)
11. **Stage 5 の最終出力（完了）。** 合成122 PET・8ビンの全47対について、通常8列・詳細18列を旧版と照合した。座標・PET 数・行順は一致し、P・Q の最大相対誤差は `1.3e-11` 以下。有意な1対は26 PET、Q は BH 補正の `--MHT all`（65検定）で約 `3.76e-24`、`found`（47検定）で約 `2.72e-24`。候補が0対・2対、または使用ビン数が3の場合には、指定形式の空の表と集計値が旧版と一致した。距離閾値と背景モデルの診断用 PDF は項目18で照合した。[Stage 5 の回帰テスト](../tests/test_stage5.py)
12. **ENCODE 実データの Stage 2 照合（完了）。** 反復1の先頭1万ペアから得た `same` 13ペアを共通の hg38 インデックスにマッピングした。R1・R2 とも一意にマップしたリードは各6本、両端が一意のペアは4組。旧版と移植版で件数と SAM 2本（R1 は9行、R2 は12行）が一致した。[実行条件・SHA-256・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-2-比較基準)
13. **ENCODE 実データの Stage 3 照合（完了）。** 旧版と移植版で重複除去前後の BEDPE（各6行）と PET 集計5項目が一致した。6ペアの内訳は両端マップ4、片端マップ2で、PCR 重複は0件。[件数の内訳・SHA-256・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-3-比較基準)
14. **ENCODE 実データの Stage 4 照合。** 反復1の先頭1万・100万・1,000万・5,000万ペアで tagAlign が各10・696・6,407・27,244行となり、すべてバイト単位で一致した。両版とも MACS2 の自動推定に必要なピーク対は0件、147 bp固定で呼んだピークも0件だった。既存ピーク入力では反復1の公開47,567区間を同じ32,157区間に統合した。FASTQ から新規ピークが得られる実データでの照合は、項目21の K562 で完了した。[入力・SHA-256・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-4-比較基準)
15. **ENCODE 実データの Stage 5 前処理（完了）。** 先頭5,000万ペアと反復1の公開ピークを使い、深度表6,486行、距離分布50ビン、候補550対（557 PET）が行順を含めてバイト単位で一致した。自己ライゲーションの距離閾値は両版とも 1,098.5 bp。[入力・SHA-256・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-5-前処理)
16. **ENCODE 実データの Stage 5 背景モデル・採点を照合した。** 結果は、背景モデルに使う染色体によって異なる。[終了コード・数値誤差・再生成手順](../reference/README.md#encsr404fpi-反復1の-stage-5-背景モデル)

    - **全染色体（既定）**では、chrY に距離条件を満たす比較用ピーク対がなく、両版とも採点前に停止した。
    - **chrY を除く場合**は、初回のモデル表4本が一致した。2回目の計算から外す対が0件だったため、旧版は空の表を更新しようとして停止した。移植版は550対を採点し、有意な対は0件だった。空の表の更新を飛ばす条件を1行加えた診断用の旧版でも、550対の採点結果が一致した。
    - **chr13 だけの場合**は、元の旧版と移植版で2回のモデル表8本、候補8対の採点結果、有意と判定した1対が一致した。旧版は結果を書き出した後、診断図の作成中に停止した。

17. **ENCODE 実データの Stage 6 アーカイブと復元（完了）。** 反復1の先頭1万ペアで旧版・移植版の gzip 8本がバイト単位で一致し、展開するとすべて元の内容に戻った。再実行では8本とも圧縮済みとして保持された。各版で SAM 2本を復元して Stage 3 を再実行し、重複除去前後の BEDPE（各6行）と PET 集計5項目が保存済みの基準と一致した。[再現手順とチェックサム](../reference/README.md#encsr404fpi-反復1の-stage-6-アーカイブと復元)

18. **Stage 3・5 の診断用 PDF（完了）。** Matplotlib で旧版と同名・同寸法の3図を出力する。ENCODE 反復1の先頭1万ペアで、Stage 3 の密度曲線512点と固定版 R の密度値の最大絶対差は `7e-16` 未満。合成122 PET・8ビンで、Stage 5 の2回目のモデル4図・計32点のスプライン予測の最大絶対差は `9e-14` 未満。公開ピークと先頭5,000万ペアを使った chr13 条件でもモデル図が完成し、全8対の採点と有意1対を再確認した。[Stage 3 の使い方](../README.md#stage-3)・[Stage 5 の使い方](../README.md#stage-5-の相互作用出力)

19. **FASTQ から有意な相互作用までの通し検証（合成データで完了）。** 同じ446ペアを旧版と移植版に入力し、MACS2 で新規に検出した12ピーク、全47候補対の座標と PET 数、有意な1対（26 PET）が一致した。全候補の P・Q は既定の許容差内で一致した。[実行条件と再生成手順](../reference/README.md#合成-fastq-から有意な相互作用までの通し検証)・[回帰テスト](../tests/test_end_to_end.py)

同じ合成122 PETを既定の50ビンで実行すると、旧版は候補数に合わせて47ビンに減らし、深度の同順位によって空ビンが12個生じた。この条件でも両回のモデル表8本と予測値は一致した。旧版は相互作用の表を書いた後、診断図の作成中に `vector size cannot be NA` で終了した。モデルの照合には作図前の出力を使用した。

Stage 4 への引き継ぎは、20 kb の合成ゲノムに40ペアを集中させて検証した。R1 は 0 始まりの位置 5000〜5039 から各20 bp の逆相補配列、R2 は 5100〜5139 から各20 bp の順配列とし、各端にリンカー A を付けた。新版 Stage 1〜3 の出力を旧版 Stage 4 に渡し、`--gsize 20000 --MACS_shiftsize 100` で実行した。旧版だけの実行と比べ、tagAlign の80行、narrowPeak と slopPeak の各1行がバイト単位で一致した。

追加で5染色体にまたがる合成 SAM 20万ペアを R1 と R2 で逆順に並べて処理した。重複除去前20万行、除去後18万行の SHA-256 と PET 集計5項目が旧版と一致した。Linux x86_64 で各1回、SAM 結合と重複除去のみを呼び出した際の経過時間・最大 RSS（プロセス起動を含む）は、旧版 R/C++ が 1.99 秒・149,172 KiB、Python/Rust が 0.35 秒・35,196 KiB。[HUVEC 反復1全量での資源使用量](../reference/README.md#全量での資源使用量)

### 実データ全量での検証

20. **HUVEC CTCF（ENCSR404FPI）反復1の全量比較（完了）。** 全332,014,807ペアから重複除去後の50,784 PET を得た。MACS2 に渡した tagAlign は両版とも81,927行。断片長自動推定に使えるピーク対は0件、147 bp固定で検出した新規ピークも0件で、両条件とも両版の Stage 4 が終了コード1だった。新規ピークを使う Stage 5 には到達しなかった。圧縮 FASTQ から Stage 3 完了まで、旧版は2時間57分26秒、移植版は56分57秒。出力を含む作業ファイルの論理サイズの最大は247.68 GiBと18.72 GiBだった。[実行条件・照合結果・資源使用量](../reference/README.md#encsr404fpi-反復1の全量比較)

21. **K562 RAD21（GSM1436264／ENCSR000FDB）反復1の全量比較（完了）。** ENCLB555ABA の技術反復2ラン（SRR1514665・SRR1514666）を共有 FASTQ から取り出し、全253,613,068ペアを同じ hg19 インデックスで解析した。Stage 1〜3 の FASTQ・SAM・BEDPE と、Stage 4 の tagAlign が一致した。MACS2 は新規ピーク34,957件を検出し、拡張・統合後の32,564区間が一致した。[入力と少量検証](../reference/README.md#k562-rad21-反復1の-stage-1-比較)・[全量の照合結果と再生成手順](../reference/README.md#k562-rad21-反復1の全量比較)

    Stage 5 は chr1〜22・chrX を対象に実行した。固定旧版と移植版で候補25,486対の座標と PET 数、有意な1,554対の集合が完全一致し、P・Q も全行で既定の許容差を満たした。実データで新規ピークと有意な相互作用の両方を再現する完了条件を達成した。[Stage 5 の数値比較基準](../reference/README.md#stage-5-の比較基準)

## 互換性の基準となる実装

調査対象は `nakatolab/mango_multithreads_wang` の `f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2`。R パッケージの `DESCRIPTION` は 1.2.1、起動スクリプト内の版は 1.2.0 なので、参照環境と期待出力にはコミット SHA を記録する。パッケージには `GPL (>= 2)` と記載されている。[対象コミット](https://github.com/nakatolab/mango_multithreads_wang/tree/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2)・[DESCRIPTION](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/DESCRIPTION)・[起動スクリプト](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L1-L15)

| Stage | 旧版の処理 | 引き継ぐファイルと挙動 |
|---|---|---|
| 1 | ペア FASTQ の ID 照合、リンカー分類、配列と品質のトリミング | 各 mate の `.same.fastq` と `.chim.fastq`。曖昧なペアは集計のみ。分類件数は長さフィルタを掛ける前に数える。 |
| 2 | `.same.fastq` を mate ごとに Bowtie 1 でマップし、GNU sort で並べる | ヘッダーなしの `_1.same.sam` と `_2.same.sam`。短鎖・長鎖モードで Bowtie 引数が異なる。 |
| 3 | 正規化した QNAME で SAM を結合し、BEDPE 化、PCR 重複除去 | `.bedpe` と `.rmdup.bedpe`。開始座標は SAM の POS から 1 を引く。重複判定は両端の染色体と開始座標に基づき、最初のレコードを残す。 |
| 4 | 重複除去後の PET から tagAlign を作り、MACS2 でピークを検出。BEDTools でピークを拡張・統合し、指定時は blacklist を適用 | `.tagAlign`、`_peaks.narrowPeak`、`_peaks.slopPeak`。`--peakinput` 指定時は供給したピークから進むため、続く Stage 5 には既存の tagAlign が必要。 |
| 5 | PET をピーク対に集約し、自己ライゲーションの距離閾値、距離・ピーク深度による補正、二項分布の上側確率、多重検定補正を計算 | `.interactions.fdr.mango` と、指定時の `.interactions.all.mango`。既定は BH 補正で `Q < FDR` かつ `PETs >= minPETS`。通常出力は座標6列・PET数・Qの8列。 |
| 6 | 明示指定時に対象の中間ファイルを gzip 圧縮し、検証を通したものから元ファイルを削除 | 空ファイルはスキップ。`.rmdup.bedpe` は保持する。通常の実行範囲は `--stages 1:5`。 |

両入口 `mango_SRA.R` と `mango_encode.R` を比較すると、この版の差は空白と改行だけで、SAM のソートキーも共通。実際のペアリングは C++ の `buildBedpe` が SAM1 をメモリ上のハッシュに格納し、SAM2 の QNAME で照合する。移植先は単一 CLI とし、SRA・ENCODE 形式の両方を入力テストに残す。[SRA 入口](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L17-L60)・[ENCODE 入口](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_encode.R#L17-L60)・[C++ の結合処理](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/src/mangoC.cpp#L340-L409)

`--fastqdir` は1組ならそのまま使い、複数なら対応する mate を同じ順序で連結する。旧版は連結 gzip を一時 FASTQ に展開する。最初の Rust 移植にはこの入力処理を選ぶ。連結 gzip を順に読めば、一時展開のディスク使用量を削減でき、結果は4本の FASTQ と4個のカウンタで直接照合できる。[レプリケート検出](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L367-L454)・[FASTQ 処理](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/src/mangoC.cpp#L95-L337)

## 旧版を動かして確認したこと

Linux x86_64 上で、Git blob のハッシュを照合したソースから旧版を一時ライブラリにインストールした。R 4.6.2、Rcpp 1.1.1.1.1、hash 2.2.6.4、optparse 1.8.2、readr 2.2.0 を使用。外部ツールは Bowtie 1.3.1、BEDTools 2.30.0、MACS2 2.2.6、GNU sort 9.4、gzip 1.12。

この環境の既定の G++ 13.3／C++20 では `src/mergesort.h` の `SSTR` のキャストでコンパイルに失敗した。ビルド専用の Makevars に `CXX = /usr/bin/g++-9 -std=gnu++17` と `CXXFLAGS = -O2 -g0` を指定し、`R_MAKEVARS_USER` をそのファイルに向けると、G++ 9.5.0 でソースを変更せずビルドできた。この組み合わせを参照環境の出発点とする。[該当ヘッダー](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/src/mergesort.h#L14-L17)

| 手元で実行したケース | 観測結果 |
|---|---|
| 20 kb の合成参照と6組の paired FASTQ、SRA 形式、2スレッド、Stage 1〜3 | total 6、same 4、chim 1、ambi 1。短い1組を除いて same FASTQ に3組を出力し、マッピング後に重複1組を除いた BEDPE は2行。 |
| 同じ6組を2レプリケートの `_R1/_R2.fastq.gz` に分け、1スレッドで実行 | 明示的な1組入力・2スレッドで得た4本の FASTQ、BEDPE、重複除去後 BEDPE とバイト単位で一致。 |
| 同じ配列を ENCODE 形式の read 名と mate コメントに変更 | Stage 1〜3 が完走し、BEDPE の座標・strand・件数が SRA 形式と一致。 |
| 2組目の R2 の ID を変更して Stage 1〜3 を指定 | 終了コード 1。Stage 1 で該当ペアの不一致を報告し、Stage 2 の SAM を生成しなかった。 |
| Stage 4 に既存ピーク3件を入力 | 既定の 500 bp 拡張と統合で2区間を出力。tagAlign の新規生成はなかった。 |
| Stage 1〜3 の出力に Stage 6 を2回実行 | 対象7ファイルの展開結果が元と一致し、重複除去後 BEDPE を保持。2回目も正常終了。 |

この小規模ケースは人のデータを用いずに再生成できる。参照配列は Python の `''.join(random.Random(17).choices('ACGT', k=20000))` を `chr1` としたもの。下表の開始位置は 0 始まりで、各位置から指定長を取り、末尾に旧版既定のリンカー A/B を付ける。品質は全塩基 `I`、名前は `@SRR000.<行番号>/<mate>`（どちらも 1 始まり）。`bowtie-build` でこの参照のインデックスを作り、`--stages 1:3 --threads 2`、明示した FASTQ・インデックス・出力先と、それ以外の既定値で上記の基準値が得られた。

| R1 開始 | R2 開始 | 両端の長さ（リンカー付加前） | R1 / R2 リンカー |
|---:|---:|---:|---|
| 200 | 2000 | 20 | A / A |
| 400 | 9300 | 20 | A / A |
| 200 | 2000 | 20 | A / A |
| 700 | 9000 | 20 | A / B |
| 600 | 9000 | 20 | なし / なし |
| 900 | 8000 | 12 | A / A |

## 最初に構築するコードベースと環境

Python 3.12 と Rust の単一リポジトリにする。Python は CLI、ステージ選択、ファイルパス、外部コマンドと終了状態を扱う。Rust はファイル単位で呼び出し、Python にカウンタを返す。1リードごとに Python と Rust の間でデータをコピーする必要がない。パッケージ名 `mango_chiapet` は仮称。[maturin の混成パッケージ構成](https://www.maturin.rs/project_layout.html)

```text
pyproject.toml           # Python 依存、CLI、maturin、拡張名 mango_chiapet._core
python/mango_chiapet/    # Python パッケージと CLI
Cargo.toml               # PyO3 を使う単一 crate
src/lib.rs               # Python に公開する Rust 拡張
tests/fixtures/          # 小さな入力、参照配列、実行条件、旧版の期待出力
tests/                   # CLI とステージ境界の比較
reference/               # 旧版用のコンテナ定義、Makevars、期待出力の再生成手順
```

### 旧版の参照環境

Ubuntu 24.04／linux-amd64 の Docker イメージを使う。リポジトリの `reference/` に Dockerfile、固定した依存バージョン、Makevars、期待出力の再生成手順を置く。以下はコンテナ内の配置案。旧版は Stage 1 単独でも起動時に Bowtie、BEDTools、MACS2 を確認する。[起動時の依存確認](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L218-L286)

| 対象 | インストール方法と配置 |
|---|---|
| R 4.6.2、G++ 9.5、Bowtie 1.3.1、Bash、GNU coreutils、gzip | Ubuntu・CRAN のパッケージ版を固定し、実行ファイルを `/usr/bin` に配置。 |
| BEDTools 2.30.0 | micromamba で Bioconda の検証済みビルド `h468198e_3` を `/opt/mango-tools` に導入。 |
| MACS2 2.2.6 | `/opt/mango-tools` の Python 3.9.7 用に、チェックサムを固定したソース配布物からビルド。Python 依存も固定する。[配布元](https://pypi.org/project/MACS2/2.2.6/) |
| 旧版 Mango と R パッケージ | Mango の固定コミットと依存パッケージを `/opt/mango/R-library` にインストール。旧版の起動スクリプトは `/opt/mango/src` に置き、ビルド時は G++ 9.5／C++17 を指定。 |

`/opt/mango-tools/bin` を PATH の先頭に置き、実行ファイルのパスと版を記録する。入力 FASTQ とゲノムインデックスは読み取り専用、出力先は書き込み可能でマウントする。期待出力にはイメージの digest、元コミット、入力のチェックサム、`LC_ALL=C`、引数、スレッド数を添える。

### 最初のマイルストーンの完了条件

1. 参照イメージを新規ビルドし、合成6ペアから同じ FASTQ、集計値、重複除去後の BEDPE 2行を再生成できる。read ID 不一致時の終了コード 1 と後続ステージの停止を再現し、MACS2 の `callpeak` の動作も確かめる。
2. 新パッケージの Python 依存を uv と `uv.lock`、Rust を `rust-toolchain.toml` と `Cargo.lock` で固定する。クリーンな Linux CI で maturin により wheel をビルドし、別の仮想環境にインストールして CLI の `--help` と `mango_chiapet._core` の import が通る。CLI 名 `mango-chiapet` は仮称。[uv のロックと同期](https://docs.astral.sh/uv/concepts/projects/sync/)・[maturin のモジュール配置](https://www.maturin.rs/project_layout.html)

### 共用サーバーでの後片付け

コンテナとイメージは作業単位で管理する。実行には `docker run --rm` を使い、正常終了・エラー・通常の中断時に、その作業で作成または取得したイメージも削除する。サーバー上でビルドする場合は、ベースイメージとビルドキャッシュも作業専用の一時ストレージに置き、終了時に破棄する。削除対象は作業 ID で特定し、実行中の別ジョブと他の利用者の資源を保護する。強制終了で後片付けが走らなかった場合は、次回開始時に終了済みの自分の作業分を回収する。[Docker のコンテナ終了時の削除](https://docs.docker.com/reference/cli/docker/container/run/#clean-up---rm)・[イメージの削除](https://docs.docker.com/reference/cli/docker/image/rm/)

クラスタで Apptainer を使う場合も、同じ参照イメージから作った SIF と変換キャッシュを作業専用の一時領域に置き、同じ終了処理で削除する。[Apptainer の OCI イメージ対応](https://apptainer.org/docs/user/latest/docker_and_oci.html)

## 段階的な移植と完了条件

| 順序 | 変更と旧版との接続 | 次に進む条件 |
|---|---|---|
| 1. Stage 1 | Rust で FASTQ 入力・分類・トリミングを実装。Python CLI が出した `.same.fastq` から旧版の `--stages 2:5` で続行する。 | 単一・二重リンカー、片側・両側リンカーなし、長さの境界、複数 gzip メンバーで4本の FASTQ と集計が一致。ID 不一致、件数不一致、途中で切れたレコードを検出。 |
| 2. Stage 2・3 | Python から同じ Bowtie を起動し、Rust で QNAME 照合、座標変換、重複除去を移植。出力した `.rmdup.bedpe` を旧 Stage 4 へ渡す。 | SAM の順序が異なる例、片側のレコード欠落、逆鎖、重複座標で、代表として残る PET・strand・座標・件数まで照合。大きな入力では処理時間、最大 RSS、一時ディスク量を旧版と比較。 |
| 3. Stage 4・6 | Stage 4 の MACS2・BEDTools 呼び出しと、独立した Stage 6 のアーカイブ処理を Python に移す。 | ピーク検出・既存ピークの両経路でピーク区間が一致。圧縮前後の内容、空ファイル、再実行、アーカイブ後に必要な中間ファイルを復元した段階再開を確認。 |
| 4. Stage 5 | R 実装と並走して、距離閾値、ビン、2回のモデル当てはめ、二項上側確率、補正の順に置き換える。 | モデル中間表、P・Q、有意な対の集合を照合。PET数と座標は完全一致、P・Q は事前に定めた数値許容差で比較する。極小確率は対数でも確認し、`Q == FDR` と `PETs == minPETS` の採否をテストする。 |

Stage 5 では R の `smooth.spline(spar=.75)` と、`--MHT all` が補正の検定数に全組合せ数を使う点が結果に直結する。数値実装は保存したモデル中間表と有意な対を使って評価する。[モデルの当てはめ](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L873-L953)・[上側確率](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/R/calcP.R)・[補正と最終フィルタ](https://github.com/nakatolab/mango_multithreads_wang/blob/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2/mango_SRA.R#L1006-L1065)
