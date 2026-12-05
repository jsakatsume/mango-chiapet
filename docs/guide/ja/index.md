# 解析の流れ

はじめに [インストール](install.md) を済ませてください。公開データで解析を一通り試すなら [K562 で試す](inputs.md)、手元のペア FASTQ を解析するなら [自分のデータで解析する](own-data.md) に進みます。どちらも下表の Stage 1〜5 を順に実行します。各コマンドの実行例・必要なファイル・引数の既定値は、表のコマンド名から確認できます。

| コマンド | 目的 | 主な入力 | 主な出力 |
|---|---|---|---|
| [stage1](stage1.md) | リンカー分類とトリミング | ペア FASTQ | 同じリンカーの R1・R2（`sample_{1,2}.same.fastq`） |
| [stage2](stage2.md) | Bowtie 1 でマッピング | `same` の FASTQ、参照インデックス | R1・R2 の SAM（`sample_{1,2}.same.sam`） |
| [stage3](stage3.md) | 両端の照合と PCR 重複除去 | R1・R2 の SAM | 重複除去後の PET（`sample.rmdup.bedpe`） |
| [stage4](stage4.md) | ピークの検出と統合 | 重複除去後の BEDPE、染色体長 | `sample.tagAlign`、検出ピーク、統合ピーク（`sample_peaks.slopPeak`） |
| [stage5](stage5.md) | ピーク対の検定 | 重複除去後の BEDPE、tagAlign、統合ピーク、染色体長 | 有意なピーク対（`sample.interactions.fdr.mango`） |
| [stage6](stage6.md)（任意） | 中間ファイルの圧縮 | 中間 FASTQ・SAM・BEDPE・tagAlign | 各ファイルの `.gz` |

表は既定の解析手順で `--prefix sample` を指定した例です。**個々の PET を調べるには Stage 3 の BEDPE、有意な相互作用を調べるには Stage 5 のピーク対表**を開きます。[BEDPE の列](stage3.md#bedpe) · [ピーク対の表の列](stage5.md#pairs)

Stage 5 の途中結果を調べる場合は、候補対を保存する [stage5-preprocess](stage5.md#stage5-preprocess) と、背景モデルの予測値も保存する [stage5-model](stage5.md#stage5-model) を使えます。手元のピークを使う場合は [Stage 4 の手順](stage4.md#custom-peaks)、有意判定を変える場合は [Stage 5 の引数](stage5.md#fdr) を参照してください。

どのコマンドも `-h` または `--help` で引数の一覧を表示します（例 `mango-chiapet stage4 --help`）。ガイドをローカルで読むには、リポジトリのルートで `uvx --python 3.12 --from zensical==0.1.5 zensical serve -f zensical.ja.toml` を実行してください。英語版は `-f zensical.ja.toml` を省きます。`serve` を `build` に変えると、`site/ja/`（英語版は `site/en/`）に HTML を生成します。

<a id="resume"></a>

## 途中から再開する

条件を変えた Stage から後続を順に実行します。同じ `--outdir`・`--prefix` と同じ参照を指定してください。各 Stage は次のファイルを読みます。Stage 6 で圧縮したファイルは先に展開します。[Stage 6 の圧縮対象](stage6.md)

| 再開する Stage | 必要なファイル |
|---|---|
| [Stage 2](stage2.md) | `sample_{1,2}.same.fastq`、Bowtie 1 インデックス |
| [Stage 3](stage3.md) | `sample_{1,2}.same.sam` |
| [Stage 4](stage4.md) | `sample.rmdup.bedpe`、染色体長。既存ピークを使う場合はピークファイルと染色体長。 |
| [Stage 5](stage5.md) | `sample.rmdup.bedpe`、`sample.tagAlign`、`sample_peaks.slopPeak`、染色体長 |
