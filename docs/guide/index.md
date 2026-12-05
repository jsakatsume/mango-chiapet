# 解析の流れ

K562 RAD21 での初回実行は README の Quick start に沿って Stage 1〜5 を順に実行してください。自分の試料に置き換えるときは、下表のコマンド名から、実行例・必要なファイル・各引数の既定値を確認できます。[インストールと Quick start](https://github.com/jsakatsume/mango-chiapet#quick-start) · [FASTQ と参照の準備](inputs.md)

| コマンド | 目的 | 主な入力 | 主な出力 |
|---|---|---|---|
| [stage1](stage1.md) | リンカー分類とトリミング | ペア FASTQ | 同じリンカーの R1・R2（`sample_{1,2}.same.fastq`） |
| [stage2](stage2.md) | Bowtie 1 でマッピング | `same` の FASTQ、参照インデックス | R1・R2 の SAM（`sample_{1,2}.same.sam`） |
| [stage3](stage3.md) | 両端の照合と PCR 重複除去 | R1・R2 の SAM | 重複除去後の PET（`sample.rmdup.bedpe`） |
| [stage4](stage4.md) | ピークの検出と統合 | 重複除去後の BEDPE、染色体長 | `sample.tagAlign`、検出ピーク、統合ピーク（`sample_peaks.slopPeak`） |
| [stage5](stage5.md) | ピーク対の検定 | 重複除去後の BEDPE、tagAlign、統合ピーク、染色体長 | 有意なピーク対（`sample.interactions.fdr.mango`） |
| [stage6](stage6.md)（任意） | 中間ファイルの圧縮 | 中間 FASTQ・SAM・BEDPE・tagAlign | 各ファイルの `.gz` |

表は既定の解析手順で `--prefix sample` を指定した例です。**個々の PET を調べるには Stage 3 の BEDPE、有意な相互作用を調べるには Stage 5 のピーク対表**を開きます。[出力の読み方と再開手順](results.md)

Stage 5 の途中結果を調べる場合は、候補対を保存する [stage5-preprocess](stage5.md#stage5-preprocess) と、背景モデルの予測値も保存する [stage5-model](stage5.md#stage5-model) を使えます。手元のピークを使う場合や有意判定を変える場合は、[目的別の設定例](settings.md) から始められます。

どのコマンドも `-h` または `--help` で引数の一覧を表示します（例 `mango-chiapet stage4 --help`）。ガイドをローカルで読むには、リポジトリのルートで `uvx --python 3.12 --from zensical==0.1.5 zensical serve` を実行してください。`serve` を `build` に変えると `site/` に HTML を生成できます。
