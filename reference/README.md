# 旧版 Mango の参照環境

対象は `nakatolab/mango_multithreads_wang` のコミット `f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2`、Linux x86_64。Dockerfile は Ubuntu 24.04 のベースイメージを digest で指定し、Ubuntu パッケージを 2026-11-25 のスナップショットから取得する。R 4.6.2 の deb は SHA-256、R パッケージはソースのコミット、Python 3.9.7・BEDTools 2.30.0 とその依存は conda 配布物の URL と SHA-256 で固定している。MACS2 2.2.6 は NumPy 1.26.4 とビルド用 Cython 0.29.37 を使い、旧版 Mango は G++ 9.5／C++17 でコンパイルする。

## 検証方法

[参照環境の CI](../.github/workflows/reference.yml) が使い捨ての Linux ランナーでビルドし、生成したイメージ ID をログに記録する。共用サーバーの Docker ストレージを使わず、テスト用コンテナとイメージはジョブ終了時に削除する。ベースイメージとビルドキャッシュもランナーの破棄時に消える。

既に旧版と同じ依存をインストールしてある環境では、リポジトリのルートで次のコマンドを実行できる。R には対象コミットの `mango` パッケージを読み込めるライブラリパスを、PATH には Bowtie 1.3.1、BEDTools 2.30.0、MACS2 2.2.6 を指定する。

```sh
python3 reference/verify.py /path/to/mango_SRA.R
```

## 比較するデータ

[6組の入力と期待出力](../tests/fixtures/tiny/)は合成データ。期待出力は固定コミットの旧版で観測したものを保存した。検証は作業用の一時ディレクトリで実行し、正常終了時とエラー時に削除する。

- 乱数シード 17 の 20 kb の参照配列を生成し、参照 FASTA と入力 FASTQ の SHA-256 を確認する。
- 入力を gzip 圧縮し、Bowtie インデックスを作って `--stages 1:3 --threads 2` を実行する。4本の FASTQ と重複除去前後の BEDPE をバイト単位で、PET 集計を項目ごとに照合する。ログの日時は比較から除く。
- 2組目の R2 の read ID を変え、Stage 1 が終了コード 1 で失敗し、SAM の生成前に止まることを確認する。
- 別の合成 BED で `macs2 callpeak` を実行し、密集させた座標を覆うピークを検出する。Mango の統計モデルまで含む Stage 4〜5 の通し検証は別のデータで行う。

## 2026-12-03 の検証記録

Linux amd64 上で作業専用の rootless BuildKit 0.26.3 を起動し、空のキャッシュからこの Dockerfile をビルドした。生成した OCI イメージを下記の manifest digest で読み込み、`--network=none` で [verify.py](verify.py) を実行した。合成入力と検証コードは読み取り専用でマウントした。GitHub Actions での実行は未確認。

```text
OCI manifest  sha256:152f27899ed3ba020ce2e59189ffde9e2c93c25d882107e7dcb1a8915f2cbc89
Image ID      sha256:abbaaaaadcd258b758011a1e000c8e134376ddc842ef9d3e960cf48ee78a6fb8
Mango Stage 1–3 outputs, invalid read ID and MACS2 peak verified.
```

| 検証 | 実測結果 |
|---|---|
| 合成6ペアの Stage 1〜3 | 長さフィルタ前の分類は same 4、chim 1、ambi 1。4本の FASTQ と重複除去前後の BEDPE が保存済みの出力とバイト単位で一致。重複除去前は3行、除去後は2行。 |
| 2ペア目の read ID 不一致 | Stage 1 が終了コード 1 で停止し、Stage 2 の SAM は生成されなかった。 |
| MACS2 2.2.6 単体 | 合成 BED から `chr1:5100` を含むピークを検出した。 |
