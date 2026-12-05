# 旧版 Mango との比較

**一致した結果。** K562 RAD21 反復1の全量を hg19 で解析し、Stage 5 で chrM・chrY を除外しました。全25,486候補対の座標・順序・支持 PET 数、有意な1,554対が一致し、P 値・Q 値も許容差内でした。

**意図した変更。** 移植版は各 Stage を個別に実行します。現在の Stage 2 は Phred+33 が既定で、従来の品質形式の自動判定は `--quality-encoding legacy` で選べます。

**旧版で見つかった不具合。** Stage 3 は600コンティグ、同時に開けるファイル数256の条件で正常終了しても、重複除去後の1,200 PET のうち502しか出力しませんでした。移植版は1,200 PET を保持します。旧版の Stage 5 は初回の背景モデルで除外対象が0対のとき、空の表への代入で `replacement has 1 row, data has 0` と表示して停止しました。移植版はそのまま2回目の推定と採点を完了します。

## 処理速度

![GM12878 RAD21、非圧縮の先頭2,000万ペア。旧版の経過時間を移植版で割った速度比は Stage 1 から順に2.96、0.89、2.78、1.03、1.20倍、全体で1.44倍。](assets/speed.png)

GM12878 RAD21（SRR1514668）の同じ入力を各3回処理しました（Xeon Gold 6134 × 2、ローカル XFS、入力はページキャッシュ上）。破線の1倍が同速です。Stage 1 と 3 は約3倍速く、Stage 2（8スレッド）は旧版が速い結果でした。全体は各回で Stage 1〜5 の時間を合計して旧版÷移植版を求めた中央値です。

## 検証を再現する

旧版は `f6be5b9`、移植版は計測時点の `897ff58` を使います。入力と参照はリポジトリのルートに用意します。以下では `fastq-dump` の出力を使い、両版に同じ非圧縮 FASTQ を渡します。[K562 と hg19 の準備](inputs.md) · [旧版のソース](https://github.com/nakatolab/mango_multithreads_wang/tree/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2) · [移植版のソース](https://github.com/jsakatsume/mango-chiapet/tree/897ff585fc57a4cf64c5f40e5f4ecf2061953524)

```bash
# 比較に使った hg19 インデックス6本の照合
sed 's|  UCSC-hg19|  refs/hg19|' reference/ucsc-hg19-bowtie1.sha256 | sha256sum -c -

# 結果を照合する場合（K562）
for mate in 1 2; do
  gzip -dc "inputs/k562/SRR1514665_${mate}.fastq.gz" \
           "inputs/k562/SRR1514666_${mate}.fastq.gz" > "inputs/rep1_${mate}.fastq"
done
awk '$2 ~ /^inputs\//' reference/k562-rad21-rep1-full.sha256 | sha256sum -c -

# 速度を計測する場合（GM12878）
mkdir -p inputs/gm
prefetch --max-size u SRR1514668
fastq-dump --split-files -X 20000000 --outdir inputs/gm SRR1514668
```

Docker（Buildx）と uv を用意し、次のコマンドで両版を実行できるシェルを開きます。不具合の再現には同梱の合成入力を使うので、ここから始められます。[環境を作るスクリプト](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/reference-shell.sh)

```bash
bash docs/guide/scripts/reference-shell.sh
```

シェル内で目的に合うコマンドを実行します。検証ごとに新しい出力ディレクトリ名を指定してください。旧版の R パッケージと移植版の CLI を導入済みの環境では、`MANGO_DRIVER` に旧版の `mango_SRA.R` の絶対パスを指定して実行できます。

```bash
scripts=docs/guide/scripts
bash "$scripts/run-comparison.sh" k562 inputs/rep1_{1,2}.fastq refs/hg19 refs/hg19.sizes k562-check
bash "$scripts/reproduce-errors.sh" error-check
bash "$scripts/run-comparison.sh" benchmark inputs/gm/SRR1514668_{1,2}.fastq refs/hg19 refs/hg19.sizes gm-bench
python "$scripts/speed.py" gm-bench/speed.png --times gm-bench/times.tsv
```

- **K562 の照合**はピーク対の座標と PET 数を完全一致、P・Q を相対誤差 `1e-8` 以下（旧版の値が正で `1e-12` 未満なら常用対数の差が `1e-8` 以下）で判定します。両版の全候補から `Q < 0.05` かつ `PETs >= 2` を再抽出し、有意対表とも照合します。[実行スクリプト](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/run-comparison.sh) · [照合スクリプト](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/compare-k562.py)
- **不具合の再現**は小さな合成入力で実行できます。Stage 3 は両版の終了状態と保持した PET 数、Stage 5 は旧版のエラーと移植版の全47対の出力を検査します。[再現スクリプト](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/reproduce-errors.sh)
- **速度計測**は旧→新、新→旧、旧→新の順に直列で実行し、各回・各 Stage の経過秒数を `times.tsv` に保存します。作図時に `--times` を指定すると再計測値から、省略すると掲載図に用いた記録済みの中央値から描画します。[作図スクリプト](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/speed.py)
