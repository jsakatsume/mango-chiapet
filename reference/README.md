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
- 入力を gzip 圧縮し、Bowtie インデックスを作って `--stages 1:3 --threads 2` を実行する。4本の FASTQ、2本の SAM、重複除去前後の BEDPE をバイト単位で、PET 集計を項目ごとに照合する。ログの日時は比較から除く。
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

## ENCSR404FPI 反復1の Stage 1 比較基準

R1 `ENCFF423AMD` と R2 `ENCFF586HSW` の先頭10,000組を元の順序で抜粋した。全20,000リードは151 bpで、全ペアの ID と mate 番号を確認した。入力2本、出力4本、集計、実行ログは Git 管理外の `data/local/ENCSR404FPI/rep1-stage1-10000/` に保存し、照合用の [SHA-256 一覧](encode-rep1-stage1.sha256) をリポジトリに置いた。

ブリッジリンカーの順配列を A、逆相補配列を B として、両方を完全一致で検索した。各端に一方の向きだけがあるペアの内訳は A/A が6、B/B が7、A/B が988、B/A が880。旧版では A/B と B/A が `chim` に入るため、この件数はライブラリ中の生物学的なキメラの推定値には使えない。長さフィルタは下限を旧版既定の15 bp、上限を実測リード長の151 bpにした。

| 旧版の分類 | 長さフィルタ前（ペア） | 出力 FASTQ（ペア） |
|---|---:|---:|
| same | 13 | 13 |
| chim | 1,868 | 1,444 |
| ambi | 8,119 | 0（旧版の仕様で集計のみ） |

固定コミットのローカルインストールで合成テストを再確認し、実データの Stage 1 を別々の出力先で2回実行した。分類件数と4本の FASTQ は両回で一致し、入力から独立に照合したヘッダー、順序、切り出した配列と品質値も全出力レコードで一致した。

### 再生成と照合

上記の旧版と依存ツールが使える環境で、`MANGO_DRIVER` に固定版の `mango_SRA.R`、`PROJECT` にこのプロジェクトのルートを絶対パスで指定する。以下を空の作業ディレクトリで実行する。入力のチェックサムは展開後の FASTQ に対する値。

```sh
mkdir -p inputs outputs
python3 - "$PROJECT/data/local/ENCSR404FPI/fastq" <<'PY'
import gzip
from itertools import islice
from pathlib import Path
import sys

for accession in ("ENCFF423AMD", "ENCFF586HSW"):
    with gzip.open(Path(sys.argv[1]) / f"{accession}.fastq.gz", "rb") as source:
        lines = list(islice(source, 40_000))
    if len(lines) != 40_000:
        raise ValueError(f"Incomplete extract: {accession}")
    (Path("inputs") / f"{accession}.fastq").write_bytes(b"".join(lines))
PY
LC_ALL=C TZ=UTC Rscript --vanilla "$MANGO_DRIVER" --stages 1 --threads 1 \
  --prefix rep1 --outdir outputs --fastq1 inputs/ENCFF423AMD.fastq --fastq2 inputs/ENCFF586HSW.fastq \
  --linkerA CGCGATATCTTATCTGACT --linkerB AGTCAGATAAGATATCGCG \
  --singlelinker FALSE --keepempty FALSE --minlength 15 --maxlength 151
sed '1,/^Results:$/d' outputs/rep1.stats.txt > outputs/counts.txt
sha256sum -c "$PROJECT/reference/encode-rep1-stage1.sha256"
```
