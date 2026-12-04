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
- 別の合成 BED で `macs2 callpeak` を実行し、密集させた座標を覆うピークを検出する。
- Stage 5 は[専用の合成入力](../tests/fixtures/stage5/inputs/)から単独で実行し、自己ライゲーションの距離閾値、ピーク深度、2回のモデル当てはめ、全候補対と有意な対を照合する。
- 合成 FASTQ 446ペアから Stage 1〜5 を実行し、MACS2 が新規検出したピークと各ピーク対の有意判定を照合する。

## Stage 5 の比較基準

合成染色体 `chr1`（100,000 bp）に幅500 bpのピークを12個置いた。入力は重複除去済みの122 PET、両端の鎖を反転した244行の tagAlign、統合済みピーク、染色体長の4ファイル。1対のピークに26 PETを集中させ、背景の各対には1〜3 PETを割り当てた。ピーク外に置いた同鎖・異鎖各1 PET（距離1,500 bp）も自己ライゲーション閾値の推定に使われる。[入力の SHA-256](../tests/fixtures/stage5/inputs.sha256)

固定版の `mango_SRA.R` を1スレッド、8ビンで実行した。多重検定は既定の `--MHT all --corrMethod BH`、有意判定は `Q < 0.05` かつ `PETs >= 2`。同じ入力から独立に2回実行し、下記の12表がバイト単位で一致した。通常の8列出力も別に実行し、全47行・有意1行のそれぞれが詳細出力の対応列と一致することを確認した。[旧版の期待出力](../tests/fixtures/stage5/expected/)

| 照合項目 | 旧版で得た値 |
|---|---|
| 自己ライゲーションの距離閾値 | 1,456.3 bp。距離1,190 bpのピーク対は除外される。 |
| ピーク対の数 | 距離条件を満たす全組合せは65対。このうち PET を観測した47対を採点し、BH 補正の検定数は65。 |
| モデルに使う PET 数 | 初回118、2回目92。初回で強い1対の26 PETをモデルから除き、2回目の採点ではその対も含めて47対すべてを評価する。 |
| 有意な相互作用 | `chr1:6948–7448` と `chr1:22968–23468`（BED 座標）。26 PET、P = `5.78588511824932e-26`、Q = `3.76082532686206e-24`。 |

期待出力はピーク深度表、自己ライゲーションの距離分布表、モデル表8本（距離・深度 × 観測 PET・全組合せ × 2回）、詳細形式の全対・有意対の2表。詳細形式では4つのモデル予測値、二項確率、P・Qまで各対ごとに比較できる。全組合せのモデル表では、旧版が出力する空の列名も保存した。

移植版ではピーク座標・順序・PET 数・ビン内の件数・有意な対の集合を完全一致とする。P・Q を含む浮動小数点列は相対許容差 `1e-8`、絶対許容差 `0` とする。参照値が正で `1e-12` 未満の場合は、両値が正かつ常用対数の差が `1e-8` 以下であることを判定条件とする。これにより、今回の有意な対で P または Q をゼロに丸める実装は検出できる。ゼロ・欠損・無限大の位置も照合する。

### Stage 5 の再生成

参照環境で `PROJECT` にこのリポジトリ、`MANGO_DRIVER` に固定版の `mango_SRA.R` の絶対パスを指定する。次のコマンドは新しい作業ディレクトリ内に旧版の出力を残す。自動照合と一時ファイルの削除は冒頭の `reference/verify.py` で行える。

```sh
(cd "$PROJECT/tests/fixtures/stage5" && sha256sum -c inputs.sha256)
stage5_work=$(mktemp -d)
cp "$PROJECT"/tests/fixtures/stage5/inputs/* "$stage5_work/"
cd "$stage5_work"
LC_ALL=C TZ=UTC Rscript --vanilla "$MANGO_DRIVER" --stages 5 --threads 1 \
  --outdir . --prefix model --bedtoolsgenome genome.tsv --numofbins 8 \
  --reportallpairs TRUE --verboseoutput TRUE
```

## 合成 FASTQ から有意な相互作用までの通し検証

乱数シード17で100 kbの合成染色体を生成する。既存の Stage 5 テストの122 PETから座標と鎖を取り、12か所に合計324組の近距離 PET を加える。それぞれの座標から20 bpを読み出し、逆鎖のリードを逆相補配列にしてから各末端にリンカー A を付けたペア FASTQ が解析入力となる。旧版・移植版ともに Bowtie のインデックスを同じ FASTA から作り、Stage 4 は MACS2 でピークを直接検出する。小規模入力なので、断片長は100 bp、Stage 5 は8ビンに固定した。[入力生成スクリプト](../tests/fixtures/end_to_end/generate.py)

固定コミットの旧版を別々の空の出力先で2回実行した。両回で中間ファイル、モデル表8本、全候補と有意な対の詳細表がバイト単位で一致した。移植版はインストール済み wheel の CLI で Stage 1〜5 を順に実行した。

| 照合箇所 | 旧版と移植版の結果 |
|---|---|
| Stage 1〜3 | 446 PET が両端とも一意にマップし、PCR 重複は0件。出力 FASTQ 4本、SAM 2本、BEDPE 2本の SHA-256 が一致した。 |
| Stage 4 | tagAlign 892行、narrowPeak 12件、拡張・統合後の slopPeak 12件がバイト単位で一致した。 |
| Stage 5 | 距離閾値は1,456.3 bp。距離条件を満たす65対のうち、観測された47対すべてで座標・PET 数・行順が一致した。モデル表8本は移植版の `stage5-model` でもバイト単位で一致した。 |
| 有意な相互作用 | `chr1:6575–7721` と `chr1:22599–23778`（BED 座標）の1対。26 PET、旧版の P は `3.45217696856902e-25`、BH 補正後の Q は `2.24391502956986e-23`。全47対の P・Q の最大相対誤差は、uv.lock の依存環境で `2.05e-11` 以下だった。 |

旧版は冒頭の `reference/verify.py` で、移植版は wheel を入れた CPython 3.12 環境で次のコマンドを実行すると再生成・照合できる。どちらも一時ディレクトリで FASTA、FASTQ、インデックスを作成し、終了時に削除する。[チェックサムと旧版の期待出力](../tests/fixtures/end_to_end/)

```sh
python -I -m unittest discover -v -s tests -p test_end_to_end.py
```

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

## ENCSR404FPI 反復1の Stage 2 比較基準

上記の `same` 13ペアを、固定した旧版と移植版（`dd5bd6d`、CPython 3.12.3 用 wheel）に入力した。公開データのアセンブリ GRCh38 に合わせ、互換性比較用に共用サーバーの `/work/Database/bowtie-indexes/UCSC-hg38` を選んだ。`bowtie-inspect -n` で確認した参照配列は chr1〜22、chrX、chrY、chrM の25本。両実装とも Bowtie 1.3.1、1スレッド、`--shortreads TRUE`（完全一致、`-v 0 -m 1`）で各端を独立にマッピングし、Phred+33 を検出した。SAM のソートには GNU sort 9.4 と `LC_ALL=C` を使用した。[インデックス6ファイルの SHA-256](ucsc-hg38-bowtie1.sha256)

| 端 | 入力リード | 一意にマップ | 未マップ | 複数箇所にマップ | SAM 行数 |
|---|---:|---:|---:|---:|---:|
| R1 | 13 | 6 | 3 | 4 | 9 |
| R2 | 13 | 6 | 6 | 1 | 12 |

SAM は未マップの行（FLAG 4）を含み、複数箇所にマップしたリードは `-m 1` で省かれる。両端とも一意にマップされたのは4ペア。旧版と移植版で Bowtie の件数がすべて一致し、ソート済み SAM 2本もそれぞれバイト単位で一致した。共用サーバーには照合済みの SAM を `data/local/ENCSR404FPI/rep1-stage2-10000/outputs/` に、両実装の実行ログをその親ディレクトリに保存した。[SAM の SHA-256](encode-rep1-stage2.sha256)

### Stage 2 の再生成と照合

固定版の依存ツールと wheel の `mango-chiapet` が使える環境で、上と同じ `PROJECT`・`MANGO_DRIVER` を設定し、空の作業ディレクトリから Bash で実行する。

```bash
set -e
export LC_ALL=C TZ=UTC
stage1="$PROJECT/data/local/ENCSR404FPI/rep1-stage1-10000"
index_dir=/work/Database/bowtie-indexes
ref="$index_dir/UCSC-hg38"
(cd "$stage1" && sha256sum -c "$PROJECT/reference/encode-rep1-stage1.sha256")
(cd "$index_dir" && sha256sum -c "$PROJECT/reference/ucsc-hg38-bowtie1.sha256")
mkdir legacy port
for out in legacy port; do
  cp "$stage1"/outputs/rep1_{1,2}.same.fastq "$out/"
done
Rscript --vanilla "$MANGO_DRIVER" --stages 2 --prefix rep1 --outdir legacy \
  --bowtieref "$ref" --shortreads TRUE --threads 1 > legacy.log 2>&1
mango-chiapet stage2 --prefix rep1 --outdir port \
  --bowtieref "$ref" --shortreads TRUE --threads 1 > port.log 2>&1
for out in legacy port; do
  (cd "$out" && sha256sum -c "$PROJECT/reference/encode-rep1-stage2.sha256")
  grep -E '^# reads|^Reported ' "$out.log" > "$out/counts.txt"
done
diff -u legacy/counts.txt port/counts.txt
for mate in 1 2; do
  cmp "legacy/rep1_${mate}.same.sam" "port/rep1_${mate}.same.sam"
done
```

## ENCSR404FPI 反復1の Stage 3 比較基準

上記で照合した SAM（R1 は9行、R2 は12行）を固定した旧版と移植版（`dd5bd6d`、CPython 3.12.3 用 wheel）でそれぞれ処理した。重複除去前の `rep1.bedpe` と除去後の `rep1.rmdup.bedpe` は各6行で、旧版と移植版で座標・鎖・リード名・行順を含めバイト単位で一致した。当時の移植版（`dd5bd6d`）は距離分布 PDF を出力していなかった。現在の移植版での作図と照合結果は[移植計画の項目18](../docs/porting-plan.md#直近の作業と完了条件)に記録した。

| Stage 3 の集計項目 | 旧版・移植版の PET 数 |
|---|---:|
| aligned PETs | 6 |
| duplicate PETs | 0 |
| interchromosomal PETs | 3 |
| intrachromosomal PETs | 3 |
| nonduplicate PETs | 6 |

Stage 2 に入った13ペアのうち、両方の SAM に行があるのは8ペア。両端未マップの2ペアを除き、両端が一意にマップした4ペア（同一染色体3、異なる染色体1）と、片端だけマップした2ペアが BEDPE に残った。旧版は両端の染色体名が異なる行を `interchromosomal PETs` に数えるため、この3件には未マップ端の染色体名が `*` の2件が含まれる。

照合済みの BEDPE 2本と集計5行（`counts.txt`）は `data/local/ENCSR404FPI/rep1-stage3-10000/outputs/` に、旧版と移植版の実行ログはその親ディレクトリに保存した。[BEDPE と集計の SHA-256](encode-rep1-stage3.sha256)

### Stage 3 の再生成と照合

Stage 2 と同じ環境で、空の作業ディレクトリから Bash で実行する。`counts.txt` には各実装の `Results:` に続く行を取り出す。

```bash
set -e
export LC_ALL=C TZ=UTC
stage2="$PROJECT/data/local/ENCSR404FPI/rep1-stage2-10000/outputs"
(cd "$stage2" && sha256sum -c "$PROJECT/reference/encode-rep1-stage2.sha256")
mkdir legacy port
for out in legacy port; do
  cp "$stage2"/rep1_{1,2}.same.sam "$out/"
done
Rscript --vanilla "$MANGO_DRIVER" --stages 3 --outdir legacy --prefix rep1 --threads 1 > legacy.log 2>&1
mango-chiapet stage3 --outdir port --prefix rep1 > port.log 2>&1
for out in legacy port; do
  awk 'found {print} /^Results:$/ {found=1}' "$out/rep1.stats.txt" > "$out/counts.txt"
  (cd "$out" && sha256sum -c "$PROJECT/reference/encode-rep1-stage3.sha256")
done
for file in rep1.bedpe rep1.rmdup.bedpe counts.txt; do
  cmp "legacy/$file" "port/$file"
done
```

## ENCSR404FPI 反復1の Stage 4 比較基準

Stage 3 の6ペアから生成した tagAlign は旧版・移植版ともに10行で、座標・反転後の鎖・リード名・行順まで一致した。両端マップの4ペアから8行、片端マップの2ペアから2行を出力した。

入力を広げた比較でも、同じ反復の先頭から元の順に FASTQ を抜き出し、Stage 1 のリンカーと長さ条件、Stage 2 の hg38 インデックスと完全一致条件を維持した。Stage 4 は MACS2 2.2.6、BEDTools 2.30.0、`--gsize hs --MACS_qvalue 0.05 --peakslop 500`、blacklist なし。断片長は MACS2 の既定の自動推定と、検証用に `--MACS_shiftsize 147` を明示した条件で比較した。

| 入力ペア数 | 長さ条件を通った same ペア | 重複除去後の PET | tagAlign 行数 | 自動推定に使えるピーク対 | 147 bp 固定で検出したピーク |
|---:|---:|---:|---:|---:|---:|
| 10,000 | 13 | 6 | 10 | 0 | 0 |
| 1,000,000 | 846 | 418 | 696 | 0 | 0 |
| 10,000,000 | 8,486 | 3,839 | 6,407 | 0 | 0 |
| 50,000,000 | 42,874 | 16,377 | 27,244 | 0 | 0 |

両実装で同じ tagAlign を確認した。自動推定では MACS2 がモデル作成中に終了コード1を返した。147 bp固定では MACS2 は完走し、narrowPeak は0件だった。どちらの条件でも Stage 4 の終了コードは両版とも1。固定長で旧版は空のピークファイルを残し、移植版は失敗時のファイルを公開しない。tagAlign の照合には旧版 CLI が残したファイルと、インストール済み wheel の `build_tagalign` が同じ BEDPE から生成したファイルを使った。入力を広げた3条件では Stage 1 の FASTQ 4本、Stage 2 の SAM 2本、Stage 3 の BEDPE 2本もそれぞれバイト単位で、Stage 1・3 の PET 集計9項目は数値で照合した。

既存ピークを入力する経路も、反復1の公開 broadPeak `ENCFF898PDK` を使って別途照合した。47,567区間を両側500 bpずつ拡張して統合すると32,157区間になり、全行の座標・名前・順序と集計2項目が一致した。展開後の入力 BED の SHA-256 は `973967f423c2c79d5aff6c2da230267168d6a90c0a429eef420f57f77c54c9e1`。

### 保存済み BEDPE からの再生成と照合

比較に使った染色体長、各サブセットの tagAlign、拡大した3条件の BEDPE・集計、公開ピークの統合結果と実行ログは共用サーバーの `data/local/ENCSR404FPI/rep1-stage4/` に保存した。以下は5,000万ペアの検出結果と、公開ピークの統合結果を再生成する例。Stage 2 と同じ環境を使い、wheel をインストールした仮想環境を有効にして空の作業ディレクトリから実行する。[比較ファイルの SHA-256](encode-rep1-stage4.sha256)

```bash
set -euo pipefail
export LC_ALL=C TZ=UTC
data="$PROJECT/data/local/ENCSR404FPI"
saved="$data/rep1-stage4"
(cd "$saved" && sha256sum -c "$PROJECT/reference/encode-rep1-stage4.sha256")
bowtie-inspect -s /work/Database/bowtie-indexes/UCSC-hg38 | awk -F '\t' '/^Sequence-/ {print $2 "\t" $3}' > genome.tsv
cmp genome.tsv "$saved/genome.tsv"
common=(--prefix rep1 --bedtoolsgenome "$PWD/genome.tsv")
mkdir legacy port
for out in legacy port; do cp "$saved/50000000/rep1.rmdup.bedpe" "$out/"; done
old4() { Rscript --vanilla "$MANGO_DRIVER" --stages 4 --outdir legacy "${common[@]}" "$@"; }
new4() { mango-chiapet stage4 --outdir port "${common[@]}" "$@"; }
for run in old4 new4; do
  rc=0; "$run" > "$run-default.log" 2>&1 || rc=$?
  test "$rc" = 1
  grep -F 'number of paired peaks: 0' "$run-default.log"
  rc=0; "$run" --MACS_shiftsize 147 > "$run-147.log" 2>&1 || rc=$?
  test "$rc" = 1
done
grep -F 'MACS2 produced no peaks' old4-147.log
grep -F 'MACS2 called no peaks' new4-147.log
python -I -c 'from pathlib import Path; from mango_chiapet.stage4 import build_tagalign; build_tagalign(Path("port/rep1.rmdup.bedpe"), Path("port/rep1.tagAlign"))'
cmp legacy/rep1.tagAlign port/rep1.tagAlign
cmp legacy/rep1.tagAlign "$saved/50000000/rep1.tagAlign"
gzip -dc "$data/fastq/../ENCODE_processed/peaks/ENCFF898PDK.bed.gz" > ENCFF898PDK.bed
old4 --peakinput "$PWD/ENCFF898PDK.bed"
new4 --peakinput "$PWD/ENCFF898PDK.bed"
cmp legacy/rep1_peaks.slopPeak port/rep1_peaks.slopPeak
cmp legacy/rep1_peaks.slopPeak "$saved/supplied/rep1_peaks.slopPeak"
```

### 拡大した FASTQ から Stage 3 までを再生成する

Stage 2 と同じ環境で、空の一時作業ディレクトリから実行する。以下は先頭100万ペアの例。`n` に `10000000` または `50000000` を指定すると、同じ手順で大きいサブセットを取り出せる。5,000万ペアの展開済み入力2本だけで約35 GiBを使用する。[展開済み FASTQ の SHA-256](encode-rep1-stage4-inputs.sha256)

```bash
set -euo pipefail
export LC_ALL=C TZ=UTC
n=1000000
ref=/work/Database/bowtie-indexes/UCSC-hg38
mkdir -p "$n"/{inputs,legacy,port}
for acc in ENCFF423AMD ENCFF586HSW; do
  head -n "$((4*n))" < <(gzip -dc "$PROJECT/data/local/ENCSR404FPI/fastq/$acc.fastq.gz") > "$n/inputs/$acc.fastq"
done
awk -v p="$n/inputs/" 'index($2,p)==1' "$PROJECT/reference/encode-rep1-stage4-inputs.sha256" | sha256sum -c -
(cd "$(dirname "$ref")" && sha256sum -c "$PROJECT/reference/ucsc-hg38-bowtie1.sha256")
cd "$n"
s1=(--fastq1 inputs/ENCFF423AMD.fastq --fastq2 inputs/ENCFF586HSW.fastq
    --linkerA CGCGATATCTTATCTGACT --linkerB AGTCAGATAAGATATCGCG
    --singlelinker FALSE --keepempty FALSE --minlength 15 --maxlength 151)
s2=(--bowtieref "$ref" --shortreads TRUE --threads 1)
Rscript --vanilla "$MANGO_DRIVER" --stages 1:3 --outdir legacy --prefix rep1 "${s1[@]}" "${s2[@]}"
mango-chiapet stage1 --outdir port --prefix rep1 "${s1[@]}"
mango-chiapet stage2 --outdir port --prefix rep1 "${s2[@]}"
mango-chiapet stage3 --outdir port --prefix rep1
for f in rep1_{1,2}.{same.fastq,chim.fastq,same.sam} rep1.bedpe rep1.rmdup.bedpe; do
  cmp "legacy/$f" "port/$f"
done
```

## ENCSR404FPI 反復1の Stage 5 前処理

先頭5,000万ペアから得た重複除去済み BEDPE（16,377 PET）、tagAlign（27,244行）、同じ反復の公開ピーク `ENCFF898PDK` を統合した32,157区間、hg38 の染色体長を両版に渡した。BEDTools 2.30.0 でリードを鎖に沿って120 bp延長した。距離閾値の推定範囲は 1,000〜100,000 bp、`--biascut 0.05`、候補対の距離上限は 1,000,000 bp。染色体の追加・除外指定は使っていない。[入力の SHA-256](encode-rep1-stage4.sha256)

| 照合項目 | 旧版・移植版で一致した結果 |
|---|---|
| ピーク深度 | 深度1以上の6,486区間。深度の合計10,965、最大17。 |
| 距離分布と自己ライゲーション閾値 | 50ビンに同鎖1,538 PET、異鎖1,723 PET。閾値は 1,098.5 bp。 |
| 観測された候補対 | 23染色体で550対、計557 PET。1 PET が543対、2 PET が7対。座標、行順、ID、両ピークの深度、PET 数、中心間距離、深度積を含む全12列が一致。 |

深度表・距離分布表・候補対表は3本ともバイト単位で一致した。比較した表を1部と両版の実行ログを `data/local/ENCSR404FPI/rep1-stage5-preprocess/` に保存した。候補550対の中心間距離は548種類、深度積は21種類で、うち深度積0の候補が10対ある。chrY の深度表には2区間あり、その中心間距離は上限の 1 Mb を超える。[出力の SHA-256](encode-rep1-stage5-preprocess.sha256)

### 前処理の再生成

Stage 2 と同じ参照環境とインストール済みの wheel を使う。`PROJECT` と `MANGO_DRIVER` に絶対パスを設定し、空の作業ディレクトリで実行する。旧版に `--numofbins 3` を渡すと、距離分布の50ビンと候補抽出は通常どおりで、背景モデルの当てはめをスキップする。旧版ドライバーを R の `source` で実行し、終了後にメモリ上の候補を対応する列順と連番で書き出した。この条件で旧版が記録する有意件数0は、採点を省略したときの値である。

```bash
set -euo pipefail
export LC_ALL=C TZ=UTC MANGO_DRIVER
saved="$PROJECT/data/local/ENCSR404FPI/rep1-stage4"
(cd "$saved" && sha256sum -c "$PROJECT/reference/encode-rep1-stage4.sha256")
mkdir legacy port
for out in legacy port; do
  cp "$saved"/50000000/rep1.{rmdup.bedpe,tagAlign} "$saved/supplied/rep1_peaks.slopPeak" "$out/"
done
common=(--prefix rep1 --bedtoolsgenome "$saved/genome.tsv")
Rscript --vanilla - --stages 5 --threads 1 --outdir legacy --numofbins 3 "${common[@]}" > legacy.log 2>&1 <<'RSCRIPT'
source(Sys.getenv("MANGO_DRIVER"))
stopifnot(numofbins == 3, nrow(putpairs) > 0)
candidates <- data.frame(putpairs[, 1:6], name=paste0("pair_", seq_len(nrow(putpairs))),
                         putpairs[, 10:12], distance=putpairs$distances,
                         depth_product=putpairs$depths)
names(candidates)[c(1:6, 8:10)] <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2",
                                      "peak1", "peak2", "PETs")
write.table(candidates, paste0(outname, ".candidates.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
RSCRIPT
mango-chiapet stage5-preprocess --outdir port "${common[@]}" > port.log
grep -Fx '[1] "self-ligation cutoff = 1098.5"' legacy.log
grep -Fx 'self-ligation cutoff = 1098.5' port.log
for out in legacy port; do
  (cd "$out" && sha256sum -c "$PROJECT/reference/encode-rep1-stage5-preprocess.sha256")
done
```

## ENCSR404FPI 反復1の Stage 5 背景モデル

前処理と同じ BEDPE・tagAlign・公開ピークを使い、距離の上限 1 Mb、50ビン、BH 補正（`--MHT all`）、`Q < 0.05` かつ `PETs >= 2` で詳細出力を比較した。固定版は R 4.6.2、移植版は wheel 0.1.0、NumPy 1.26.4、SciPy 1.11.4。以下の「旧版」は固定コミットのドライバーを指す。

| 染色体 | 旧版の結果 | 移植版との照合 |
|---|---|---|
| 既定の全染色体 | chrY で背景ピーク対を列挙するときに終了コード1。深度のある2ピークの中心間は 5,348,609.5 bp で、距離条件を満たす対は0組。旧版の `makecombos("chrY", ...)` 単独でも同じ行数エラーが出た。 | 移植版も chrY を示して終了コード1。両版とも相互作用表は生成しなかった。 |
| chrY を除く24染色体 | 550候補・背景23,132対。初回に `P < 1/23132` の候補が0件で、0行への代入が `replacement has 1 row, data has 0` となり終了コード1。 | 初回のモデル表4本はバイト単位で一致。移植版は2回とも557 PETで完走し、550対中528対は Q = 1、22対は P・Q ともに `NA`、有意判定は0対。深度積0の10対にはすべて有限の P・Q が付いた。 |
| chr13 のみ | 候補8対に合わせて8ビンを使用。背景247対、初回9 PET、強い1対の2 PETを除いた2回目は7 PET。全8対と有意1対を書いた後、診断図で `vector size cannot be NA` となり終了コード1。 | モデル表8本はバイト単位で一致。座標・順序・PET 数、有意対、P・Q が欠損の3対も一致。有限かつ非ゼロの P・Q の最大相対誤差はそれぞれ `2.52e-12`、`1.94e-12` 以下。移植版は終了コード0。 |

chr13 は2回目のモデルから強い対を除く処理を確認するために選んだ。移植版で染色体をゲノム表の順に調べ、この処理を最初に通った染色体を旧版でも実行した。該当する `pair_7` は `chr13:51123370–51127869` と `chr13:51284719–51288812`（BED 座標）を結ぶ2 PET。両版とも2回目の観測 PET の深度モデル予測が0となり、二項確率・P・Q はいずれも0だった。この有意判定は chr13 限定の比較条件で得たもの。

**診断用 R コピーによる550対の照合。** 固定版が停止した空集合への代入を1行の条件で回避し、chrY を除く同じ入力を再実行した。2回のモデル表8本が移植版とバイト単位で一致した。全550行の座標・件数・順序、4つの予測、二項確率、P・Q を照合し、有限かつ非ゼロの P の最大相対誤差は `1.22e-12` 以下。Q と欠損位置も一致した。二項確率が未定義の20対と無限大の2対で P・Q が欠損した。診断用 R は相互作用表を出力した後、chr13 と同じ作図エラーで停止した。

### モデルと採点の再生成

上の前処理と同じ環境で、空の作業ディレクトリから実行する。`PROJECT` と `MANGO_DRIVER` は絶対パスで指定する。検証で得た表・ログ・終了コードは `data/local/ENCSR404FPI/rep1-stage5-model/` に保存した。`legacy/` は固定版、`diagnostic/` は条件を1行加えた R コピー、`port/` は移植版の結果。ハッシュは R 側の表に付け、移植版の詳細出力は上記の数値許容差で照合する。[比較基準の SHA-256](encode-rep1-stage5-model.sha256)

```bash
set -euo pipefail
export LC_ALL=C TZ=UTC
saved="$PROJECT/data/local/ENCSR404FPI/rep1-stage4"
(cd "$saved" && sha256sum -c "$PROJECT/reference/encode-rep1-stage4.sha256")
common=(--outdir . --prefix rep1 --bedtoolsgenome "$saved/genome.tsv")
old5() { Rscript --vanilla "$MANGO_DRIVER" --stages 5 --threads 1 "$@"; }
run5() (
  out=$1; shift
  mkdir -p "$out"; cd "$out"
  cp "$saved"/50000000/rep1.{rmdup.bedpe,tagAlign} "$saved/supplied/rep1_peaks.slopPeak" .
  rc=0
  "$@" "${common[@]}" --verboseoutput TRUE --reportallpairs TRUE > score.log 2>&1 || rc=$?
  echo "$rc" > score.status
)
run5 all/legacy old5
run5 all/port mango-chiapet stage5
for group in noY chr13; do
  if [[ $group == noY ]]; then chrom=(--chromexclude chrY); else chrom=(--chrominclude chr13); fi
  run5 "$group/legacy" old5 "${chrom[@]}"
  run5 "$group/port" mango-chiapet stage5 "${chrom[@]}"
  (cd "$group/port" && mango-chiapet stage5-model "${common[@]}" "${chrom[@]}" > model.log)
done

# 診断用コピーで、強い対が0件のときだけ代入を飛ばす。
awk '/putpairs\[which\(putpairs\$P < 1\/totalcombos / {print "      if (any(putpairs$P < 1/totalcombos, na.rm=TRUE))"} {print}' "$MANGO_DRIVER" > diagnostic.R
echo '9bfaafc1b55c990acdcbc5b50ae7404504c13b23a61999116d939e5d362dcb3e  diagnostic.R' | sha256sum -c -
MANGO_DRIVER="$PWD/diagnostic.R" run5 noY/diagnostic old5 --chromexclude chrY

for out in all/legacy all/port noY/legacy noY/diagnostic chr13/legacy; do test "$(cat "$out/score.status")" = 1; done
for out in noY/port chr13/port; do test "$(cat "$out/score.status")" = 0; done
sha256sum -c "$PROJECT/reference/encode-rep1-stage5-model.sha256"
for f in noY/legacy/*_model.1.text; do cmp "$f" "noY/port/${f##*/}"; done
PYTHONPATH="$PROJECT" python3 - <<'PY'
from pathlib import Path
from reference.verify import check_stage5_table

for source in (Path("chr13/legacy"), Path("noY/diagnostic")):
    port = source.parent / "port"
    for table in source.glob("rep1.*_model.*.text"):
        assert table.read_bytes() == (port / table.name).read_bytes(), table
    for table in source.glob("rep1.interactions.*.mango"):
        check_stage5_table(port / table.name, table, tuple(range(11, 18)))
PY
```

## ENCSR404FPI 反復1の Stage 6 アーカイブと復元

反復1の先頭1万ペアから得た FASTQ 4本（`same` 13ペア、`chim` 1,444ペア）、SAM 2本（R1 は9行、R2 は12行）、重複除去前の BEDPE（6行）、tagAlign（10行）を使った。保存済みの入力を Stage 1〜4 の SHA-256 で確認し、ファイル名と更新時刻を保って旧版用と移植版用に複製した。固定版の R ドライバーと CPython 3.12.3 用の移植版 wheel 0.1.0 から、同じ GNU gzip 1.12 を呼び出した。

| 操作 | 旧版と移植版で確認した結果 |
|---|---|
| Stage 6 の初回実行 | 両版とも終了コード0。対象8本を圧縮して作業用の非圧縮ファイルを削除した。全8本で gzip 自体が両版でバイト単位で一致し、各ファイルは `gzip -t` に合格、展開内容も元と一致した。 |
| 同じディレクトリでの再実行 | 両版とも8本を圧縮済みと報告し、終了コード0。gzip の SHA-256、inode、変更時刻（ctime）は初回直後と一致した。圧縮対象外の `rep1.rmdup.bedpe` は初回・再実行後とも元と一致した。 |
| SAM 復元後の Stage 3 | 各版の gzip から SAM 2本を空の再開用ディレクトリに展開した。復元した SAM は Stage 2 の基準と一致し、Stage 3 は両版とも終了コード0。重複除去前後の BEDPE は各6行で保存済みの基準とバイト単位で一致した。PET 集計もマップ6、重複0、染色体間3、染色体内3、重複除去後6で一致した。 |

共用サーバーには初回・再実行・再開のログを `data/local/ENCSR404FPI/rep1-stage6-10000/` に保存した。圧縮バイト列の基準は旧版が初回に生成した8本から採った。[gzip の SHA-256](encode-rep1-stage6.sha256)

### アーカイブと復元の再現手順

Stage 3 の照合と同じ環境で、`PROJECT` と `MANGO_DRIVER` に絶対パスを指定し、空の作業ディレクトリから Bash で実行する。gzip ヘッダーは元ファイルの更新時刻を秒単位で含むため、`touch` で作業用コピーに検証時の値を設定する。

```bash
set -euo pipefail
export LC_ALL=C TZ=UTC
saved="$PROJECT/data/local/ENCSR404FPI"
stage3="$saved/rep1-stage3-10000/outputs"
inputs=("$saved"/rep1-stage1-10000/outputs/rep1_{1,2}.{same,chim}.fastq
        "$saved"/rep1-stage2-10000/outputs/rep1_{1,2}.same.sam
        "$stage3/rep1.bedpe" "$saved/rep1-stage4/10000/rep1.tagAlign")

for out in legacy port; do
  mkdir -p "$out/resume"
  cp --preserve=timestamps "${inputs[@]}" "$stage3/rep1.rmdup.bedpe" "$out/"
  if [[ $out == legacy ]]; then
    archive=(Rscript --vanilla "$MANGO_DRIVER" --threads 1 --stages 6)
    resume=(Rscript --vanilla "$MANGO_DRIVER" --threads 1 --stages 3)
  else
    archive=(mango-chiapet stage6)
    resume=(mango-chiapet stage3)
  fi
  (
    cd "$out"
    # 中間ファイルを再生成した場合も gzip ヘッダーの更新時刻を再現する。
    touch -m -d @1796281696 rep1_{1,2}.{same,chim}.fastq
    touch -m -d @1796287740 rep1_{1,2}.same.sam
    touch -m -d @1796287896 rep1.bedpe
    touch -m -d @1796288539 rep1.tagAlign
    "${archive[@]}" --prefix rep1 --outdir . > archive.log 2>&1
    test "$(grep -c 'Stage 6 archived and removed source:' archive.log)" -eq 8
    for source in "${inputs[@]}"; do
      name=${source##*/}
      test ! -e "$name"
      gzip -t "$name.gz"
      gzip -cd "$name.gz" | cmp - "$source"
    done
    cmp rep1.rmdup.bedpe "$stage3/rep1.rmdup.bedpe"
    sha256sum -c "$PROJECT/reference/encode-rep1-stage6.sha256"
    stat -c '%n %i %z' *.gz > first.stat

    "${archive[@]}" --prefix rep1 --outdir . > rerun.log 2>&1
    test "$(grep -c 'Stage 6 already archived:' rerun.log)" -eq 8
    sha256sum -c "$PROJECT/reference/encode-rep1-stage6.sha256"
    stat -c '%n %i %z' *.gz | cmp - first.stat
    cmp rep1.rmdup.bedpe "$stage3/rep1.rmdup.bedpe"

    for mate in 1 2; do
      sam="rep1_${mate}.same.sam"
      gzip -cd "$sam.gz" > "resume/$sam"
    done
    cd resume
    sha256sum -c "$PROJECT/reference/encode-rep1-stage2.sha256"
    "${resume[@]}" --prefix rep1 --outdir . > stage3.log 2>&1
    awk 'found {print} /^Results:$/ {found=1}' rep1.stats.txt > counts.txt
    sha256sum -c "$PROJECT/reference/encode-rep1-stage3.sha256"
    for f in rep1.bedpe rep1.rmdup.bedpe counts.txt; do cmp "$f" "$stage3/$f"; done
  )
done
for gz in legacy/*.gz; do cmp "$gz" "port/${gz##*/}"; done
```

## ENCSR404FPI 反復1の全量比較

入力はリリース済みの `ENCFF423AMD.fastq.gz`（R1、23,633,943,657 bytes、MD5 `f310261685da7eddd968b56aa09e764c`）と `ENCFF586HSW.fastq.gz`（R2、25,107,974,645 bytes、MD5 `7d56b00e5e0ef41bba6f71a6ec5a90d6`）。圧縮ファイルそれぞれの MD5 を再計算して配布記録と照合した。hg38 インデックス6本の SHA-256 と、そこから生成した25染色体の長さも先頭5,000万ペアの検証時と一致した。[インデックスの SHA-256](ucsc-hg38-bowtie1.sha256)

| 比較箇所 | 固定旧版と移植版の結果 |
|---|---|
| Stage 1 | 全332,014,807ペア。長さフィルタ前は same 386,682、chim 62,121,247、ambi 269,506,878。長さ条件を通った same は283,370ペア（全入力の0.0853%）、chim は47,967,513ペア。 |
| Stage 2・3 | Bowtie が一意にマップしたリードは R1 が134,088本、R2 が129,531本。BEDPE は147,294行、重複96,510行を除くと50,784行。Stage 1・3 の集計9項目と Bowtie の両端の集計が一致した。 |
| Stage 4 の入力 | MACS2 起動時に `-t` が指すファイルへのハードリンクを作り、終了後に照合した。両版・両条件の tagAlign はバイト単位で一致し、81,927行。MACS2 内部の重複フィルタ後は72,608タグ。 |
| 断片長を自動推定 | モデル推定に使えるピーク対が両版とも0件。MACS2 が推定中に終了コード1を返し、両版の Stage 4 も終了コード1。 |
| 断片長を147 bpに固定 | MACS2 は両版とも完走し、新規ピークは0件。旧版は空の narrowPeak を書き出し、ピーク統合時に停止。移植版は0件を検出した時点で停止し、両版の Stage 4 が終了コード1。 |

Stage 1 の FASTQ 4本、Stage 2 の SAM 2本（R1 は265,906行、R2 は266,162行）、Stage 3 の BEDPE 2本は、それぞれ先頭から末尾までバイト単位で一致した。この全量比較では、新規ピークを入力とする Stage 5 は実行条件を満たさなかった。公開ピークを与えた先頭5,000万ペアでの採点結果は[別の比較記録](#encsr404fpi-反復1の-stage-5-背景モデル)に示す。

共用サーバーの `data/local/ENCSR404FPI/rep1-full/` に、照合済みの重複除去後 BEDPE と tagAlign を各1本、集計、行数・バイト数、両版の実行ログと計測記録を保存した。全ファイルを再生成して確認するためのチェックサムはリポジトリで管理する。[全量比較の SHA-256](encode-rep1-full.sha256)

### 全量での資源使用量

共用 NFS 上の空の作業先で、旧版、移植版の順に各1回実行した。旧版は固定コミット `f6be5b9` と R 4.6.2、移植版は `0004b74` のコードと照合した CPython 3.12.3 用 wheel 0.1.0 と `uv.lock` の依存を使用した。両版とも Bowtie 1.3.1、GNU sort 9.4、BEDTools 2.30.0、MACS2 2.2.6、Bowtie と sort は1スレッド。

| 測定項目 | 固定旧版 | 移植版 |
|---|---:|---:|
| Stage 1〜3 の経過時間（圧縮入力から BEDPE・距離図まで） | 10,646.32 秒 | 3,417.10 秒 |
| Stage 1〜3 の最大 RSS | 1,187,420 KiB | 1,187,448 KiB |
| Stage 4 自動推定の経過時間／最大 RSS | 4.69 秒／118,108 KiB | 2.05 秒／50,532 KiB |
| Stage 4 固定長の経過時間／最大 RSS | 5.68 秒／124,452 KiB | 1.78 秒／50,520 KiB |
| 出力・一時ファイルの論理サイズ合計の観測最大値 | 247.68 GiB | 18.72 GiB |
| 同じ作業領域に対する割り当てブロック合計の観測最大値 | 253.46 GiB | 21.77 GiB |
| 上記のうち、入力を展開した一時 FASTQ の論理サイズ | 229.11 GiB | 0 GiB |

経過時間・最大 RSS は GNU time の `%e`・`%M`。Stage 1〜3 は旧版の1回の起動、新版の3コマンドを順次実行するシェルをそれぞれ計測した。作業領域には各版の中間・最終出力と専用 `TMPDIR` を含む。論理サイズは約1秒間隔で通常ファイルのサイズを合計し、割り当て量は `st_blocks × 512` をサンプリングした。既存の入力・インデックス・仮想環境・計測ログは集計の対象外とした。経過時間には共有ストレージの入出力とキャッシュ状態が影響する。

### 全量での実行条件

固定版の R ドライバーとインストール済み wheel の CLI を使う。空の作業ディレクトリを用意し、`PROJECT`、`MANGO_DRIVER`、`R_LIBS_USER` と外部ツールの PATH を上記と同様に設定する。旧版は展開した入力2本を `--outdir` 内に一時保存する。

```bash
set -eu
export LC_ALL=C TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
data="$PROJECT/data/local/ENCSR404FPI"
mkdir legacy port
s1=(--fastq1 "$data/fastq/ENCFF423AMD.fastq.gz" --fastq2 "$data/fastq/ENCFF586HSW.fastq.gz"
    --linkerA CGCGATATCTTATCTGACT --linkerB AGTCAGATAAGATATCGCG
    --singlelinker FALSE --keepempty FALSE --minlength 15 --maxlength 151)
s2=(--bowtieref /work/Database/bowtie-indexes/UCSC-hg38 --shortreads TRUE --threads 1)
Rscript --vanilla "$MANGO_DRIVER" --stages 1:3 --outdir legacy --prefix rep1 "${s1[@]}" "${s2[@]}"
mango-chiapet stage1 --outdir port --prefix rep1 "${s1[@]}"
mango-chiapet stage2 --outdir port --prefix rep1 "${s2[@]}"
mango-chiapet stage3 --outdir port --prefix rep1
```

Stage 4 は各版・各条件に専用の出力先を用意し、それぞれの `rep1.rmdup.bedpe` をそのディレクトリから参照する。両版に `--prefix rep1 --bedtoolsgenome "$data/rep1-stage4/genome.tsv"` を指定し、自動推定と `--MACS_shiftsize 147` を各1回実行する。ピークが得られた条件は同じ出力先で Stage 5 に進み、`--reportallpairs TRUE --verboseoutput TRUE` で全候補と有意な対を出力する。

再実行した Stage 1〜3 の各出力ディレクトリで、次の手順で全量の基準値と比較できる。旧版では自動推定時に残した `rep1.tagAlign` をこのディレクトリにコピーする。移植版で Stage 4 の失敗時に tagAlign を保持しなかった場合は、wheel の仮想環境で同じ関数を呼んで生成する。基準値には実行時に MACS2 に渡った tagAlign のチェックサムを使用した。[全量比較の SHA-256](encode-rep1-full.sha256)

```bash
awk '/^Results:$/{found=1; next} found' rep1.stats.txt | LC_ALL=C sort > counts123.txt
if [ ! -f rep1.tagAlign ]; then
  python -I -c 'from pathlib import Path; from mango_chiapet.stage4 import build_tagalign; build_tagalign(Path("rep1.rmdup.bedpe"), Path("rep1.tagAlign"))'
fi
sha256sum -c "$PROJECT/reference/encode-rep1-full.sha256"
```

## K562 RAD21 反復1の Stage 1 比較

GSE59395 の試料 GSM1436264（SRX652235）は ENCODE の ENCSR000FDB に対応する。SRA の元ファイル名、圧縮サイズ、MD5 を ENCODE の公開 FASTQ の登録値と照合し、R1/R2 の相互リンクと各ランのペア数も確認した。今回の対象は生物学的反復1のライブラリ ENCLB555ABA。全量は技術反復2つを合わせた253,613,068ペア。[GEO 試料](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1436264)・[ENCODE 実験](https://www.encodeproject.org/experiments/ENCSR000FDB/)・[SRA の元ファイル情報](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX652235&rettype=full&retmode=xml)

| 生物学的／技術反復 | ライブラリ | GEO 旧登録のラン | ENCODE のラン | R1 / R2 | 全ペア数 |
|---|---|---|---|---|---:|
| 1 / 1 | ENCLB555ABA | SRR1514665 | SRR8659143 | ENCFF002ENW / ENCFF002ENX | 115,140,018 |
| 1 / 2 | ENCLB555ABA | SRR1514666 | SRR8659142 | ENCFF002ABR / ENCFF002ABS | 138,473,050 |
| 2 / 1（対象外） | ENCLB555ABB | SRR1514667 | SRR8659141 | ENCFF002ABU / ENCFF002ABT | 148,398,674 |

入力は共用サーバーの `/work2/ChIA-PET/GSE59395_Snyder_K562/fastq/Rad21_K562_{1,2}.fastq.gz`。`dump.sh` と `cat.sh` によれば、上表の旧登録3ランを `fastq-dump --split-files` で展開し、mate ごとに表の順で連結している。両反復が入った共有ファイルを `data/local/ENCSR000FDB/pooled-fastq` から参照する。反復1を全量で使う際は両端とも最初の2ランだけを取り出し、ラン別の件数と境界の ID を確認する。

Heidari らの Methods に掲載されたリンカー A/B の逆相補配列の先頭10塩基は、固定旧版がリード中で検索する `GTTGGATAAG` / `GTTGGAATGT` と一致する。両方を完全一致で検索し、旧版既定の `--keepempty FALSE`、トリミング後15〜25 bp（両端）を使う。次の Stage 2 用に Bowtie 1.3.1 の `/work/Database/bowtie-indexes/UCSC-hg19` を選び、`bowtie-inspect -s` で chr1〜22・chrX・chrY・chrM の25配列と長さを確認した。[ライブラリのリンカー](https://www.asc.ohio-state.edu/statistics/statgen/joul_aut2014/heidariGenomeRes14.pdf#page=18)・[hg19 インデックス6本の SHA-256](ucsc-hg19-bowtie1.sha256)

各技術反復の先頭10,000ペアを元の順で抜粋した。全ペアで両端のランとスポット ID が一致し、全40,000リードで配列は101塩基、品質値は101文字だった。固定旧版と CPython 3.12.3 用 wheel 0.1.0 の Stage 1 を各2回実行し、集計4項目と FASTQ 4本がいずれもバイト単位で一致した。入力からも独立にラン別分類とトリミング位置を求め、全出力のヘッダー、配列、区切り行、品質値、順序を照合した。

| ラン | 入力ペア | same（長さ判定前） | chim（長さ判定前） | ambi | same 出力 | chim 出力 |
|---|---:|---:|---:|---:|---:|---:|
| SRR1514665 | 10,000 | 8,427 | 199 | 1,374 | 7,678 | 87 |
| SRR1514666 | 10,000 | 8,479 | 223 | 1,298 | 7,708 | 115 |
| 合計 | 20,000 | 16,906 | 422 | 2,672 | 15,386 | 202 |

抜粋入力、出力各1組、ログ、配布元のメタデータは `data/local/ENCSR000FDB/rep1-stage1/` に保存した。下記は空の作業ディレクトリでの再生成手順。`PROJECT` と `MANGO_DRIVER` は絶対パスとし、固定旧版の R ライブラリと外部ツール、インストール済み wheel の CLI を上記と同じように設定する。[抜粋入力・出力・集計の SHA-256](k562-rad21-rep1-stage1.sha256)

```bash
set -eu
export LC_ALL=C TZ=UTC
src="$PROJECT/data/local/ENCSR000FDB/pooled-fastq"
mkdir inputs legacy port
first=$((4 * 115140018 + 1))
last=$((first + 4 * 10000 - 1))
for mate in 1 2; do
  sed -n "1,40000p;${first},${last}p;${last}q" \
    < <(gzip -dc "$src/Rad21_K562_${mate}.fastq.gz") > "inputs/rep1_${mate}.fastq"
done
s1=(--prefix rep1 --fastq1 inputs/rep1_1.fastq --fastq2 inputs/rep1_2.fastq
    --linkerA GTTGGATAAG --linkerB GTTGGAATGT --singlelinker FALSE
    --keepempty FALSE --minlength 15 --maxlength 25)
Rscript --vanilla "$MANGO_DRIVER" --stages 1 --threads 1 --outdir legacy "${s1[@]}"
mango-chiapet stage1 --outdir port "${s1[@]}"
for impl in legacy port; do
  awk '/^Results:$/{found=1; next} found' "$impl/rep1.stats.txt" > "$impl/counts.txt"
  sed "s|  outputs/|  $impl/|" "$PROJECT/reference/k562-rad21-rep1-stage1.sha256" | sha256sum -c -
done
```

## K562 RAD21 反復1の全量比較

共有 FASTQ の R1・R2 から、同じ生物学的反復の `SRR1514665`（115,140,018ペア）と `SRR1514666`（138,473,050ペア）を元の順に取り出す。両端それぞれで、各レコードのランとスポット番号が期待する連番に一致すること、配列と品質値が101文字であることを確認する。最後の採用レコードは `@SRR1514666.138473050`、その直後の対象外レコードは `@SRR1514667.1`。共有入力は読み取り専用で開き、同じ抽出ファイル2本を旧版と移植版に渡す。

Stage 1 は上記の2リンカーと15〜25 bpの長さ条件を用いる。Stage 2 は SHA-256 照合済みの hg19 インデックスと `--shortreads TRUE --threads 4` を使う。各ランの先頭1万ペアでこの設定を先に検証したところ、SAM は R1 が9,812行、R2 が9,019行、BEDPE は重複除去前5,771行・除去後5,769行で、いずれも旧版と移植版でバイト単位で一致した。

全量の抽出結果は各端253,613,068レコード、72,658,900,904 bytes。旧版ドライバーは固定コミット `f6be5b9`、移植版は CPython 3.12.3 用 wheel 0.1.0（SHA-256 `c399e715b245c34900b90d5b1fc8b9ee5e29f6617077241903effd853bcfdd4b`）と `uv.lock` の依存を使用した。この仮想環境で回帰テスト45件がすべて成功した。Stage 4 は hg19 の25配列で MACS2 に断片長を自動推定させる（`--gsize hs --MACS_qvalue 0.05`）。Stage 5 の背景モデルは常染色体と chrX を対象とし、`--chromexclude chrM,chrY --reportallpairs TRUE --verboseoutput TRUE` で全候補と有意な対を出力する。

| 段階 | 旧版と移植版の照合結果 |
|---|---|
| Stage 1 | 長さ判定前は same 194,737,154、chim 5,174,598、ambi 53,701,316ペア。両端とも15〜25 bpの条件を通った same は175,694,357ペア、chim は2,204,025ペア。分類件数と出力 FASTQ 4本が一致した。 |
| Stage 2 | 一意にマップされたリードは R1 が97,679,085本、R2 が97,463,205本。Bowtie の集計と、未マップ行を含むソート済み SAM 2本（103,383,246行・102,932,387行）が一致した。 |
| Stage 3 | BEDPE は重複除去前61,316,670行、重複51,892,390行、除去後9,424,280行。BEDPE 2本と PET 集計5項目が一致した。 |
| Stage 4 | tagAlign の16,518,739行が一致した。MACS2 は47,306組のピーク対から断片長を138 bpと推定した。新規ピーク34,957件と、両側500 bpの拡張後に統合した32,564区間は行順・座標を含めてバイト単位で一致した。 |
| Stage 5 背景モデル | 自己ライゲーション閾値は16,768 bp。ピーク深度32,564行、距離分布50ビン、2回のモデル表8本がバイト単位で一致した。距離条件を満たす背景は602,036対。モデルに使った PET は初回43,639、2回目39,058。 |
| Stage 5 相互作用 | 全25,486候補対の座標・順序・両ピークの深度・PET 数・距離が一致した。BH 補正後の `Q < 0.05` かつ `PETs >= 2` の1,554対は、両版で同じ組合せが同じ順に出力された。 |

全候補の P・Q にゼロと欠損はなかった。参照値が `1e-12` 以上での最大相対誤差は P が `4.06e-12`、Q が `4.93e-12`。それ未満での常用対数の差は P・Q とも最大 `3.37e-12` 以下で、いずれも許容差 `1e-8` 内だった。各版で全候補表に有意条件を再適用し、有意対表の全行を再現した。両版とも Stage 1〜5 が正常終了し、Stage 3・5 の診断用 PDF 3本を各1ページで生成した。[数値比較基準](#stage-5-の比較基準)

共用サーバーの `data/local/ENCSR000FDB/rep1-full/` に、両版の全候補表・有意対表・診断 PDF を `legacy/` と `port/` に分けて保存した。`evidence/common/` に重複除去後 BEDPE・tagAlign の圧縮版、ピーク・深度・距離の各表、`evidence/models/` に照合済みのモデル表8本、`logs/` に段階別のログと集計がある。モデル表の移植版は Stage 5 実行中の一時出力をハードリンクで保存して比較した。リポジトリには抽出した入力、共通出力、両版それぞれの採点表の [SHA-256](k562-rad21-rep1-full.sha256) を記録した。

### 全量入力の再生成

空の作業ディレクトリで、Bash と GNU coreutils を使って同じ入力を再生成できる。抜粋後にチェックサムを検査し、元の共有 FASTQ はそのまま保持する。

```bash
set -eu
export LC_ALL=C
src="$PROJECT/data/local/ENCSR000FDB/pooled-fastq"
manifest="$PROJECT/reference/k562-rad21-rep1-full.sha256"
mkdir inputs
for mate in 1 2; do
  file="inputs/rep1_${mate}.fastq"
  awk -v n1=115140018 -v total=253613068 '
    NR % 4 == 1 {
      pair = int((NR - 1) / 4) + 1
      if (pair == total + 1) { done = ($1 == "@SRR1514667.1"); exit }
      run = pair <= n1 ? "SRR1514665" : "SRR1514666"
      spot = pair <= n1 ? pair : pair - n1
      if ($1 != sprintf("@%s.%d", run, spot)) exit 1
    }
    NR % 4 == 3 && substr($0, 1, 1) != "+" { exit 1 }
    (NR % 4 == 2 || NR % 4 == 0) && length($0) != 101 { exit 1 }
    { print }
    END { if (!done) exit 1 }
  ' < <(gzip -dc "$src/Rad21_K562_${mate}.fastq.gz") > "$file.partial"
  mv "$file.partial" "$file"
done
awk '$2 ~ /^inputs\//' "$manifest" | sha256sum -c -
```

同じ作業ディレクトリで、固定旧版のドライバー・R ライブラリと、インストール済み wheel の CLI を使う。Bowtie 1.3.1、GNU sort 9.4、BEDTools 2.30.0、MACS2 2.2.6 を両版から参照できるようにする。

```bash
export LC_ALL=C TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
index=/work/Database/bowtie-indexes/UCSC-hg19
bowtie-inspect -s "$index" | awk -F '\t' '$1 ~ /^Sequence-[0-9]+$/ {print $2 "\t" $3}' > hg19.genome.tsv
mkdir legacy port
for stage in 1 2 3 4 5; do
  case "$stage" in
    1) args=(--fastq1 "$PWD/inputs/rep1_1.fastq" --fastq2 "$PWD/inputs/rep1_2.fastq"
             --linkerA GTTGGATAAG --linkerB GTTGGAATGT --singlelinker FALSE
             --keepempty FALSE --minlength 15 --maxlength 25) ;;
    2) args=(--bowtieref "$index" --shortreads TRUE --threads 4) ;;
    3) args=() ;;
    4) args=(--bedtoolsgenome "$PWD/hg19.genome.tsv" --gsize hs --MACS_qvalue 0.05) ;;
    5) args=(--bedtoolsgenome "$PWD/hg19.genome.tsv" --chromexclude chrM,chrY
             --reportallpairs TRUE --verboseoutput TRUE) ;;
  esac
  Rscript --vanilla "$MANGO_DRIVER" --stages "$stage" --outdir "$PWD/legacy" --prefix rep1 "${args[@]}"
  mango-chiapet "stage$stage" --outdir "$PWD/port" --prefix rep1 "${args[@]}"
done
for impl in legacy port; do
  sed -n "s|  outputs/|  $impl/|p" "$manifest" | sha256sum -c -
done
awk '$2 ~ /^(legacy|port)\//' "$manifest" | sha256sum -c -
```
