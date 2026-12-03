# Mango ChIA-PET

ChIA-PET 解析ツール Mango の Python・Rust 移植版です。Stage 1 でペア FASTQ のリンカー分類とトリミングを行い、Stage 2 で `same` の両端をマッピングして SAM を出力します。後続ステージの移植順と旧版との比較結果は[移植計画](docs/porting-plan.md)にまとめています。

## 開発環境

対象は Linux x86_64 と CPython 3.12 です。uv、rustup、C リンカーを用意し、プロジェクトのルートで実行します。Stage 2 のテストには Bowtie 1.3.1 の `bowtie` と `bowtie-build`、GNU `sort` を PATH に用意します。Rust の版は `rust-toolchain.toml`、Python と Rust の依存は `uv.lock` と `Cargo.lock` で固定しています。

```sh
uv sync --locked --python 3.12
uv run --locked mango-chiapet --help
uv run --locked python -I -m unittest discover -v -s tests
```

## Stage 1

合成6ペアの例をプロジェクトのルートから実行できます。

```sh
uv run --locked mango-chiapet stage1 \
  --fastq1 tests/fixtures/tiny/tiny_1.fastq --fastq2 tests/fixtures/tiny/tiny_2.fastq \
  --outdir results --prefix tiny
```

入力は4行形式の FASTQ または `.gz` です。複数の組は `--fastqdir DIR` で指定します。同じ接頭辞の `*_1.fastq.gz` と `*_2.fastq.gz`（または `*_R1.fastq.gz` と `*_R2.fastq.gz`）を組にし、接頭辞の順で処理します。連結 gzip も順に読み込みます。

旧版と同じ既定値でリンカー A/B を完全一致で検索し、両端がトリミング後に15〜25 bpのペアを出力します。`--linkerA`、`--linkerB`、`--minlength`、`--maxlength` で変更できます。`--singlelinker` は A のみを検索し、`--keepempty` は片端だけでリンカーが一意に見つかったペアを `same` に含めます。

この例は `results/` に `tiny_{1,2}.{same,chim}.fastq` の4本と `tiny.stats.txt` を作成します。集計は長さフィルタ前の件数です。合成例では `same` 4組のうち3組が FASTQ に残ります。read ID・ペア数の不一致、レコードの途中終了、gzip の破損を検出した場合は終了コード 1 を返し、同じ接頭辞の既存の結果を保持します。

## Stage 2

Stage 1 と同じ `--outdir` と `--prefix` を指定します。`--bowtieref` は解析対象ゲノムの Bowtie 1 インデックスのベース名です。たとえば最初のファイルが `/refs/genome.1.ebwt` なら次のように実行します。

```sh
uv run --locked mango-chiapet stage2 \
  --outdir results --prefix tiny --bowtieref /refs/genome --threads 2
```

`tiny_{1,2}.same.fastq` を片端ずつマッピングし、GNU sort で並べたヘッダーなしの `tiny_{1,2}.same.sam` を保存します。既定は短鎖向けの完全一致（`-v 0`）で、`--shortreads FALSE` は旧版の長鎖設定（`-n 2 -l 50 --best`）を使います。`--threads` の既定は1です。Bowtie の実行ファイルは `--bowtiepath` で指定できます。

品質スコア形式は旧版に合わせ、各 mate の先頭最大1万件の FASTQ ヘッダーから選びます。ヘッダーに `0` があれば Phred+33、なければ `=` があり `A` がない場合に Solexa、それ以外は Phred+64 です。両端の処理が成功してから SAM を配置するため、失敗時には既存の SAM 2本を保持します。

## wheel のビルド

```sh
uv build --wheel --python 3.12
```

wheel は `dist/` に生成されます。CI は別の仮想環境にこの wheel をインストールし、CLI と Rust 拡張を確認します。

旧版との比較には[参照環境と検証手順](reference/README.md)を使います。
