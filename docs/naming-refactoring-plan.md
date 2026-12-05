# mango-chiapet のモジュール命名と責務のリファクタリング計画

2026-12-05 作成。設計時のコードは `c358ff6d4de7`。実装は工程1の基準測定から始め、検証が済んだ工程にチェックを入れる。

## 設計方針と互換性

Rust は FASTQ・SAM をファイル単位で処理し、一時ディレクトリに結果を書いて件数を Python に返す。Python は外部ツールの実行、統計処理、描画、集計、最終出力の確定を担当する。この分担を生かし、`src/` と `python/mango_chiapet/` の各直下で処理内容を表す名前に改める。Stage 5 は候補生成・背景モデル・採点の3ファイルで扱う。

- **CLI と出力**　`stage1`〜`stage6`、`stage5-preprocess`、`stage5-model` のコマンド名、引数・既定値、標準出力・標準エラー、終了コードを維持する。出力ファイル名・列・行順・数値表記、ログのステージ名・処理名・集計キー、失敗時の出力保持と再実行時の削除条件も互換性に含める。[利用者向けの仕様](../README.md)
- **Python からの直接利用**　`mango_chiapet._core.parse_fastq` と `mango_chiapet._core.build_bedpe` は、新名と同じ関数への別名として公開する。参照手順で使っている `mango_chiapet.stage4.build_tagalign` は、旧 `stage4.py` から `peaks.build_tagalign` を再公開する。それ以外の旧ステージモジュールを直接 import しているコードは、下表の新パスへ移行する。[拡張と CLI のパッケージ設定](../pyproject.toml)・[直接 import を使う参照手順](../reference/README.md)
- **ディレクトリとステージ番号**　CLI の入口 `cli.stage1`〜`cli.stage6`、ステージ単位のテストと fixture、旧版対応表には番号を残す。`docs/` は設計・移植記録、`reference/` は旧版の再現環境と比較手順、`tests/fixtures/` はテスト入力と期待値を扱う。今回の変更は各ディレクトリ内で完結する。

## 改名と移動の対応表

Python のパスは `python/mango_chiapet/` からの相対パス。表中の新名は実装後の名前を表す。

| 現在のファイル・関数 | 実装後のファイル・関数 | 責務と改名の理由 |
|---|---|---|
| `src/stage1.rs` の `parse_fastq` | `src/linkers.rs` の `classify_and_trim_fastq` | ペアをリンカーで分類し、長さ条件を満たすリードをトリミングして FASTQ 4本に書く。件数は長さフィルタ前に集計する。 |
| `src/stage3.rs` の `build_bedpe` | `src/bedpe.rs` の `build_and_deduplicate_bedpe` | SAM を正規化 QNAME で照合し、重複除去前後の BEDPE を両方生成する。 |
| `stage4.py` の `extend_peaks` | `peaks.py` の `extend_and_merge_peaks` | ピークの拡張・統合後に任意の blacklist を適用する。`build_tagalign`、`call_peaks`、`count_supplied_peaks` は名前を引き継ぐ。 |
| `stage4.py` の `r_score` | `legacy_format.py` の `format_number` | ピーク、距離表、モデル、相互作用表に共通する旧版の数値整形。4モジュールから `legacy_format.format_number` を呼ぶ。 |
| `stage5.py` の `preprocess` | `candidates.py` の `prepare` | 深度表・距離表・候補表を生成し、閾値と候補数を返す。CLI では `candidates.prepare(...)` と読む。 |
| 同 `collect_pet_ends` | `write_pet_ends_and_bin_distances` | BEDPE を1回走査し、選択染色体の端を書き出しながら、染色体選択とは独立に同一染色体 PET の距離を集計する。 |
| 同 `distance_table` | `estimate_self_ligation_cutoff(..., table_path)` | 距離・バイアス表の出力先を引数で示し、推定した閾値を返す。 |
| 同 `count_pairs` | `count_peak_pair_support` | BEDPE の同じ行に由来する左右の端を組み合わせ、各ピーク対の支持 PET 数を求める。 |
| `stage5_model.py` | `background_model.py` | `fit_models` が2回の当てはめと二項検定を担当し、`write_predictions` が予測表を書く。両関数名を引き継ぐ。 |
| `stage5_score.py` の `write_interactions` | `interaction_scoring.py` の `score_and_write_interactions` | モデルを呼び出し、P 値を補正して最終表を生成する。採点済みの行の選別と書き出しを同ファイルの `_write_scored_rows` に分ける。 |
| `stage6.py` | `archive.py` | `archive_file` が1ファイルの圧縮・検証・元ファイル削除を、`archive_intermediates` が複数ファイルの処理と失敗集約を担当する。 |
| `cli.py` の `merge_pet_counts(source, dest, counts)` | 同 `merge_result_counts(staged_stats, published_stats, counts)` | 既存の `published_stats` を読み、ピーク数・相互作用数も含む集計を `staged_stats` に書く。 |

## 実装手順と完了条件

### 1. 変更前の基準を記録する

リポジトリのルートで実行する。CPython 3.12、Bowtie 1.3.1（`bowtie-build` を含む）、MACS2 2.2.6、BEDTools 2.30.0、GNU sort・gzip を使う。[開発環境](../README.md#インストール)・[CI の実行環境](../.github/workflows/ci.yml)

```sh
uv sync --locked --python 3.12
uv run --locked python -I -m unittest discover -v -s tests
```

- [x] 変更前の `c358ff6d4de7` で全57件成功、失敗0件、スキップ0件。CPython 3.12.10 と上記の外部ツールを使用し、ローカルの ENCODE データも照合した。開発環境の初回同期後に `_core` を読み込めなかったため、既存 wheel とバイト一致するビルド済み拡張を使って全件を再実行し、この結果を基準とした。

### 2. 数値整形を共有モジュールへ移す

現行の `r_score(field: str)` の本体と各呼び出し側の引数変換を保ったまま移す。Stage 4 の narrowPeak の3列と、Stage 5 の距離表・モデル表・予測表・最終表を新しい関数へつなぐ。候補表の距離の `.15g` と、閾値を数値に丸める `.5g` は用途が異なるので、それぞれの計算箇所に置く。

- [x] 変更後の wheel を工程1と同じ仮想環境にインストールし、`.venv/bin/python -I -m unittest discover -v -s tests` で全57件成功、失敗0件、スキップ0件。Stage 4 の narrowPeak と、負のゼロ、固定小数・指数表記、`Inf`・`NA` を新しい関数で照合した。[Stage 4 テスト](../tests/test_stage4.py)

Stage 5 の fixture で `stage5-model` と `stage5 --verboseoutput --reportallpairs` をそれぞれ8ビンで実行した。変更前後で深度表・距離表・候補表、モデル表8本、予測表、相互作用表2本、集計の計15ファイルがバイト単位で一致した。閾値は 1,456.3 bp、候補47対、有意1対だった。[Stage 5 テスト](../tests/test_stage5.py)

### 3. モジュールと関数を改名し、呼び出し元を更新する

- **Rust**　対応表の2ファイルを移し、`src/lib.rs` の `mod` と PyO3 の export、CLI の `_core` 呼び出しを新名にする。共有の `normalise_qname` は `lib.rs` に置く。新旧名は引数名・順序、戻り値タプルの順序、一時ファイル名を共有する。特に Stage 3 の `raw.bedpe` と `unique.bedpe` は Python が最終名に対応付ける。[拡張の入口](../src/lib.rs)・[CLI](../python/mango_chiapet/cli.py)
- **Python**　対応表どおりにファイルと関数を移し、CLI の先頭と分岐内の import、採点から背景モデルへの import を更新する。モデル・採点・描画は現在と同じタイミングで読み込む。`selected_chromosomes` は一度だけ呼び、候補集計と背景モデルに同じ染色体順を渡す。tagAlign 用の鎖反転と、元の鎖を使う候補集計はそれぞれのモジュールに置く。この工程の `score_and_write_interactions` は改名までとする。
- **テストと文書**　`test_stage4.py`・`test_stage5.py`・`test_stage6.py` の直接 import と、文字列で指定する `patch("mango_chiapet.stage6.subprocess.run", ...)` を更新する。`reference/README.md` の `build_tagalign` 実行例2か所は新パスに揃え、移植記録から現行ソースへのリンクも更新する。[Stage 6 テスト](../tests/test_stage6.py)・[参照手順](../reference/README.md)・[修正記録](post-review-implementation-plan.md)

- [x] 変更前の `0d5167f` で既存57件が成功。改名後の Rust 拡張を含む wheel を同じ環境にインストールし、全59件が成功した（失敗0件、スキップ0件）。FASTQ・BEDPE の内容と順序、集計、Stage 6 の部分成功後の再実行を含む。
- [x] `test_install.py` に互換性テストを2件追加した。ネイティブ関数2つの新旧名はそれぞれ同じオブジェクトを指し、旧パスの `build_tagalign` は `peaks.build_tagalign` と同じ関数を指す。[インストールテスト](../tests/test_install.py)

CLI 本体と8サブコマンドのヘルプは変更前後でバイト単位で一致した。工程2と同じ Stage 5 の8ビンの入力で、`stage5-model` と `stage5 --verboseoutput --reportallpairs` の標準出力、表・集計15ファイルもそれぞれ一致した。

### 4. Stage 5 の採点と行出力を分ける

1. `background_model.fit_models` に、予測値・二項検定の P 値・可能対数を返すことと、モデル表8本・診断図を一時ディレクトリに書くことを明記する。初回の P 値で強いと判定した対は、ビンへの割り当てを保ったまま、再推定に使う PET 数をゼロにする。2回目の検定にも元の観測 PET 数を使う。
2. `score_and_write_interactions` はファイルとヘッダーを準備してから `fit_models` を呼ぶ。`stage5` は `InsufficientPairs` だけを空表での正常終了に変換し、`stage5-model` は同じ例外で失敗する。推定できた場合は `adjust_pvalues` に `MHT=all` なら可能対数、`found` なら観測対数を渡す。
3. `_write_scored_rows` は候補行・予測値・P 値・Q 値を現在の `zip(..., strict=True)` で対応付ける。行を順次処理し、`Q < FDR` かつ `PETs >= minPETS` を満たす行を有意対表へ、指定時は全行を全対表へ書き、有意件数を返す。最終配置・不要な出力の削除・集計の確定は引き続き `cli.publish` が担当する。

- [x] `tests/fixtures/stage5` の8ビンで閾値 1,456.3 bp、候補47対、背景65対、当てはめに使う PET 数が初回118・2回目92、有意1対（26 PET）を再現した。旧版の期待値と照合し、モデル表8本はバイト単位で、予測値と P・Q 値は既存の許容差で一致した。[比較基準](../reference/README.md#stage-5-の比較基準)
- [x] 通常8列・詳細18列、データ不足時の0バイト・ヘッダーのみの空表、補正の検定数、有意判定の境界、失敗時の既存出力保持、再実行時の古い全対表・モデル PDF の削除を既存テストで確認した。[Stage 5 テスト](../tests/test_stage5.py)

変更前の `e2a832d` と変更後の wheel を同じ仮想環境で検証し、Stage 5 のテストは前後とも全21件成功した（失敗0件、スキップ0件）。8ビンで実行した `stage5-model` と `stage5 --verboseoutput --reportallpairs` は、両コマンドの標準出力と表・集計15ファイルが変更前後でバイト単位で一致した。

工程2〜4の Stage 5 単独テストは次のコマンドで実行できる。

```sh
uv run --locked python -I -m unittest discover -v -s tests -p 'test_stage5.py'
```

### 5. 配布する wheel で全体を検証する

リポジトリのルートで次を実行する。wheel の出力先と仮想環境を新規に作り、ロック済みの依存関係と今回ビルドした wheel をインストールする。これで開発環境に残った旧モジュールが import の誤りを隠すことを防げる。[wheel のビルドとテスト](../.github/workflows/ci.yml)

```sh
wheel_check=$(mktemp -d)
uv build --wheel --python 3.12 --out-dir "$wheel_check/dist"
uv venv --python 3.12 "$wheel_check/venv"
uv export --locked --no-dev --no-emit-project -o "$wheel_check/requirements.txt"
uv pip install --python "$wheel_check/venv/bin/python" -r "$wheel_check/requirements.txt"
uv pip install --python "$wheel_check/venv/bin/python" --no-deps "$wheel_check"/dist/*.whl
"$wheel_check/venv/bin/python" -I -m unittest discover -v -s "$PWD/tests"
```

- [x] コミット `9886aa7d01ba` から `mango_chiapet-0.1.0-cp312-cp312-linux_x86_64.whl` をビルドし、新規の CPython 3.12.10 仮想環境にインストールした。依存関係はこの環境を `UV_PROJECT_ENVIRONMENT` に指定し、`uv sync --offline --locked --no-dev --no-install-project` でキャッシュから導入した。実行時依存12件のバージョンがすべて `uv.lock` と一致した。
- [x] リポジトリの外から全59件を実行し、成功59件、失敗0件、スキップ0件。旧パスの `build_tagalign` と Rust 関数の旧名、ENCODE 基準データ、FASTQ から最終表までの出力・集計・ログを確認した。診断 PDF の生成条件と描画内容、統計値も既存テストの基準を満たした。[互換性テスト](../tests/test_install.py)・[通し解析テスト](../tests/test_end_to_end.py)・[診断図の検証](../tests/test_stage5.py)
