# mango-chiapet の prek 導入計画

2026-12-06 作成。基準コミットは `00864b9c3310`。次のセッションは PR 1 の「設定と F402 修正」から始める。

| 実装順 | 変更をまとめる単位 | 完了の目安 |
|---|---|---|
| PR 1・コミット1 | フックの設定、開発依存と `uv.lock`、`F402` の修正 | Ruff の lint が通り、このコミット自身の件名も `commit-msg` で検査される。 |
| PR 1・コミット2 | Ruff と rustfmt の初回整形 | 整形差分だけをコミットし、`prek run --all-files` の再実行と既存 CI が通る。 |
| PR 2 | `_core.pyi` と Python 側の型修正、ty フック | パッケージとテスト全体の診断が0件になってから ty を必須化し、対象の変更で検査が起動することを確認する。 |

**ツール管理**　Git フックは PATH 上の `prek` で起動する。この環境では mise の `prek 0.6.0` を使い、`prek install`・`prek run` を直接実行する。uv の `lint` グループで管理するのは、PR 1 の `ruff`・`commitizen` と PR 2 の `ty`。rustfmt は Rust ツールチェーンで管理する。

**CI の担当**　wheel ビルド、インストール済み wheel のテスト、`uv lock --check` は既存 CI が実行する。genefeat からは Ruff の lint・format を別々に実行する構成と、大容量ファイルの閾値を採用する。[既存 CI](../.github/workflows/ci.yml)・[genefeat の設定](https://github.com/jsakatsume/genefeat/blob/main/.pre-commit-config.yaml)

## 開発者と Codex が使うコミット規約

件名は `type(scope): description`。scope は任意で、説明は従来の履歴に合わせて短い英語の動詞句を使う。機能追加は `feat`、バグ修正は `fix`、文書は `docs`、開発ツールの設定は `chore`、機械整形は `style` が目安。破壊的変更はコロンの前の `!` または `BREAKING CHANGE: 説明` フッターで示す。[Conventional Commits 1.0.0 日本語版](https://www.conventionalcommits.org/ja/v1.0.0/)

書式は Commitizen で検査し、粒度は「一緒に読むと変更理由が分かるか」で決める。今回合意した例は次の2コミット。

1. `chore: configure prek hooks for Python and Rust` に、設定・`uv.lock`・`tests/test_stage3.py` の `F402` 修正をまとめる。ループ変数の改名は、導入する lint を通すための小さな修正として一緒にレビューできる。
2. `style: apply initial formatting` に、Ruff と rustfmt が生成した差分だけをまとめる。基準時点で Python は `python/`・`tests/` の17/22ファイル、`docs/guide/scripts/` と `reference/verify.py` を含む追跡ファイル全体では20/25ファイルが整形対象。

## PR 1　件名検査と4本のファイル検査

### コミット1　設定と F402 修正

- `pyproject.toml` の `lint` グループには PR 1 で `ruff` と `commitizen` を追加し、`uv.lock` を更新する。事前検証の Ruff は `0.17.6`。Ruff の `lint.select` に `E4,E7,E9,F` を指定する。
- `.pre-commit-config.yaml` に下表を設定する。通常のステージは `default_stages: [pre-commit]`、インストール対象は `default_install_hook_types: [pre-commit, commit-msg]` とし、件名検査だけに `stages: [commit-msg]` を指定する。表中の Ruff、Commitizen、PR 2 の ty はいずれも `uv run --no-sync` 経由で実行する。[prek の設定](https://prek.j178.dev/0.6.0/reference/configuration/)
- `pyproject.toml` の `[tool.commitizen]` で `allowed_prefixes = []` を設定し、`Merge` や `fixup!` で始まる件名も検査する。[Commitizen の既定の例外](https://commitizen-tools.github.io/commitizen/commands/check/#--allowed-prefixes)
- `rust-toolchain.toml` の `minimal` プロファイルに `components = ["rustfmt"]` を追加する。`tests/test_stage3.py` では import 済みの `records` を隠すループ変数を改名する。[Rust ツールチェーン](../rust-toolchain.toml)・[該当テスト](../tests/test_stage3.py)

| ID | 起動条件 | 実行内容 |
|---|---|---|
| `ruff-check` | ステージした `.py`・`.pyi` | 対象ファイルに `ruff check`。指摘は手で修正する。 |
| `ruff-format` | 同上 | 対象ファイルに `ruff format`。差分を確認して再ステージする。 |
| `cargo-fmt` | `.rs` の変更 | `pass_filenames: false` で `cargo fmt --all` を1回実行する。 |
| `check-added-large-files` | Git に新規追加するファイル | prek 組み込みの `repo: builtin` で `--maxkb=50000` を指定する。小さな FASTQ fixture は通る。 |
| `commitizen` | Git が `commit-msg` に渡すメッセージファイル | `cz check --commit-msg-file` にそのファイル名を渡す。 |

大容量検査以外は `repo: local` を使う。**導入時の最初のコミットの前に**、リポジトリのルートで次を実行する。先に件名検査を有効にすると、最初のコミットにも規約を適用でき、F402 修正とファイル全体の整形を分けられる。

```sh
uv sync --locked --no-editable --group lint --python 3.12
prek install --hook-type commit-msg
prek run ruff-check --all-files
```

### コミット2　初回整形

コミット1の直後に両ステージを有効化し、追跡ファイル全体を整形する。差分を確認してステージし、全件検査を通してからコミットする。

```sh
prek install
prek run ruff-format --all-files
prek run cargo-fmt --all-files
```

導入後の新しいクローンでは、`prek --version` を確認し、上記の `uv sync` と通常の `prek install` で両ステージを有効にする。prek が未導入の環境では `uv tool install prek` でも用意できる。`pyproject.toml` または `uv.lock` を変更した際は開発環境も再同期する。[既存のインストール手順](../README.md)・[prek のインストール方法](https://prek.j178.dev/installation/)

### PR 1 の完了条件

- [ ] 初回整形をステージした後、`prek run --all-files` が成功し、再実行しても差分が増えない。`--files tests/test_stage3.py` では Ruff の2本、`--files src/lib.rs` では rustfmt が対象になる。
- [ ] 一時クローンで小さな FASTQ と 51,200,001 バイトのファイルを新規ステージし、大容量検査が後者だけを指摘する。
- [ ] 両フックを入れたクリーンな一時クローンで `git commit --allow-empty -m "configure prek hooks"` が拒否され、`HEAD` が変わらない。`chore: configure prek hooks` と `feat(cli)!: change the output format` は通る。PR の既存 CI が成功する。

## PR 2　ty の診断を解消して必須化

1. **診断を再現する。** `lint` グループに ty（事前検証は `0.0.112`）を追加し、`uv.lock` と開発環境を更新する。`uv run --no-sync ty check python/mango_chiapet tests` を標準ルールで実行する。
2. **基準時点の8件に対応する。** 下表を手掛かりにスタブと Python 側を修正する。スタブ追加後に同じコマンドを実行し、呼び出し元に現れる診断も解消する。Rust の公開シグネチャを今後変える場合は、同じ変更でスタブを更新する。
3. **全体が0件になったら `ty` フックを有効にする。** `pass_filenames: false` で手順1と同じコマンドを実行する。起動条件は `python/`・`tests/` 配下の `.py`・`.pyi`、ルートの `pyproject.toml`・`uv.lock` の変更。`files` は `^(?:(?:python/|tests/).*\.pyi?$|pyproject\.toml$|uv\.lock$)` とし、依存設定の変更だけでも起動できるようにする。

| 基準コミットでの診断 | 件数 | 対応 |
|---|---:|---|
| `cli.py`・`tests/test_install.py` の `_core` import | 2 | `python/mango_chiapet/_core.pyi` に Rust の引数名・型と戻り値を記す。`classify_and_trim_fastq` は整数4個、`build_and_deduplicate_bedpe` は整数5個のタプルを返す。旧名 `parse_fastq`・`build_bedpe` もそれぞれ別名として宣言する。[FASTQ 関数](../src/linkers.rs)・[BEDPE 関数](../src/bedpe.rs)・[別名の登録](../src/lib.rs) |
| `candidates.peak_overlaps` | 3 | `stdout=PIPE` を指定した2つのプロセスで `stdout` の型を絞り、パイプのクローズ順と終了コードの検査を保つ。 |
| `cli.merge_result_counts`・`cli.publish` | 2 | 集計行をキーと値にアンパックする。バックアップ先の親は実際のステージ済みファイルから取得し、削除対象を表す `None` と区別する。 |
| `run_log` 内の `showwarning` | 1 | 引数と戻り値を `warnings.showwarning` に合わせ、ログ記録後に元の関数へ転送する。 |

### PR 2 の完了条件

- [ ] パッケージとテスト全体の ty 診断が0件になり、`prek run --all-files` が成功する。
- [ ] `prek run ty --files` に `python/mango_chiapet/_core.pyi`、`pyproject.toml`、`uv.lock` を1つずつ渡す。いずれも全体を検査し、`README.md` だけならスキップする。
- [ ] 既存 CI で wheel からの拡張の import、旧名2つ、テスト一式が通る。[wheel の import テスト](../tests/test_install.py)
