# Mango ChIA-PET

ChIA-PET 解析ツール Mango の Python・Rust 移植版です。現在のコードベースは CLI のヘルプと Rust 拡張モジュールの読み込みに対応します。解析ステージの移植順と旧版の検証結果は[移植計画](docs/porting-plan.md)にまとめています。

## 開発環境

対象は Linux x86_64 と CPython 3.12 です。uv、rustup、C リンカーを用意し、プロジェクトのルートで実行します。Rust の版は `rust-toolchain.toml`、Python と Rust の依存は `uv.lock` と `Cargo.lock` で固定しています。

```sh
uv sync --locked --python 3.12
uv run --locked mango-chiapet --help
uv run --locked python -I -m unittest discover -v -s tests
```

## wheel のビルド

```sh
uv build --wheel --python 3.12
```

wheel は `dist/` に生成されます。CI は別の仮想環境にこの wheel をインストールし、CLI と Rust 拡張を確認します。

旧版との比較には[参照環境と検証手順](reference/README.md)を使います。
