# 出力を読む・解析を再開する

## ピーク対と PET

Stage 5 の `results/sample.interactions.fdr.mango` は既定でヘッダーなしのタブ区切り8列です。1行が有意なピーク対で、支持 PET 数が2以上、BH 補正後の Q 値が 0.05 未満の対が入ります。[有意判定の引数](stage5.md#fdr)

| 列 | 内容 |
|---|---|
| 1〜3 | ピーク1の染色体・開始・終了（BED 座標、0始まり・終了位置を含まない） |
| 4〜6 | ピーク2の染色体・開始・終了（同じ座標系） |
| 7 | 両ピークを結ぶ PET 数 |
| 8 | Q 値 |

**個々の PET を見るには**、Stage 3 の `results/sample.rmdup.bedpe` を開きます。1行が PCR 重複を除いた1 PET です。1〜6列は両端の座標、7列目はリード名、8列目は `.`、9・10列目は各端の鎖です。[Stage 3 の出力](stage3.md)

```bash
head -n 5 results/sample.rmdup.bedpe
```

MACS2 で検出したピークは `sample_peaks.narrowPeak`、Stage 5 が使った拡張・統合後の区間は `sample_peaks.slopPeak` にあります。[Stage 4 の出力](stage4.md)

全候補対を保存するには Stage 5 に `--reportallpairs TRUE` を追加します。`--verboseoutput TRUE` を併用すると、P 値・Q 値などを列名付きで読めます。

自己ライゲーションの距離閾値や候補表、背景モデルの当てはめと予測値は、補助コマンドに Stage 5 と同じ入力を渡すと確認できます。[stage5-preprocess の実行例](stage5.md#stage5-preprocess) · [stage5-model の実行例](stage5.md#stage5-model)

## 件数とログ

`sample.stats.txt` には PET、ピーク、候補対、有意対の件数が入ります。`sample.mango.log` は1行1件の JSON で、各 Stage の実行引数と外部ツールの版が残ります。`event` が `end` の行で成否と所要時間、失敗時は `error` で原因を確認できます。

## 途中から再開する

同じ `--outdir results --prefix sample` と参照を指定します。変更した Stage から後続を順に実行してください。

| 再開する Stage | 必要なファイル |
|---|---|
| [Stage 2](stage2.md) | `sample_{1,2}.same.fastq`、Bowtie 1 インデックス |
| [Stage 3](stage3.md) | `sample_{1,2}.same.sam` |
| [Stage 4](stage4.md) | `sample.rmdup.bedpe`、染色体長。既存ピークを使う場合はピークファイルと染色体長。 |
| [Stage 5](stage5.md) | `sample.rmdup.bedpe`、`sample.tagAlign`、`sample_peaks.slopPeak`、染色体長 |

Stage 6 で中間ファイルを圧縮した場合は、再開に必要なファイルを展開します。たとえば Stage 5 の再実行は次の2コマンドです。[Stage 6 の圧縮対象一覧](stage6.md)

```bash
gzip -dk results/sample.tagAlign.gz
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```
