# 出力を読む・解析を再開する

## ピーク対と PET

`results/sample.interactions.fdr.mango` はヘッダーなしのタブ区切り8列で、1行が有意なピーク対です。既定では支持 PET 数が2以上、BH 補正後の Q 値が 0.05 未満の対が入ります。

| 列 | 内容 |
|---|---|
| 1〜3 | ピーク1の染色体・開始・終了（BED 座標、0始まり・終了位置を含まない） |
| 4〜6 | ピーク2の染色体・開始・終了（同じ座標系） |
| 7 | 両ピークを結ぶ PET 数 |
| 8 | Q 値 |

個々のリード対を見るには Stage 3 の `sample.rmdup.bedpe` を開きます。1行は PCR 重複を除いた1 PET です。ピークの位置は `sample_peaks.narrowPeak`、Stage 5 が使った拡張・統合後の区間は `sample_peaks.slopPeak` にあります。

全候補対を保存するには Stage 5 に `--reportallpairs TRUE` を追加します。`--verboseoutput TRUE` を併用すると、P 値・Q 値などを列名付きで読めます。

自己ライゲーションの距離閾値や候補表を調べるには `stage5-preprocess`、背景モデルの当てはめと予測値を調べるには `stage5-model` に、Stage 5 と同じ入力を渡します。

## 件数とログ

`sample.stats.txt` には PET、ピーク、候補対、有意対の件数が入ります。`sample.mango.log` は1行1件の JSON で、各 Stage の実行引数と外部ツールの版が残ります。`event` が `end` の行で成否と所要時間、失敗時は `error` で原因を確認できます。

## 途中から再開する

同じ `--outdir results --prefix sample` と参照を指定します。変更した Stage から後続を順に実行してください。

| 再開する Stage | 必要なファイル |
|---|---|
| 2 | `sample_{1,2}.same.fastq`、Bowtie 1 インデックス |
| 3 | `sample_{1,2}.same.sam` |
| 4 | `sample.rmdup.bedpe`、染色体長 |
| 5 | `sample.rmdup.bedpe`、`sample.tagAlign`、`sample_peaks.slopPeak`、染色体長 |

Stage 6 は任意です。`mango-chiapet stage6 --outdir results --prefix sample` で、中間 FASTQ・SAM、重複除去前の BEDPE、tagAlign を gzip 圧縮します。圧縮後は再開に必要なファイルを展開します。たとえば Stage 5 の再実行は次の2コマンドです。

```bash
gzip -dk results/sample.tagAlign.gz
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```
