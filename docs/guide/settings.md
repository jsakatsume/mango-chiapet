# 解析条件を変える

入力に合わせて、該当する Stage のコマンドに次のオプションを追加します。各 Stage の引数は `mango-chiapet stage1 --help` のように確認できます。

| Stage | 処理 | よく変える条件 |
|---|---|---|
| 1 | リンカーを分類し、両端をトリミング | `--linkerA`・`--linkerB` にリード中で検索する配列を渡します。既定は `GTTGGATAAG` と `GTTGGAATGT`、トリミング後の長さは両端とも15〜25 bp です。下限・上限は `--minlength`・`--maxlength` で指定します。 |
| 2 | same に分類された両端を Bowtie 1 で別々にマッピング | 既定は短鎖向けの完全一致・1スレッドです。`--threads 8` は Bowtie と GNU sort に適用されます。品質形式の既定は Phred+33。入力に合わせて `--quality-encoding phred64` または `solexa` を選べます。 |
| 3 | SAM のリード名で両端を照合し、PCR 重複を除去 | 距離分布図には先頭100万 PET を使います。`--npets4dist -1` で全件を使います。 |
| 4 | MACS2 でピークを検出し、拡張・統合 | ヒトの既定は `--gsize hs`、MACS2 の Q 値は 0.05、ピークの拡張幅は左右各500 bp です。既存ピークの使用例は下記を参照してください。 |
| 5 | 同一染色体の候補ピーク対を検定 | 既定では染色体長ファイルから名前に `_` を含む配列を除きます。追加の除外は例として `--chromexclude chrM,chrY`、有意判定の変更は `--FDR 0.01` や `--minPETS 3` で指定します。 |

## 既存のピークを使う

第4列にピーク名のある BED または narrowPeak を渡します。拡張・統合後に blacklist と重なる区間を除く場合は `--blacklist blacklist.bed` を追加します。

```bash
mango-chiapet stage4 --outdir results --prefix sample \
  --bedtoolsgenome refs/hg19.sizes --peakinput peaks.bed
```

この経路で生成するのは統合ピークと集計です。続けて Stage 5 を実行する場合は、同じ試料・参照に対応する `results/sample.tagAlign` も用意してください。
