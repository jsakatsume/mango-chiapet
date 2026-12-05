# 目的別の設定例

以下では Quick start と同じ `results/` と接頭辞 `sample` を使います。途中で条件を変えたら、その Stage から後続を順に実行します。

## ライブラリに合わせてリンカーを変える

次は2種類のリンカーを指定し、トリミング後の両端が15〜151 bp のペアを残す例です。ファイル名と配列は手元のライブラリに合わせてください。[Stage 1 のリンカーと長さの引数](stage1.md#linkers)

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample \
  --linkerA CGCGATATCTTATCTGACT --linkerB AGTCAGATAAGATATCGCG --maxlength 151
```

<a id="custom-peaks"></a>

## 自分のピークで有意なピーク対を求める

Stage 3 まで実行し、同じ参照ゲノム上のピーク（第4列に名前のある BED または narrowPeak）を用意します。次の例は `peaks.bed` を左右各500 bp 拡張して統合します。元の座標のまま統合するには `--peakslop 0` を追加します。[Stage 4 の入力と拡張幅](stage4.md#peakinput)

```bash
mango-chiapet stage4 --outdir results --prefix sample \
  --bedtoolsgenome refs/hg19.sizes --peakinput peaks.bed
```

Stage 5 にはピークの深さを数えるための `results/sample.tagAlign` も必要です。今回の `sample.rmdup.bedpe` を使って通常の Stage 4 をすでに実行した場合は、その tagAlign を使えます。初めて作る場合は、通常の Stage 4 と同じように、マップした各端を1行ずつ出力し、鎖を反転します。

```bash
awk -F '\t' 'BEGIN {OFS="\t"}
  $1 != "*" {print $1, $2, $3, $7, 0, ($9  == "-" ? "+" : "-")}
  $4 != "*" {print $4, $5, $6, $7, 0, ($10 == "-" ? "+" : "-")}
' results/sample.rmdup.bedpe > results/sample.tagAlign
```

統合ピーク、tagAlign、重複除去後の BEDPE がそろったら実行します。

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

## Q 値が 0.01 未満のピーク対を得る

Stage 5 の有意判定を `--FDR 0.01` にします。支持 PET 数は既定の2以上で、条件に合う対が `results/sample.interactions.fdr.mango` に入ります。支持数も3以上にする場合は `--minPETS 3` を追加します。[Stage 5 の有意判定の引数](stage5.md#fdr)

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes \
  --FDR 0.01
```
