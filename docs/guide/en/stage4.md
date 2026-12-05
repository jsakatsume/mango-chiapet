# Stage 4: Peak calling and merging

`stage4` calls peaks with MACS2, extends each peak on both sides, and merges regions that overlap or touch. Stage 5 counts PETs using these merged peaks.

## Example

After Stage 3, call peaks with the hg19 chromosome sizes.

```bash
mango-chiapet stage4 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

To use peaks you already have, follow [Continue to Stage 5 with existing peaks](#custom-peaks).

## Inputs and outputs

All the files below that start with `sample` are in `results/`.

| | Calling peaks with MACS2 | Using existing peaks with `--peakinput` |
|---|---|---|
| Inputs you specify | Chromosome sizes | Chromosome sizes and existing peaks |
| Inputs read automatically | `sample.rmdup.bedpe` from Stage 3 | None |
| Outputs | `sample.tagAlign`, called peaks `sample_peaks.narrowPeak`, merged peaks `sample_peaks.slopPeak` | Merged peaks `sample_peaks.slopPeak` |

In both cases, Stage 4 appends two lines to `sample.stats.txt`. `peaks` is the number of peaks called by MACS2 or given with `--peakinput`. `mergedpeaks` is the number of regions after extension and merging, minus those that overlap `--blacklist` regions. To continue from existing peaks to Stage 5, you also need `sample.rmdup.bedpe` for the same sample and a `sample.tagAlign` made from it. [Continue to Stage 5 with existing peaks](#custom-peaks)

## Arguments

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--bedtoolsgenome` | Required | Two tab-separated columns (chromosome name, length in bp) | Stops peak extension at chromosome ends. Use the same chromosome names and lengths as the Stage 2 reference. |
| <a id="peakinput"></a>`--peakinput` | Optional | BED or narrowPeak with peak names in column 4. Omitted by default | Starts extension and merging from the given coordinates. If omitted, peaks are called with MACS2. |
| `--peakslop` | Optional | Integer bp, default `500` | Extends each peak by this width on each side before merging. With `0`, peaks are merged at their original widths. |
| `--blacklist` | Optional | BED of excluded regions, omitted by default | After extension and merging, removes every peak that overlaps an excluded region. |
| `--bedtoolspath` | Optional | Executable name or path, default `NULL` | By default, `bedtools` on PATH does the extension, merging, and exclusion. |
| `--outdir` | Optional | Directory, default `.` | Where the Stage 3 outputs are read and the peaks and counts are written. |
| `--prefix` | Optional | File name prefix, default `mango` | Used in input and output names. Keep it the same as Stages 3 and 5. |

The following arguments apply when calling peaks with MACS2.

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--gsize` | Optional | Effective genome size (bp) or a MACS2 shorthand, default `hs` (human) | Used by MACS2 to estimate the background. Per-chromosome lengths go to `--bedtoolsgenome` above. |
| `--MACS_qvalue` | Optional | Number, default `0.05` | Q-value cutoff for MACS2 peak calling. The significance of interactions is set with `--FDR` in Stage 5. |
| `--MACS_shiftsize` | Optional | Fragment length (integer bp), default `NULL` | By default, MACS2 estimates the fragment length. A value fixes the length with `--nomodel --extsize`. |
| `--macs2path` | Optional | Executable name or path, default `NULL` | By default, `macs2` on PATH is used. |

<a id="custom-peaks"></a>

## Continue to Stage 5 with existing peaks

Run Stages 1–3, and prepare peaks on the same reference genome (BED or narrowPeak with a name in column 4). The example below extends `peaks.bed` by 500 bp on each side and merges the result. To merge at the original coordinates, add `--peakslop 0`. [The `--peakinput` argument](#peakinput)

```bash
mango-chiapet stage4 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes \
  --peakinput peaks.bed
```

Stage 5 also needs `results/sample.tagAlign` to count the depth of each peak. If you have already run the normal Stage 4 on this `sample.rmdup.bedpe`, you can use that tagAlign. Otherwise, create it the way the normal Stage 4 does: write one line for each mapped end, with its strand flipped.

```bash
awk -F '\t' 'BEGIN {OFS="\t"}
  $1 != "*" {print $1, $2, $3, $7, 0, ($9  == "-" ? "+" : "-")}
  $4 != "*" {print $4, $5, $6, $7, 0, ($10 == "-" ? "+" : "-")}
' results/sample.rmdup.bedpe > results/sample.tagAlign
```

Once the merged peaks, the tagAlign, and the deduplicated BEDPE are in place, run Stage 5.

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```
