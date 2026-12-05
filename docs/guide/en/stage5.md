# Stage 5: Detecting significant interactions

`stage5` counts the PETs that connect pairs of peaks on the same chromosome and tests each pair against a background model that accounts for the distance between the peaks and the read depth of each peak. Usually, this one command after Stage 4 gives you the significant interactions.

## Example

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

To report only pairs with a Q value below 0.01, add `--FDR 0.01`. To also raise the minimum number of supporting PETs (default 2), add, for example, `--minPETS 3` as well. [Significance arguments](#fdr)

```bash
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes --FDR 0.01
```

## Inputs and outputs

The only input you specify is the chromosome sizes file. The example above reads the three files below from `results/` automatically. The two helper commands use the same inputs.

| File | Used for |
|---|---|
| `sample.rmdup.bedpe` (Stage 3) | Counting the PETs that support each pair of peaks, treating each line as an independent PET. |
| `sample.tagAlign` (normal Stage 4) | Counting the reads that overlap each peak (depth). If you used existing peaks, prepare one for the same sample. |
| `sample_peaks.slopPeak` (Stage 4) | Coordinates and names of the extended and merged peaks. |

**Significant interactions are written to `results/sample.interactions.fdr.mango`.** By default the file has eight columns and no header; the last two columns of each line are the number of supporting PETs and the Q value. Counts go to `sample.stats.txt` and peak depths to `sample_peaks.slopPeak.depth`. The counts and plot used to estimate the self-ligation cutoff go to `sample.distance.txt` and `sample.distance.pdf`, and plots of the background model, when it can be fitted, go to `sample.models.pdf`.

<a id="pairs"></a>

By default, the significant interaction table is tab-separated with eight columns and no header. Each line is one interaction, a pair of peaks connected by PETs, with at least `--minPETS` supporting PETs and a Q value below `--FDR`. With `--verboseoutput TRUE`, the table has 18 columns and a header, including P values and model predictions.

| Column | Contents |
|---|---|
| 1–3 | Chromosome, start, and end of peak 1 (BED coordinates: 0-based, end exclusive) |
| 4–6 | Chromosome, start, and end of peak 2 (same coordinates) |
| 7 | Number of PETs connecting the two peaks |
| 8 | Q value |

Stage 5 appends the two lines below to `sample.stats.txt`.

| Line | Meaning |
|---|---|
| `putative interactions` | Number of candidate pairs tested: pairs of peaks on the same chromosome whose center-to-center distance is above the self-ligation cutoff and below `--maxinteractingdist`, with at least one supporting PET. |
| `significant interactions` | Number of significant interactions. The number of lines in `sample.interactions.fdr.mango`. |

## Arguments

### Inputs and candidate selection

The arguments in this table are shared by `stage5`, `stage5-preprocess`, and `stage5-model`.

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--bedtoolsgenome` | Required | Two tab-separated columns (chromosome name, length in bp) | The chromosomes to analyze and the boundaries for extending reads. Use the same reference as Stage 4. |
| `--outdir` | Optional | Directory, default `.` | Where the three files above are read and the results are written. |
| `--prefix` | Optional | File name prefix, default `mango` | Used in input and output names. Keep it the same as Stages 3 and 4. |
| `--bedtoolspath` | Optional | Executable name or path, default `NULL` | By default, `bedtools` on PATH extends the reads and computes their overlaps with peaks. |
| `--extendreads` | Optional | Integer bp, default `120` | Extends each read by this length along its strand to find the peaks it overlaps. |
| `--distcutrangemin` | Optional | Lower bound in bp, default `1000` | Lower bound of the PET distances counted to estimate the self-ligation cutoff. Must be greater than 0. PETs exactly at the bound are excluded. |
| `--distcutrangemax` | Optional | Upper bound in bp, default `100000` | Upper bound of the same count. Must be greater than `--distcutrangemin`. PETs exactly at the bound are excluded. |
| `--biascut` | Optional | Ratio, default `0.05` | With S the number of same-strand PETs and D the number of opposite-strand PETs, the first distance bin where `(D−S)/(D+S)` falls below this value becomes the self-ligation cutoff. |
| `--maxinteractingdist` | Optional | Distance in bp, default `1000000` | Upper limit on the distance between peak centers. Candidates are pairs farther apart than the estimated self-ligation cutoff and closer than this limit. |
| `--chrominclude` | Optional | Comma-separated chromosome names, default `NULL` | Chromosomes used for candidate pairs and the background. If omitted, the chromosomes in the sizes file whose names do not contain `_` are used. |
| `--chromexclude` | Optional | Comma-separated chromosome names, default `NULL` | Further removes chromosomes from the selection, for example `chrM,chrY`. |

### Background model

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--numofbins` | Optional | Integer, default `50` | Number of bins for the distance and depth models in `stage5` and `stage5-model`. Reduced to the number of candidate pairs when there are fewer. Fitting needs at least 4 bins, 4 pairs, and 4 distinct peak distances. |

### Multiple testing and significance

The following arguments and output options are used by `stage5`.

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--MHT` | Optional | `all` (default) or `found` | Number of tests used for multiple-testing correction. `all` counts every peak pair that has depth values and meets the distance conditions; `found` counts the candidate pairs with observed supporting PETs. |
| `--corrMethod` | Optional | `BH` (default), `fdr`, `BY`, `bonferroni`, `holm`, `hochberg`, `hommel`, `none` | Multiple-testing correction for the P values. `fdr` is the same as BH. `none` uses the uncorrected P values. |
| <a id="fdr"></a>`--FDR` | Optional | Number, default `0.05` | Upper limit on the Q value of significant interactions. Pairs **below** this value are reported. |
| `--minPETS` | Optional | Number of supporting PETs, default `2` | Minimum support for a significant interaction. Pairs with **at least** this many are reported. |

### Output options

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--reportallpairs` | Optional | `TRUE` / `FALSE`, default `FALSE` | With `TRUE`, also saves all tested candidates to `sample.interactions.all.mango`. Rerunning with `FALSE` and the same prefix deletes the earlier table of all candidates on success. |
| `--verboseoutput` | Optional | `TRUE` / `FALSE`, default `FALSE` | With `TRUE`, the interaction table has 18 columns and a header, including P values, Q values, and model predictions. |

## stage5-preprocess

Use this command to check the self-ligation cutoff or the number of supporting PETs for each peak pair before testing. It accepts the arguments under "Inputs and candidate selection" above.

```bash
mango-chiapet stage5-preprocess --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

In addition to the peak depths and the distance counts and plot, it saves `results/sample.candidates.tsv` and stops once the candidates are built. The cutoff is printed as `self-ligation cutoff` on standard output, and the support for each pair is in the `PETs` column of the table.

## stage5-model

Use this command to examine how well the background model fits. It accepts the arguments under "Inputs and candidate selection" and `--numofbins`. Both helper commands can run directly on the Stage 3 and Stage 4 files.

```bash
mango-chiapet stage5-model --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

It runs from building the candidates through the two rounds of model fitting. In addition to the `stage5-preprocess` outputs, it saves to `results/` the distance and depth model tables (`sample.*_model.1.text`, `sample.*_model.2.text`), the diagnostic plot `sample.models.pdf`, and the predicted values for each candidate pair, `sample.model-predictions.tsv`.
