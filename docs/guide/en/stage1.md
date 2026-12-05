# Stage 1: Linker classification and trimming

`stage1` searches both reads of each pair for linker sequences and keeps the part before the first match. PETs with the same linker on both ends are classified as `same`, and PETs with different linkers as `chim`. Only `same` pairs go on to Stage 2.

## Example

If your sample is a single pair of files, give R1 and R2 explicitly. The file names are up to you.

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
```

If the same sample was sequenced in several runs, give the directory that holds the pairs. [Preparing the K562 RAD21 inputs](inputs.md)

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
```

## Inputs and outputs

Provide R1 and R2 FASTQ files in the same order, with the same number of reads and matching read names. Outputs are written to `results/`.

| Output | Contents |
|---|---|
| `sample_1.same.fastq`, `sample_2.same.fastq` | Pairs classified as `same` whose ends both meet the length limits. |
| `sample_1.chim.fastq`, `sample_2.chim.fastq` | Pairs classified as `chim` whose ends both meet the length limits. |
| `sample.stats.txt` | The total number of pairs and the count for each class (table below). |

Stage 1 writes the four lines below to `sample.stats.txt`. All counts are taken before the length filter. Stage 1 also prints the same lines when it finishes.

| Line | Meaning |
|---|---|
| `total PETs` | All input pairs. |
| `same PETs` | Pairs with the same linker found on both ends. With `--keepempty TRUE`, also pairs in which one type of linker was found on one end only. |
| `chimeric PETs` | Pairs with different linkers on the two ends. |
| `ambigious PETs` | All other pairs, such as pairs with an end where no linker was found, or with both A and B found in one read. |

## Arguments

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--fastq1` | Required for one pair | R1 FASTQ (uncompressed or `.gz`) | Give together with `--fastq2`. |
| `--fastq2` | Required with `--fastq1` | R2 FASTQ (uncompressed or `.gz`) | The mate of R1. |
| `--fastqdir` | Required for a directory | Directory holding paired FASTQ files | Use instead of giving R1 and R2. If all pairs directly under it are named either `*_1.fastq.gz` and `*_2.fastq.gz`, or `*_R1.fastq.gz` and `*_R2.fastq.gz`, they are read in run-name order. |
| <a id="linkers"></a>`--linkerA` | Optional | Sequence, default `GTTGGATAAG` | Linker A, searched for as an exact match within each read. The default is for libraries built with two half-linkers. For bridge linkers and other designs, see [linker design](own-data.md#library). |
| `--linkerB` | Optional | Sequence, default `GTTGGAATGT` | The second linker. |
| `--singlelinker` | Optional | `TRUE` / `FALSE`, default `FALSE` | With `TRUE`, searches for A only. |
| `--keepempty` | Optional | `TRUE` / `FALSE`, default `FALSE` | With `TRUE`, pairs in which one type of linker was found on one end only are also counted as `same`. The end without a linker is checked for length at full length. |
| `--minlength` | Optional | Integer bp, default `15` | Minimum length of each end after trimming, inclusive. |
| `--maxlength` | Optional | Integer bp, default `25` | Maximum length of each end, inclusive. A pair with either end out of range is not written. Specify `0 ≤ minlength ≤ maxlength`. |
| `--outdir` | Optional | Directory, default `.` | Where the FASTQ files and counts are written. |
| `--prefix` | Optional | File name prefix, default `mango` | Used in output names. Pass the same value to Stage 2. |
