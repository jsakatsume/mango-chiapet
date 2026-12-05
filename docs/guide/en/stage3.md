# Stage 3: PET pairing and duplicate removal

`stage3` matches the two SAM files by read name and writes a BEDPE file with one PET per line. PETs whose two ends have the same chromosomes and start positions are treated as PCR duplicates, and only the first one is kept.

## Example

```bash
mango-chiapet stage3 --outdir results --prefix sample
```

## Inputs and outputs

The input paths follow from the same `--outdir` and `--prefix` as Stage 2. The example above reads `results/sample_1.same.sam` and `results/sample_2.same.sam`. Read names must be unique within each SAM file (a trailing `/1`, `/2`, or similar is removed before matching).

| Files created in `results/` | Contents |
|---|---|
| `sample.bedpe` | PETs that were matched and have at least one mapped end, including duplicates. |
| `sample.rmdup.bedpe` | **Individual PETs after duplicate removal.** The 10-column BEDPE read by Stages 4 and 5. |
| `sample.PET.distances.pdf` | Distribution of the distance between the start positions of the two ends. Written when at least two positive distances are counted. |
| `sample.stats.txt` | PET counts (table below). |

<a id="bedpe"></a>

`sample.rmdup.bedpe` has one PET per line. Columns 1–6 are the coordinates of the two ends (chromosome, start, end), column 7 is the read name, column 8 is `.`, and columns 9 and 10 are the strands of the two ends. An unmapped end has `*` as its chromosome name.

```bash
head -n 5 results/sample.rmdup.bedpe
```

Stage 3 appends the five lines below to `sample.stats.txt`.

| Line | Meaning |
|---|---|
| `aligned PETs` | Number of PETs that were matched and have at least one mapped end. The number of lines in `sample.bedpe`. |
| `duplicate PETs` | Number of PETs removed as PCR duplicates. |
| `nonduplicate PETs` | Number of PETs after duplicate removal. The number of lines in `sample.rmdup.bedpe`. |
| `intrachromosomal PETs` | Deduplicated PETs whose two ends are on the same chromosome. |
| `interchromosomal PETs` | Deduplicated PETs whose two ends have different chromosome names, including PETs with an unmapped end (`*`). |

## Arguments

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--npets4dist` | Optional | Integer ≥ 0 or `-1`, default `1000000` | Number of deduplicated PETs, counted from the top, used for the distance plot. `-1` uses all of them and `0` skips the plot. The BEDPE always includes every PET, whatever the value. |
| `--outdir` | Optional | Directory, default `.` | Where the Stage 2 SAM files are read and the BEDPE files and counts are written. |
| `--prefix` | Optional | File name prefix, default `mango` | Used in input and output names. Keep it the same as Stage 2. |
