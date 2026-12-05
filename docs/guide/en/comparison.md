# Comparison with legacy Mango

**Matching results.** We analyzed the full K562 RAD21 replicate 1 on hg19, excluding chrM and chrY in Stage 5. The coordinates, order, and supporting PET counts of all 25,486 candidate pairs matched, as did the 1,554 significant interactions, and the P and Q values agreed within tolerance.

**Intended changes.** The port runs each stage separately. Stage 2 now defaults to Phred+33; the old automatic detection of the quality encoding is available with `--quality-encoding legacy`.

**Bugs found in the legacy version.** With 600 contigs and a limit of 256 open files, the legacy Stage 3 exited normally but wrote only 502 of the 1,200 PETs left after duplicate removal. The port keeps all 1,200 PETs. When the first background model had no pairs to exclude, the legacy Stage 5 assigned to an empty table and stopped with `replacement has 1 row, data has 0`. The port goes on to complete the second fit and the scoring.

## Speed

![GM12878 RAD21, first 20 million uncompressed read pairs. The speed ratio, legacy elapsed time divided by port elapsed time, is 2.96, 0.89, 2.78, 1.03, and 1.20 for Stages 1 to 5, and 1.44 overall.](assets/speed.png)

We processed the same GM12878 RAD21 (SRR1514668) input three times with each version (2 × Xeon Gold 6134, local XFS, input in the page cache). The dashed line at 1× marks equal speed. Stages 1 and 3 were about 3 times faster, and Stage 2 (8 threads) was faster in the legacy version. The overall value is the median, over the three runs, of the legacy-to-port ratio of the summed Stage 1–5 times.

## Reproducing the verification

Use `f6be5b9` for the legacy version and `897ff58`, the port at the time of measurement. Prepare the inputs and references in the repository root. The steps below use the output of `fastq-dump` and pass the same uncompressed FASTQ files to both versions. [Preparing K562 and hg19](inputs.md) · [Legacy source](https://github.com/nakatolab/mango_multithreads_wang/tree/f6be5b96e83c2d447fe76d9b1bde18f72fcbe6c2) · [Port source](https://github.com/jsakatsume/mango-chiapet/tree/897ff585fc57a4cf64c5f40e5f4ecf2061953524)

```bash
# Verify the six hg19 index files used in the comparison
sed 's|  UCSC-hg19|  refs/hg19|' reference/ucsc-hg19-bowtie1.sha256 | sha256sum -c -

# To compare the results (K562)
for mate in 1 2; do
  gzip -dc "inputs/k562/SRR1514665_${mate}.fastq.gz" \
           "inputs/k562/SRR1514666_${mate}.fastq.gz" > "inputs/rep1_${mate}.fastq"
done
awk '$2 ~ /^inputs\//' reference/k562-rad21-rep1-full.sha256 | sha256sum -c -

# To measure speed (GM12878)
mkdir -p inputs/gm
prefetch --max-size u SRR1514668
fastq-dump --split-files -X 20000000 --outdir inputs/gm SRR1514668
```

With Docker (Buildx) and uv installed, the command below opens a shell that can run both versions. Reproducing the bugs uses bundled synthetic inputs, so you can start there. [Environment script](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/reference-shell.sh)

```bash
bash docs/guide/scripts/reference-shell.sh
```

In the shell, run the commands for what you want to check. Give a new output directory name for each check. In an environment where the legacy R package and the port's CLI are already installed, you can run these commands by setting `MANGO_DRIVER` to the absolute path of the legacy `mango_SRA.R`.

```bash
scripts=docs/guide/scripts
bash "$scripts/run-comparison.sh" k562 inputs/rep1_{1,2}.fastq refs/hg19 refs/hg19.sizes k562-check
bash "$scripts/reproduce-errors.sh" error-check
bash "$scripts/run-comparison.sh" benchmark inputs/gm/SRR1514668_{1,2}.fastq refs/hg19 refs/hg19.sizes gm-bench
python "$scripts/speed.py" gm-bench/speed.png --times gm-bench/times.tsv
```

- **The K562 comparison** requires the pair coordinates and PET counts to match exactly, and the P and Q values to agree within a relative error of `1e-8` (when the legacy value is positive and below `1e-12`, the difference of their base-10 logarithms must be at most `1e-8`). It also selects `Q < 0.05` and `PETs >= 2` again from the full candidate tables of both versions and checks the result against the significant interaction tables. [Run script](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/run-comparison.sh) · [Comparison script](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/compare-k562.py)
- **The bug reproductions** run on small synthetic inputs. For Stage 3, they check the exit status of each version and the number of PETs kept; for Stage 5, the legacy error and the port's output of all 47 pairs. [Reproduction script](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/reproduce-errors.sh)
- **The speed measurement** runs legacy → port, port → legacy, and legacy → port in series and saves the elapsed seconds of each run and stage to `times.tsv`. When plotting, `--times` draws from the new measurements; without it, the plot uses the recorded medians behind the published figure. [Plotting script](https://github.com/jsakatsume/mango-chiapet/blob/main/docs/guide/scripts/speed.py)
