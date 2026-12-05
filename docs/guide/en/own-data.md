# Analyze your own data

This page takes you from your own paired FASTQ files to significant interactions. Complete [Installation](install.md) first, then follow the sections in order.

## What you need

- **Paired FASTQ files**: R1 and R2 must be in the same order, contain the same number of reads, and have matching read names. Both gzipped (`.gz`) and uncompressed files work. To combine several runs of the same sample, use [Stage 1's `--fastqdir`](stage1.md).
- **A Bowtie 1 index**: Bowtie 2 indexes do not work.
- **A chromosome sizes file**: two tab-separated columns, chromosome name and length (bp), made from the same reference as the index.

If you do not have the index and chromosome sizes, create them from the reference genome FASTA as follows. Replace `genome.fa` with your FASTA.

```bash
mkdir -p refs
bowtie-build --threads 4 genome.fa refs/genome
bowtie-inspect -s refs/genome |
  awk -F '\t' '$1 ~ /^Sequence-[0-9]+$/ {print $2 "\t" $3}' > refs/genome.sizes
```

<a id="library"></a>

## Check your linker design

The Stage 1 and Stage 2 settings depend on the type of linker used to build the library. Check how your library was made and choose a row of the table below. If your linker sequence differs from the table, pass your sequence to `--linkerA` and `--linkerB`.

| Linker design | Arguments to add to Stage 1 | Arguments to add to Stage 2 | Tested on |
|---|---|---|---|
| Two half-linkers (A and B) | None (defaults) | None (defaults) | K562 RAD21 (GSM1436264) |
| Bridge linker | `--linkerA CGCGATATCTTATCTGACT --singlelinker TRUE --keepempty TRUE --maxlength 1000` | `--shortreads FALSE` | ENCSR404FPI replicate 1 |

With a bridge linker, R1 and R2 read the linker in opposite orientations. These settings therefore search for the forward sequence only and also keep pairs in which the linker was found on one end only. The end without a linker is kept at full length, so the maximum length is raised, and Stage 2 uses alignment settings for long reads. [Stage 1 arguments](stage1.md#linkers) · [Stage 2 arguments](stage2.md)

With these settings, the first 10 million pairs of ENCSR404FPI replicate 1 (hg38, 151 bp) gave 4,547,876 `same PETs` (45.5%), 2,587,349 PETs after duplicate removal, 10,915 merged peaks, and 291 significant interactions.

<a id="trial"></a>

## Test the first million pairs

Before running the full data, run Stage 1 alone on the first million pairs to check that the linker settings fit. For a bridge linker, add the Stage 1 arguments from the table above to the `stage1` line.

```bash
mkdir -p trial
for mate in 1 2; do
  gzip -dc "R${mate}.fastq.gz" | head -n 4000000 > "trial/R${mate}.fastq"
done
mango-chiapet stage1 --fastq1 trial/R1.fastq --fastq2 trial/R2.fastq --outdir trial --prefix trial
```

Stage 1 prints the counts when it finishes and saves them to `trial/trial.stats.txt`. Divide `same PETs` by `total PETs` and compare the result with the measured values below. A value near 0 means that the linker design or sequence does not match.

| Data and settings | Fraction of `same PETs` |
|---|---:|
| K562 RAD21, defaults | 84.1% |
| ENCSR404FPI replicate 1, bridge-linker settings | 45.7% |
| ENCSR404FPI replicate 1, defaults (wrong design) | 0% (all pairs are `ambigious PETs`) |

<a id="commands"></a>

## Run the five commands

Once the settings are fixed, run Stages 1–5 on the full data in order.

```bash
mango-chiapet stage1 --fastq1 R1.fastq.gz --fastq2 R2.fastq.gz --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/genome --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/genome.sizes --outdir results --prefix sample
```

| Item | Example value | What to specify |
|---|---|---|
| `--fastq1`, `--fastq2` | `R1.fastq.gz`, `R2.fastq.gz` | Your FASTQ files |
| `--bowtieref` | `refs/genome` | Common prefix of the Bowtie 1 index (the part before `.1.ebwt` and so on) |
| `--bedtoolsgenome` | `refs/genome.sizes` | Chromosome sizes made from the same reference as the index |
| `--outdir`, `--prefix` | `results`, `sample` | Any values. Stage 2 and later stages find the previous outputs from these two, so keep them the same in all five commands |
| Arguments that depend on the linker design | ― | Add the arguments from [the table above](#library) to Stages 1 and 2 |
| Arguments that depend on the species | ― | For non-human data, add `--gsize` to Stage 4 (`mm` for mouse, `ce` for *C. elegans*, `dm` for *Drosophila*, otherwise the effective genome size in bp) |

Passing `--threads` to Stage 2 increases the number of threads for Bowtie and sorting.

## Check the results

Check the results in the same way as for K562: `sample.mango.log` shows whether each stage succeeded, and `sample.stats.txt` shows the counts. ["Check the results" in Try it on K562](inputs.md#check)

<a id="troubleshooting"></a>

## Troubleshooting

| Symptom | What to check |
|---|---|
| Very few `same PETs` | The linker design and linker settings. [Check your linker design](#library) · [Test the first million pairs](#trial) |
| MACS2 fails in Stage 4, or Stage 4 stops with `MACS2 called no peaks` | Stage 1 `same PETs` and Stage 3 `nonduplicate PETs`. With too few PETs, no peaks can be called. |
| `significant interactions` is 0 | There may be too few PETs. Compare Stage 3 `nonduplicate PETs`: the full K562 data had about 9.42 million PETs and gave 1,554 interactions; the bridge-linker example above had about 2.59 million PETs and gave 291. |
