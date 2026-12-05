# Try it on K562

This page analyzes biological replicate 1 of K562 RAD21 from the original paper (library ENCLB555ABA, about 254 million read pairs) with the default settings to confirm that everything works. The steps are the same as the README Quick start. Run everything below in Bash from the repository root. [GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1436264) · [ENCODE experiment](https://www.encodeproject.org/experiments/ENCSR000FDB/)

## K562 RAD21 paired FASTQ files

| Technical replicate | SRA run | Read pairs |
|---|---|---:|
| 1 | SRR1514665 | 115,140,018 |
| 2 | SRR1514666 | 138,473,050 |

Download these two runs with SRA Toolkit and split each into R1 and R2. Decompressed, the FASTQ files alone come to about 145 GB. Also leave space for the SRA files, the index, and the SAM and temporary files created during the analysis. [SRA Toolkit download instructions](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)

```bash
(
  set -e
  mkdir -p inputs/k562
  for run in SRR1514665 SRR1514666; do
    prefetch --max-size u "$run"
    fastq-dump --split-files --gzip --outdir inputs/k562 "$run"
  done
)
```

The inputs are ready when `inputs/k562` holds four files: `_1.fastq.gz` and `_2.fastq.gz` for each run. Stage 1's `--fastqdir` pairs the two ends in run-name order. Keep only these four replicate 1 files in this directory.

## hg19 reference

The analysis and the comparison use 25 sequences: chr1–22, chrX, chrY, and chrM. The commands below concatenate the UCSC per-chromosome FASTA files in this order and build a Bowtie 1 index. If you already have an index with the same sequences, you only need the final `bowtie-inspect` step to extract the chromosome sizes. [UCSC hg19 FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/)

```bash
(
  set -eo pipefail
  mkdir -p refs
  for chrom in {1..22} X Y M; do
    curl -fsSL --retry 3 "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr${chrom}.fa.gz" | gzip -dc
  done > refs/hg19.fa
  bowtie-build --threads 4 refs/hg19.fa refs/hg19
  bowtie-inspect -s refs/hg19 |
    awk -F '\t' '$1 ~ /^Sequence-[0-9]+$/ {print $2 "\t" $3}' > refs/hg19.sizes
  test "$(wc -l < refs/hg19.sizes)" -eq 25
)
```

## Run Stages 1–5

With the inputs in place, run the following five commands in order. Stage 2 and later stages find the previous stage's results from the output directory and file prefix, so use the same `--outdir results --prefix sample` in all five commands.

```bash
mango-chiapet stage1 --fastqdir inputs/k562 --outdir results --prefix sample
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
mango-chiapet stage3 --outdir results --prefix sample
mango-chiapet stage4 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
mango-chiapet stage5 --bedtoolsgenome refs/hg19.sizes --outdir results --prefix sample
```

Significant interactions are written to `results/sample.interactions.fdr.mango`.

<a id="check"></a>

## Check the results

Each stage records its outcome in `results/sample.mango.log`, one JSON object per line. Check that the lines whose `event` is `end` have the `status` `success`. These lines also hold the elapsed time. On a failed line, `operation` names the step that stopped and `error` gives the cause. The log also records the arguments of each stage and the versions of the external tools.

```bash
grep '"event": "end"' results/sample.mango.log
```

Counts are collected in `results/sample.stats.txt`. These five commands give the values below. Each line is explained on the page of the stage that writes it.

| Line in `sample.stats.txt` | K562 value | What it shows |
|---|---:|---|
| [Stage 1](stage1.md) `same PETs` ÷ `total PETs` | 194,737,154 ÷ 253,613,068 (76.8%) | Fraction of pairs with the same linker found on both ends |
| [Stage 3](stage3.md) `nonduplicate PETs` ÷ `aligned PETs` | 9,424,280 ÷ 61,316,670 (15.4%) | Fraction of PETs left after removing PCR duplicates |
| [Stage 4](stage4.md) `peaks`, `mergedpeaks` | 34,957, 32,564 | Number of called peaks, and of regions after extension and merging |
| [Stage 5](stage5.md) `putative interactions`, `significant interactions` | 25,487, 1,554 | Number of candidate pairs tested, and of significant interactions |

The significant interaction table begins as follows. For its columns, see [Stage 5 output](stage5.md#pairs); for how to read individual PETs, see [Stage 3 output](stage3.md#bedpe).

```console
$ head -n 3 results/sample.interactions.fdr.mango
chr1	40166904	40168394	chr1	40185260	40186537	7	0.0425300833981763
chr1	40384772	40386103	chr1	40438675	40440063	9	4.94310848383443e-05
chr1	41313792	41315129	chr1	41417580	41419109	10	0.000287186805192351
```

To switch to your own data, go to [Analyze your own data](own-data.md). [Inputs and outputs of each stage](index.md)
