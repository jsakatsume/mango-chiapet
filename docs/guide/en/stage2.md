# Stage 2: Mapping with Bowtie 1

`stage2` maps the `same` reads from Stage 1 with Bowtie 1, R1 and R2 separately, and removes reads that map to more than one location.

## Example

```bash
mango-chiapet stage2 --bowtieref refs/hg19 --outdir results --prefix sample
```

For a job with 16 CPUs allocated, add `--threads 16` to the command above. On the first 20 million GM12878 RAD21 read pairs, Stage 2 took a median of 348 s with one thread, 67 s with eight, and 38 s with 16 (three runs each on 16 physical cores). Both mates' SAM files were byte-identical across all runs.

## Inputs and outputs

Pass the common prefix of the Bowtie 1 index to `--bowtieref`. For example, if the files are `refs/hg19.1.ebwt`, `refs/hg19.2.ebwt`, and so on, the value is `refs/hg19`. [Preparing an index](own-data.md)

The example above reads `results/sample_1.same.fastq` and `results/sample_2.same.fastq`, written by Stage 1. The sorted, headerless `results/sample_1.same.sam` and `results/sample_2.same.sam` are the inputs to Stage 3.

## Arguments

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--bowtieref` | Required | Common prefix of a Bowtie 1 index | Selects the reference to map to. Do not add the index number or extension to the path. |
| `--bowtiepath` | Optional | Executable name or path, default `bowtie` | The Bowtie 1 executable to use. |
| `--quality-encoding` | Optional | `phred33` (default), `phred64`, `solexa`, `legacy` | Quality encoding of the FASTQ files for both ends. `legacy` reproduces the old behavior and guesses the encoding separately for each end from the headers of up to the first 10,000 reads. |
| `--shortreads` | Optional | `TRUE` / `FALSE`, default `TRUE` | The default allows exact matches only (`-v 0`). `FALSE` allows up to two mismatches in a 50 bp seed (`-n 2 -l 50 --best`). Use `FALSE` for bridge-linker libraries. [Linker design](own-data.md#library) |
| `--threads` | Optional | Integer ≥ 1, default `1` | Number of threads for Bowtie and the GNU sort that follows. |
| `--outdir` | Optional | Directory, default `.` | Where the Stage 1 FASTQ files are read and the SAM files are written. |
| `--prefix` | Optional | File name prefix, default `mango` | Used in input and output names. Keep it the same as Stage 1. |
