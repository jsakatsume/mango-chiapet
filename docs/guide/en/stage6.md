# Stage 6: Compressing intermediate files (optional)

`stage6` gzips intermediate files after the analysis to free disk space. The significant interactions are already complete when Stage 5 finishes.

## Example

```bash
mango-chiapet stage6 --outdir results --prefix sample
```

## Inputs and outputs

Stage 6 looks for the files below in `results/` and writes a `.gz` next to each one. It checks each compressed file with `gzip -t` before deleting the original.

| File compressed | When resuming the analysis |
|---|---|
| `sample_1.same.fastq`, `sample_2.same.fastq` | Decompress both to rerun Stage 2. |
| `sample_1.chim.fastq`, `sample_2.chim.fastq` | Decompress to read the reads classified as chimeric. |
| `sample_1.same.sam`, `sample_2.same.sam` | Decompress both to rerun Stage 3. |
| `sample.bedpe` | Decompress to read the PETs before duplicate removal. |
| `sample.tagAlign` | Decompress to rerun Stage 5. |

Empty and missing files are skipped. The deduplicated `sample.rmdup.bedpe`, the peaks, and the interaction tables stay readable as they are.

To resume after compression, first decompress the files you need. For example, rerunning Stage 5 takes these two commands. [Resuming from a stage](index.md#resume)

```bash
gzip -dk results/sample.tagAlign.gz
mango-chiapet stage5 --outdir results --prefix sample --bedtoolsgenome refs/hg19.sizes
```

## Arguments

| Argument | Required / optional | Value and default | Effect |
|---|---|---|---|
| `--outdir` | Optional | Directory, default `.` | Where to look for the intermediate files to compress. |
| `--prefix` | Optional | File name prefix, default `mango` | Compresses only the files of this sample. |
