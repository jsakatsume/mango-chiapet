# Analysis workflow

Start with [Installation](install.md). To run a complete analysis on public data, go to [Try it on K562](inputs.md); to analyze your own paired FASTQ files, go to [Analyze your own data](own-data.md). Both run Stages 1–5 in the table below in order. Click a command name in the table for its example, required files, and argument defaults.

| Command | Purpose | Main inputs | Main outputs |
|---|---|---|---|
| [stage1](stage1.md) | Linker classification and trimming | Paired FASTQ | R1 and R2 with the same linker (`sample_{1,2}.same.fastq`) |
| [stage2](stage2.md) | Mapping with Bowtie 1 | `same` FASTQ, reference index | R1 and R2 SAM (`sample_{1,2}.same.sam`) |
| [stage3](stage3.md) | Pairing ends and removing PCR duplicates | R1 and R2 SAM | Deduplicated PETs (`sample.rmdup.bedpe`) |
| [stage4](stage4.md) | Peak calling and merging | Deduplicated BEDPE, chromosome sizes | `sample.tagAlign`, called peaks, merged peaks (`sample_peaks.slopPeak`) |
| [stage5](stage5.md) | Testing interactions | Deduplicated BEDPE, tagAlign, merged peaks, chromosome sizes | Significant interactions (`sample.interactions.fdr.mango`) |
| [stage6](stage6.md) (optional) | Compressing intermediate files | Intermediate FASTQ, SAM, BEDPE, tagAlign | A `.gz` of each file |

The table shows the default workflow with `--prefix sample`. **To inspect individual PETs, open the Stage 3 BEDPE; to inspect significant interactions, open the Stage 5 interaction table.** [BEDPE columns](stage3.md#bedpe) · [Interaction table columns](stage5.md#pairs)

To inspect intermediate results of Stage 5, use [stage5-preprocess](stage5.md#stage5-preprocess), which saves the candidate pairs, and [stage5-model](stage5.md#stage5-model), which also saves the background model's predictions. To use your own peaks, see [the Stage 4 procedure](stage4.md#custom-peaks); to change the significance criteria, see [the Stage 5 arguments](stage5.md#fdr).

Every command lists its arguments with `-h` or `--help` (for example, `mango-chiapet stage4 --help`). To read this guide locally, run `uvx --python 3.12 --from zensical==0.1.5 zensical serve` from the repository root. For the Japanese version, add `-f zensical.ja.toml`. Replace `serve` with `build` to write the HTML to `site/en/` (`site/ja/` for the Japanese version).

<a id="resume"></a>

## Resuming from a stage

Rerun the stage whose settings you changed, then each later stage in order. Use the same `--outdir`, `--prefix`, and reference. Each stage reads the files below. Decompress any files compressed by Stage 6 first. [Files compressed by Stage 6](stage6.md)

| Stage to resume from | Required files |
|---|---|
| [Stage 2](stage2.md) | `sample_{1,2}.same.fastq`, Bowtie 1 index |
| [Stage 3](stage3.md) | `sample_{1,2}.same.sam` |
| [Stage 4](stage4.md) | `sample.rmdup.bedpe`, chromosome sizes. With existing peaks, the peak file and chromosome sizes. |
| [Stage 5](stage5.md) | `sample.rmdup.bedpe`, `sample.tagAlign`, `sample_peaks.slopPeak`, chromosome sizes |
