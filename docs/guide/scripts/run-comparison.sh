#!/usr/bin/env bash
# Run from the checkout with both implementations on PATH. Use a new output directory.
set -euo pipefail
if [[ $# != 6 || ! ( $1 == k562 || $1 == benchmark ) ]]; then
  echo "Usage: MANGO_DRIVER=/path/to/mango_SRA.R bash $0 {k562|benchmark} R1.fastq R2.fastq index chrom.sizes outdir" >&2
  exit 2
fi
: "${MANGO_DRIVER:?Set MANGO_DRIVER to the legacy mango_SRA.R}"
export LC_ALL=C TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=$1
r1=$(realpath -e "$2")
r2=$(realpath -e "$3")
index=$(realpath -m "$4")
sizes=$(realpath -e "$5")
out=$(realpath -m "$6")
mkdir "$out"
printf 'round\timplementation\tstage\tseconds\n' > "$out/times.tsv"

run_stages() {
  local impl=$1 dir=$2 round=$3 stage
  local -a args cmd
  mkdir "$dir"
  for stage in 1 2 3 4 5; do
    case $stage in
      1) args=(--fastq1 "$r1" --fastq2 "$r2") ;;
      2) args=(--bowtieref "$index" --threads "$threads") ;;
      3) args=() ;;
      4) args=(--bedtoolsgenome "$sizes") ;;
      5) args=(--bedtoolsgenome "$sizes" --chromexclude chrM,chrY --reportallpairs TRUE --verboseoutput TRUE) ;;
    esac
    if [[ $impl == legacy ]]; then
      cmd=(Rscript --vanilla "$MANGO_DRIVER" --stages "$stage")
    else
      cmd=(mango-chiapet "stage$stage")
    fi
    TIMEFORMAT="%3R"
    { time "${cmd[@]}" --outdir "$dir" --prefix rep1 "${args[@]}" > "$dir/stage$stage.log" 2>&1; } \
      2> "$dir/stage$stage.seconds" || {
        cat "$dir/stage$stage.log" >&2
        return 1
      }
    printf '%s\t%s\t%s\t%s\n' "$round" "$impl" "$stage" "$(< "$dir/stage$stage.seconds")" >> "$out/times.tsv"
  done
}

if [[ $mode == k562 ]]; then
  threads=4
  run_stages legacy "$out/legacy" 1
  run_stages port "$out/port" 1
  python3 "$(dirname "$0")/compare-k562.py" "$out"
else
  threads=8
  # Validate the subset and read the plain FASTQs into the page cache before timing.
  for file in "$r1" "$r2"; do
    if [[ $(wc -l < "$file") -ne 80000000 ]]; then
      echo "Expected 20,000,000 four-line FASTQ records in $file" >&2
      exit 1
    fi
  done
  for round in 1 2 3; do
    order=(legacy port)
    if [[ $round == 2 ]]; then order=(port legacy); fi
    for impl in "${order[@]}"; do
      run_stages "$impl" "$out/$round-$impl" "$round"
    done
  done
fi
