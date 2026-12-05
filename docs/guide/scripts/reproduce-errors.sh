#!/usr/bin/env bash
# Run from the repository root. Keep generated inputs, logs and results for inspection.
set -euo pipefail
: "${MANGO_DRIVER:?Set MANGO_DRIVER to the legacy mango_SRA.R}"
out=$(realpath -m "${1:?Specify a new output directory}")
fixture=tests/fixtures/stage5/inputs
export LC_ALL=C TZ=UTC OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir "$out"
for impl in legacy port; do
  dir="$out/$impl"
  mkdir "$dir"
  for mate in 1 2; do
    # Three PETs on each contig. The first two start at the same coordinates.
    awk -v mate="$mate" 'BEGIN {
      OFS="\t"
      for (c=1; c<=600; c++) for (n=1; n<=3; n++) {
        pos = (n==3 ? 201 : 101) + (mate==2 ? 500+c : 0)
        print "pet." (3*c-3+n) "/" mate,0,"chr" c,pos,40,"4M","*",0,0,"ACGT","IIII"
      }
    }' > "$dir/model_${mate}.same.sam"
  done
  if [[ $impl == legacy ]]; then
    cmd=(Rscript --vanilla "$MANGO_DRIVER" --stages)
    (ulimit -n 256; "${cmd[@]}" 3 --outdir "$dir" --prefix model) > "$dir/stage3.log" 2>&1
  else
    (ulimit -n 256; mango-chiapet stage3 --outdir "$dir" --prefix model) > "$dir/stage3.log" 2>&1
  fi
  kept=$(wc -l < "$dir/model.rmdup.bedpe")
  echo "Stage 3 ($impl): $kept of 1200 distinct PETs retained"
  if [[ $impl == legacy ]]; then
    test "$kept" -gt 0 && test "$kept" -lt 1200 || exit 1
  else
    test "$kept" -eq 1200
  fi

  # Remove the 23 extra PETs concentrated at one peak pair in the test fixture.
  mkdir "$dir/model5"
  for spec in 'model.rmdup.bedpe 7' 'model.tagAlign 4'; do
    read -r file column <<< "$spec"
    awk -v col="$column" '{n=substr($col,4)+0; if (n<40 || n>62) print}' \
      "$fixture/$file" > "$dir/model5/$file"
  done
  cp "$fixture/model_peaks.slopPeak" "$dir/model5/"
  args=(--outdir "$dir/model5" --prefix model --bedtoolsgenome "$fixture/genome.tsv"
        --numofbins 8 --reportallpairs TRUE)
  if [[ $impl == legacy ]]; then
    status=0
    "${cmd[@]}" 5 "${args[@]}" > "$dir/stage5.log" 2>&1 || status=$?
    test "$status" -eq 1
    grep -F 'replacement has 1 row' "$dir/stage5.log"
  else
    mango-chiapet stage5 "${args[@]}" > "$dir/stage5.log" 2>&1
    test "$(wc -l < "$dir/model5/model.interactions.all.mango")" -eq 47
    echo 'Stage 5 (port): 47 peak pairs scored'
  fi
done
