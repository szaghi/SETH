#!/usr/bin/env bash
# Build and run the documentation examples, regenerating everything the pages include from them (FUNDAL's scheme).
#
#   docs/examples/src/*.F90    the example programs (hand-written), with marker comments:
#                                !run ID COMMAND        a run shown in the pages (!run -s: with its exit status)
#                                !region NAME ... !endregion NAME   a part of the program included on its own
#                                !data FILE             a file the program's runs write, kept for the figures
#   docs/examples/snippets/    generated: <program>.F90 without the markers, and <program>-<region>.F90 (dedented)
#   docs/examples/output/      generated: <ID>.txt, "$ COMMAND" then its standard output (and [exit status N] with -s)
#   docs/examples/data/        generated: <program>/FILE, each !data FILE as a run of the program wrote it (plain text
#                              columns for the tutorial and cookbook figures; a declared file no run wrote is an error)
#   docs/examples/device/      captured by hand, never touched here: the outputs of the GPU chapter on a device
#                              (its command is in the file's first line)
#
# The library is built by FoBiS (mode static-gnu: gfortran, host, the archive carries PENF) and every example is
# compiled against it exactly as a user program would be: `gfortran -I<mods> prog.F90 libseth.a libselah.a` (SELAH's
# library, mode static-selah-gnu: the time integrator of the examples that advance in time, SELAH issue #2) and
# libruth.a (RUTH's library, mode static-ruth-gnu: the exact Riemann solution of chapter 7, SETH issue #12) (with -fcheck=bounds:
# an example that reads out of bounds fails the build). OpenACC and OpenMP
# directives in an example are comments here: the programs run on the host. The examples must print only values that
# do not depend on the machine (explicit formats, a few significant digits; no timings, no device names); so must the
# data files they write. Each run happens in an empty scratch directory with a minimal environment and no standard
# input. The docs-examples check fails when the committed snippets, outputs or data differ from the regenerated ones.
#
# Usage: bash scripts/docs_examples.sh      (FC=/path/to/gfortran: another gfortran; it must be the one fobis uses)
set -euo pipefail

root=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
ex=$root/docs/examples
build=$root/build/docs-examples # git-ignored
lib=$root/lib/gnu/static        # fobis build --mode static-gnu
slib=$root/lib/gnu/static-selah # fobis build --mode static-selah-gnu: the examples' time integrator (SELAH issue #2)
rlib=$root/lib/gnu/static-ruth  # fobis build --mode static-ruth-gnu: chapter 7's exact Riemann solution (issue #12)
run_dir=$build/run
home=/home/user                 # how the run directory is shown
fc=${FC:-gfortran}

[ -d "$root/src/third_party/RUTH/src" ] || (cd "$root" && fobis fetch) # a fresh clone: PENF, FUNDAL, SELAH, RUTH
(cd "$root" && fobis build --mode static-gnu && fobis build --mode static-selah-gnu && fobis build --mode static-ruth-gnu) \
  > "$root/build-docs-examples.log" 2>&1 || {
  cat "$root/build-docs-examples.log"; echo "docs_examples: library build failed" >&2; exit 1; }
rm -f "$root/build-docs-examples.log"
rm -rf -- "$build"
rm -f -- "$ex"/snippets/*.F90 "$ex"/output/*.txt
rm -rf -- "$ex/data"
mkdir -p "$build/bin" "$build/mod" "$run_dir" "$ex/snippets" "$ex/output" "$ex/data"

markers='^ *!(run|region|endregion|data) '
declare -A kept                 # the declared data files a run of the current program wrote
dedent() { awk '{l[NR]=$0; if ($0 ~ /[^ ]/) {match($0, /^ */); if (m == "" || RLENGTH < m) m = RLENGTH}}
                END {for (i = 1; i <= NR; i++) print substr(l[i], m + 1)}' "$1"; }
for src in "$ex"/src/*.F90; do
  name=$(basename "$src" .F90)
  grep -Ev "$markers" "$src" > "$ex/snippets/$name.F90" || true
  for region in $(sed -n 's/^ *!region \([A-Za-z0-9_-]*\).*/\1/p' "$src"); do
    awk -v r="$region" '$1 == "!endregion" && $2 == r {on = 0}
                        on && $0 !~ /^ *!(run|region|endregion|data) / {print}
                        $1 == "!region" && $2 == r {on = 1}' "$src" > "$build/region.F90"
    dedent "$build/region.F90" > "$ex/snippets/$name-$region.F90"
  done
done

for src in "$ex"/src/*.F90; do
  "$fc" -cpp -O2 -fcheck=bounds,do,mem,pointer -I"$lib/mod" -I"$slib/mod" -I"$rlib/mod" -J"$build/mod" -o "$build/bin/$(basename "$src" .F90)" "$src" "$lib/libseth.a" \
        "$slib/libselah.a" "$rlib/libruth.a"
done

run() { # run [-s] ID COMMAND
  local show=0 status=0
  if [ "$1" = -s ]; then show=1; shift; fi
  local id=$1; shift
  local cmd="$*"
  rm -rf -- "$run_dir" && mkdir -p "$run_dir"   # every run starts empty: the data files it leaves are its own
  {
    printf '$ %s\n' "$cmd"
    (cd "$run_dir" && env -i HOME="$run_dir" PATH="$build/bin:/usr/bin:/bin" SHELL=/bin/bash LC_ALL=C \
                     LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}" OMP_NUM_THREADS=1 GFORTRAN_UNBUFFERED_PRECONNECTED=y \
                     GFORTRAN_ERROR_BACKTRACE=0 bash -c "$cmd" < /dev/null 2>&1) || status=$?
    if [ $show = 1 ]; then printf '[exit status %d]\n' "$status"; fi
  } | sed -E -e "s|$run_dir|$home|g" > "$ex/output/$id.txt"
}
for src in "$ex"/src/*.F90; do
  name=$(basename "$src" .F90)
  data=$(sed -n 's/^ *!data //p' "$src")             # the files the program declares, relative to its run
  while IFS= read -r f; do
    [[ $f =~ ^[A-Za-z0-9_.-]+(/[A-Za-z0-9_.-]+)*$ && ! $f =~ (^|/)\.\.?(/|$) ]] || {
      echo "docs_examples: $name: '!data $f': one relative path of [A-Za-z0-9_.-] names" >&2; exit 1; }
  done < <(sed -n 's/^ *!data //p' "$src")
  kept=()
  while IFS= read -r line; do
    line=${line#*!run }
    if [ "${line%% *}" = -s ]; then line=${line#-s }; run -s "${line%% *}" "${line#* }"
    else run "${line%% *}" "${line#* }"; fi
    for f in $data; do                                 # keep what this run wrote; one run per file
      [ -f "$run_dir/$f" ] || continue
      [ -z "${kept[$f]:-}" ] || { echo "docs_examples: $name: $f written by two runs" >&2; exit 1; }
      mkdir -p "$(dirname "$ex/data/$name/$f")" && cp -- "$run_dir/$f" "$ex/data/$name/$f" && kept[$f]=1
    done
  done < <(grep -E '^ *!run ' "$src" || true)
  for f in $data; do
    [ -n "${kept[$f]:-}" ] || { echo "docs_examples: $name: !data $f: no run wrote it" >&2; exit 1; }
  done
done
echo "docs_examples: $(ls "$ex"/src/*.F90 | wc -l) programs, $(ls "$ex"/output/*.txt | wc -l) runs," \
     "$(find "$ex/data" -type f | wc -l) data files"
