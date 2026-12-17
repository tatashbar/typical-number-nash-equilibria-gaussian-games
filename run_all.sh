#!/bin/bash
# Compiles and runs every program and writes the outputs to results_rerun/,
# so that they can be compared with the saved outputs in results/.
# Needs g++ (C++17, OpenMP), GNU MPFR with its header, and Python 3 (standard library only).
# Optional settings: OMP_NUM_THREADS (default 6), CXX (default g++), PYTHON (default python3),
# MPFR_LIBS (default -lmpfr).
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
CXX="${CXX:-g++}"
PYTHON="${PYTHON:-python3}"
MPFR_LIBS="${MPFR_LIBS:--lmpfr}"
OUT=results_rerun
mkdir -p "$OUT/build"
: > "$OUT/times.txt"
status=0

run() { # name, output file, command...
  local name=$1 out=$2; shift 2
  local start=$SECONDS
  "$@" > "$OUT/$out"; local rc=$?
  echo "$name exit=$rc seconds=$((SECONDS-start))" >> "$OUT/times.txt"
  if [ $rc -ne 0 ]; then echo "$name failed (exit $rc)"; status=1; fi
}

run gauss_check.py gauss.txt "$PYTHON" -I -B code/gauss_check.py
run exterior.py exterior.txt "$PYTHON" -I -B code/exterior.py
for name in rs_root scalar local verify; do
  echo "Compiling $name.cpp"
  "$CXX" -O3 -std=c++17 -fno-fast-math -ffp-contract=off -fopenmp -DVERIFY "code/$name.cpp" $MPFR_LIBS -o "$OUT/build/$name" || { echo "$name.cpp did not compile"; status=1; continue; }
  echo "Running $name"
  run "$name" "$name.txt" "$OUT/build/$name"
done
# figure.py writes build/curve.tex relative to the folder it is run from
( cd "$OUT" && "$PYTHON" -I -B ../code/figure.py > figure.txt ) || status=1

same() { cmp -s <(tr -d '\r' < "$1" 2>/dev/null) <(tr -d '\r' < "$2" 2>/dev/null) && [ -s "$2" ]; } # ignores CR line ends (Windows)
for f in gauss exterior rs_root scalar local verify figure; do
  if same "results/$f.txt" "$OUT/$f.txt"; then echo "$f: same as results/$f.txt"; else echo "$f: DIFFERS from results/$f.txt"; status=1; fi
done
if same results/curve.tex "$OUT/build/curve.tex"; then echo "curve.tex: same"; else echo "curve.tex: DIFFERS"; status=1; fi
for f in gauss rs_root scalar local verify; do
  grep -q PASS "$OUT/$f.txt" || { echo "$f: no PASS line"; status=1; }
done
cat "$OUT/times.txt"
exit $status
