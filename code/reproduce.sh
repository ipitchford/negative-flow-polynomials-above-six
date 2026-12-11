#!/usr/bin/env bash
# Replay the checks of "Negative flow polynomials above six".
# Usage (from this folder):  bash reproduce.sh quick   (about 4 minutes, Python 3.10+ only)
#                            bash reproduce.sh full    (adds the large C++ computations; needs a C++17
#                                                       compiler with OpenMP and GMP; about 15 minutes on
#                                                       3 threads plus about 70 minutes on 1 thread; peak 2 GB)
# Every step compares its output with the recorded file in ../evidence and stops at the first difference.
set -euo pipefail
cd "$(dirname "$0")"
mode="${1:-quick}"
case "$mode" in quick|full) ;; *) echo "usage: bash reproduce.sh quick|full"; exit 2;; esac
unset PYTHONOPTIMIZE
PY="${PYTHON:-python3}"
ev=../evidence
work="$PWD/replay-output"   # fresh outputs are kept here for inspection; nothing is deleted
if [[ -e "$work" ]]; then echo "replay-output/ already exists; move it away first"; exit 2; fi
mkdir "$work"
same() {  # same <recorded file> <command...>
  local rec=$1; shift
  echo "== $*"
  "$@" > "$work/out"
  cmp "$ev/$rec" "$work/out"
  echo "   identical to evidence/$rec"
}
# 1. The construction's recurrence against brute-force flow polynomials (two independent checks).
same small.log "$PY" -B verify_small_flow.py
same brute_transfer.txt "$PY" -B brute_transfer.py
# 2. Cross-checks of the recorded certificate integers (enclosures, exact values, derivative budgets).
(cd "$ev" && "$PY" -B ../code/compare.py) > "$work/cmp"; cmp "$ev/comparison.txt" "$work/cmp"; echo "== compare.py: identical"
# 3. Independent residues against the recorded exact integers (Chinese remainder theorem).
"$PY" -B crt_verify.py "$ev/forward.log" value "$ev/crt601.txt" | tee "$work/c1"; grep -q "EXACT EQUALITY PROVED" "$work/c1"
"$PY" -B crt_verify.py "$ev/exact2.log" value "$ev/crt605.txt" | tee "$work/c2"; grep -q "EXACT EQUALITY PROVED" "$work/c2"
# 4. The exact flow polynomial of G(16,6) and its real roots above four.
same petersen_16_6.txt "$PY" -B petersen_sign.py 16 6
if [[ "$mode" == full ]]; then
  if [[ "$(uname)" == Darwin ]]; then
    B=$(brew --prefix)   # Homebrew gmp and libomp
    CXX=(clang++ -O3 -std=c++17 -Xpreprocessor -fopenmp -I$B/opt/libomp/include -I$B/include -L$B/opt/libomp/lib -L$B/lib -lomp)
  else
    CXX=(g++ -O3 -std=c++17 -fopenmp)
  fi
  for s in flow_certificate flow_605 forward; do "${CXX[@]}" "$s.cpp" -lgmpxx -lgmp -o "$work/$s"; done
  "${CXX[@]}" -DSECOND forward.cpp -lgmpxx -lgmp -o "$work/forward2"
  "${CXX[@]}" modular_crt.cpp -o "$work/modular_crt"
  export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"
  same certificate.log "$work/flow_certificate"
  same flow_605.log "$work/flow_605"
  same forward.log "$work/forward" 1900
  same forward2.log "$work/forward2" 2600 1800
  same exact2.log "$work/forward2" 2600
  echo "== modular recomputation (single thread)"
  "$work/modular_crt" 46 601 100 1900 896 "$work/crt601.txt" 3 3 3 3 3 3 3 3 3 3 3 3 3 3 4 2>/dev/null
  cmp "$ev/crt601.txt" "$work/crt601.txt"
  "$work/modular_crt" 48 121 20 2600 1040 "$work/crt605.txt" 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 3 2>/dev/null
  cmp "$ev/crt605.txt" "$work/crt605.txt"
  echo "   residues identical"
fi
echo "ALL $mode CHECKS PASSED"
