#!/bin/bash
# Heuristic (floating-point) extreme eigenvalues of T(q), initial states of triples (+ one 4 when N = 46).
cd "$(dirname "$0")" || exit 1   # expects ./eig compiled from eig.cpp: c++ -O2 -std=c++17 eig.cpp -o eig
init(){ case $1 in 42) echo "3 $(printf '3 %.0s' $(seq 13))";; 46) echo "3 $(printf '3 %.0s' $(seq 13))4";; 48) echo "3 $(printf '3 %.0s' $(seq 15))";; 54) echo "3 $(printf '3 %.0s' $(seq 17))";; esac; }
for N in 42 46 48 54; do
  for qd in "600 100" "610 100" "620 100"; do ./eig $N $qd 3000 100 $(init $N); done
done
for qd in "601 100" "605 100"; do ./eig 46 $qd 3000 100 $(init 46); done
# N = 60 (715,220 states, about 0.5 GB, 90 s each):
# for qd in "610 100" "620 100" "630 100"; do ./eig 60 $qd 3000 100 3 $(printf "3 %.0s" $(seq 19)); done
