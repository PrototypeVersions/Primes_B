#!/bin/sh
# Regenerate every file in results/. Needs gcc and python3 (no packages).
# Timing on two cores: about 35 min in total (the two X = 1e10 runs take 12).
set -e
cd "$(dirname "$0")"
mkdir -p results bin
gcc -O3 -march=native -o bin/reflect src/reflect.c -lm
gcc -O3 -march=native -o bin/limit_means src/limit_means.c -lm
gcc -O3 -march=native -o bin/counterfeit src/counterfeit.c -lm
gcc -O3 -march=native -o bin/abs_mass_limit src/abs_mass_limit.c -lm
python3 check_reflection_b.py > results/check_reflection_b.txt
for X in 1e8 1e9; do for th in 0.1 0.15; do bin/reflect $X $th > results/X${X}_t${th}.txt; done; done
bin/reflect 1e8 0.2 > results/X1e8_t0.2.txt
bin/reflect 1e10 0.1 > results/X1e10_t0.1.txt
bin/reflect 1e10 0.15 > results/X1e10_t0.15.txt
for th in 0.01 0.002; do bin/limit_means $th 4000000 10 > results/limit_means_theta$th.txt; done
: > results/abs_mass_vs_theta.txt
for th in 0.05 0.02 0.01 0.005 0.002; do
  printf "theta=%s  " $th >> results/abs_mass_vs_theta.txt
  bin/limit_means $th 1000000 12 | tail -1 >> results/abs_mass_vs_theta.txt
done
for Y in 30 100; do bin/counterfeit 1e9 $Y > results/counterfeit_X1e9_Y$Y.txt; done
{ echo "# theta=0 limits, Monte Carlo (Dirichlet(1/2) importance sampling). Columns: k, samples, A_k (absolute), standard error, M_k (signed).";
  echo "# run: abs_mass_limit 2 10 4e9"; bin/abs_mass_limit 2 10 4e9 | grep "k=";
  echo "# run: abs_mass_limit 12 16 1.6e10 and abs_mass_limit 18 20 1.6e10";
  bin/abs_mass_limit 12 16 1.6e10 | grep "k="; bin/abs_mass_limit 18 20 1.6e10 | grep "k="; } > results/abs_mass_limit.txt
echo done
