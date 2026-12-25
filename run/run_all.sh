#!/bin/bash
set -e
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT"
NP=${NP:-2}
for c in bli2_low bli2_mid bli2_hi fine_low fine_mid fine_hi fine_sa_mid bli_pa100 bli_pa250; do
  ./run/run_steady.sh $c
done
./run/run_urans.sh bli2_mid bli2_mid_urans
./run/run_urans.sh fine_mid fine_mid_urans
