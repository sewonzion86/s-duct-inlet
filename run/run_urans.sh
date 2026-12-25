#!/bin/bash
set -e
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
ROOT="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
cd "$ROOT"
NP=${NP:-2}
S=${1:?steady case}
U=${2:?urans case}
T=$(ls cases/$S | grep -E '^[0-9.]+$' | sort -g | tail -1)
mkdir -p cases/$U/constant cases/$U/0
cp -r cases/$S/constant/polyMesh cases/$U/constant/
for f in $(ls cases/$S/$T); do cp cases/$S/$T/$f cases/$U/0/$f; done
cd cases/$U
decomposePar > log.decompose 2>&1
mpirun --allow-run-as-root -np $NP pimpleFoam -parallel > log.pimpleFoam 2>&1
reconstructPar > log.reconstruct 2>&1
foamToVTK > log.vtk 2>&1
