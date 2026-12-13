#!/usr/bin/env bash
# Makes the Amber files beside it with AmberTools: tleap builds a peptide, alone and in water, sander
# minimises it and runs it for half a picosecond, cpptraj writes what it ran as PDB, to check the
# readers against. .github/workflows/written-by-others.yml runs it, AmberTools from conda-forge.
#
#   core/tests/data/amber/make.sh    (with tleap, sander and cpptraj on the PATH)
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Lys-Ala-Asp between caps; one sodium and one chloride; water in a truncated octahedron, a box
# whose angles are not right ones.
cat >"$work/leap.in" <<'LEAP'
source leaprc.protein.ff14SB
source leaprc.water.tip3p
peptide = sequence { ACE LYS ALA ASP NME }
saveAmberParm peptide alone.parm7 alone.rst7
solvateOct peptide TIP3PBOX 6.0
addIonsRand peptide Na+ 1 Cl- 1
saveAmberParm peptide peptide.parm7 peptide.rst7
quit
LEAP
cat >"$work/min.in" <<'MIN'
minimised, its restart written as text
 &cntrl
  imin=1, maxcyc=200, ncyc=100, ntb=1, cut=8.0, ntxo=1,
 /
MIN
# Five frames, with velocities, into a NetCDF trajectory; the restart in NetCDF too.
cat >"$work/md.in" <<'MD'
half a picosecond
 &cntrl
  imin=0, irest=0, ntx=1, nstlim=250, dt=0.002, ntc=2, ntf=2, ntb=1, cut=8.0,
  ntt=3, gamma_ln=2.0, temp0=300.0, tempi=300.0, ig=71277,
  ntpr=50, ntwx=50, ntwv=-1, ioutfm=1, ntxo=2,
 /
MD
cat >"$work/pdb.in" <<'PDB'
parm peptide.parm7
trajin md.nc
trajout md.pdb pdb model
run
PDB

tleap -f "$work/leap.in" >"$work/leap.out"
sander -O -i "$work/min.in" -o "$work/min.out" -p peptide.parm7 -c peptide.rst7 -r min.rst7
sander -O -i "$work/md.in" -o "$work/md.out" -p peptide.parm7 -c min.rst7 -x md.nc -r md.ncrst
cpptraj -i "$work/pdb.in" >"$work/pdb.out"
gzip -9nf md.pdb
rm -f leap.log mdinfo
tleap -h 2>&1 | head -2 || true
ls -l
