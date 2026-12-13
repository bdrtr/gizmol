#!/usr/bin/env bash
# CHARMM's files for the tests, as NAMD's people make them: Trp-cage (1L2Y) built by psfgen with
# CHARMM36m, in water with salt, then run for 5 ps by OpenMM with CHARMM's own parameters.
# .github/workflows/written-by-others.yml runs it, with psfgen, OpenMM and ParmEd from conda-forge.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

# CHARMM36's force field of July 2024, as the MacKerell lab gives it out.
curl -sSLf -o toppar.tgz \
  "https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/toppar_c36_jul24.tgz"
echo "a9382b5739c00092d626a074ba75db849e900080092c8560d46a3cf3a1fc85fc  toppar.tgz" | sha256sum -c -
tar -xzf toppar.tgz toppar/top_all36_prot.rtf toppar/par_all36m_prot.prm toppar/toppar_water_ions.str

# Trp-cage's first model, its heavy atoms: psfgen and OpenMM name hydrogens each its own way.
curl -sSLf -o 1l2y.pdb https://files.rcsb.org/download/1L2Y.pdb
awk '/^ENDMDL/ { exit } /^ATOM/ && substr($0, 77, 2) != " H"' 1l2y.pdb > protein.pdb

python -u -X faulthandler "$here/build.py"
gzip -9n trp-cage.psf trp-cage-charmm.psf trp-cage-parmed.psf trp-cage.pdb
cp trp-cage.psf.gz trp-cage-charmm.psf.gz trp-cage-parmed.psf.gz trp-cage.pdb.gz trp-cage.coor \
  trp-cage.dcd "$here/"
ls -l "$here"
