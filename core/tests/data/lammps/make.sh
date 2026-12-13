#!/usr/bin/env bash
# LAMMPS's files for the tests, as LAMMPS writes them: its example of a peptide in water
# (examples/peptide of its stable release of 22 July 2025), written again by LAMMPS and run for
# 200 steps as the example runs it, dumped as the styles custom and atom write them; then in a
# tilted box, and run on. .github/workflows/written-by-others.yml runs it, with LAMMPS from
# conda-forge.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"

example=https://raw.githubusercontent.com/lammps/lammps/stable_22Jul2025/examples/peptide
curl -sSLf -o data.peptide "$example/data.peptide"
echo "6809254d4459950fc66ca7493c87290db7e811939995a09923c7ae6357daf73b  data.peptide" | sha256sum -c -

# The example's settings (in.peptide), its dumps ours.
cat > run.in <<'IN'
units           real
atom_style      full
pair_style      lj/charmm/coul/long 8.0 10.0 10.0
bond_style      harmonic
angle_style     charmm
dihedral_style  charmm
improper_style  harmonic
kspace_style    pppm 0.0001
read_data       data.peptide
write_data      peptide.data
neighbor        2.0 bin
neigh_modify    delay 5
timestep        2.0
thermo          100
fix             1 all nvt temp 275.0 275.0 100.0 tchain 1
fix             2 all shake 0.0001 10 100 b 4 6 8 10 12 14 18 a 31

dump            1 all custom 100 peptide.lammpstrj id type x y z
dump_modify     1 format float %.4f
run             200
undump          1
write_dump      all atom peptide-atom.lammpstrj

change_box      all triclinic
change_box      all xy final 4.0 xz final 2.0 yz final 3.0 remap units box
kspace_style    pppm 0.0001
# (SHAKE puts back the bonds the tilt stretched as a run begins: written after it has)
run             0
write_data      tilted.data
dump            2 all custom 100 tilted.lammpstrj id mol type xu yu zu
dump_modify     2 format float %.4f sort id
run             100
write_dump      all atom tilted-atom.lammpstrj
IN
lmp=$(command -v lmp || command -v lmp_serial || command -v lmp_mpi || echo lmp)
if ! "$lmp" -in run.in -log run.log -screen screen.log; then
  tail -n 40 screen.log run.log
  exit 1
fi
tail -n 3 run.log

gzip -9n peptide.data tilted.data
cp peptide.data.gz tilted.data.gz peptide.lammpstrj peptide-atom.lammpstrj tilted.lammpstrj tilted-atom.lammpstrj "$here/"
ls -l "$here"
