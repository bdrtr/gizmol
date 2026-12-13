#!/usr/bin/env bash
# Makes Martini 3 systems beside it, for the tests of coarse-grained beads, with the programs that
# Martini's people write and use: martinize2 maps ubiquitin (1UBQ) to beads, insane puts it in water
# and builds a bilayer of POPC, and GROMACS writes their run inputs and runs ubiquitin for 5 ns.
# .github/workflows/written-by-others.yml runs it: GROMACS from conda-forge, the rest from PyPI.
#
#   core/tests/data/martini/make.sh    (with gmx, martinize2 and insane on the PATH)
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

# Martini 3.0.0's force field, as its repository has it.
forcefield=https://raw.githubusercontent.com/marrink-lab/martini-forcefields/784591ebdc91d762ed4df986c4650546c938f776/martini_forcefields/regular/v3.0.0/gmx_files
includes=(martini_v3.0.0.itp martini_v3.0.0_ions_v1.itp martini_v3.0.0_solvents_v1.itp martini_v3.0.0_phospholipids_v1.itp)
for itp in "${includes[@]}"; do
    curl -sSLf "$forcefield/$itp" -o "$work/$itp"
done
curl -sSLf https://files.rcsb.org/download/1UBQ.pdb | grep '^ATOM' >"$work/1ubq.pdb"

cat >"$work/run.mdp" <<'MDP'
integrator    = md
nsteps        = 0
dt            = 0.02
cutoff-scheme = Verlet
coulombtype   = reaction-field
rcoulomb      = 1.1
epsilon-r     = 15
epsilon-rf    = 0
vdw-modifier  = Potential-shift-verlet
rvdw          = 1.1
tcoupl        = v-rescale
tc-grps       = System
tau-t         = 1.0
ref-t         = 310
MDP

# The topology insane writes, with Martini 3's files in it, and its ions named as they name them.
topology() {
    local top=$1
    shift
    {
        for itp in "${includes[@]}" "$@"; do
            echo "#include \"$itp\""
        done
        echo
        sed -n '/^\[ *system *\]/,$p' "$top" | sed -e 's/^NA+/NA /' -e 's/^CL-/CL /' -e "s/^Protein /$molecule /"
    } >"$top.new"
    mv "$top.new" "$top"
}

(
    cd "$work"
    martinize2 -f 1ubq.pdb -o ubiquitin.top -x ubiquitin.pdb -ff martini3001 -dssp -elastic -name ubiquitin
    # (the molecule's own file, which the topology includes after Martini's)
    itp=$(sed -n 's/^#include "\(.*\.itp\)"/\1/p' ubiquitin.top | grep -v '^martini' | head -1)
    [ "$itp" = ubiquitin.itp ] || mv "$itp" ubiquitin.itp
    molecule=$(awk '/^\[ *molecules *\]/ { listed = 1; next } listed && NF { print $1; exit }' ubiquitin.top)
    insane -f ubiquitin.pdb -o water.gro -p water.top -pbc cubic -d 1.5 -sol W -salt 0.15
    insane -o bilayer.gro -p bilayer.top -pbc rectangular -x 6 -y 6 -z 8 -l POPC -sol W -salt 0.15
    sed -i -e 's/NA+/NA /g' -e 's/CL-/CL /g' water.gro bilayer.gro
    topology water.top ubiquitin.itp
    topology bilayer.top
    for system in water bilayer; do
        gmx -quiet grompp -f run.mdp -c "$system.gro" -p "$system.top" -o "$system.tpr" -po "$system-out.mdp" -maxwarn 3
    done
    # Ubiquitin in its water for 5 ns, its energy brought down first: its beads every 0.5 ns.
    sed -e 's/^integrator .*/integrator    = steep/' -e 's/^nsteps .*/nsteps        = 2000/' run.mdp >minimise.mdp
    {
        sed 's/^nsteps .*/nsteps        = 250000/' run.mdp
        printf '%s\n' 'gen-vel = yes' 'gen-temp = 310' 'gen-seed = 71277' 'nstxout-compressed = 25000' 'compressed-x-grps = Protein'
    } >md.mdp
    gmx -quiet grompp -f minimise.mdp -c water.gro -p water.top -o minimise.tpr -po minimise-out.mdp -maxwarn 3
    gmx -quiet mdrun -deffnm minimise -ntmpi 1 -ntomp 4
    gmx -quiet grompp -f md.mdp -c minimise.gro -p water.top -o md.tpr -po md-out.mdp -maxwarn 3
    gmx -quiet mdrun -deffnm md -ntmpi 1 -ntomp 4
    mv md.xtc ubiquitin.xtc
)
cp "$work"/{ubiquitin.pdb,ubiquitin.itp,ubiquitin.xtc,water.top,bilayer.top} .
for file in water.gro water.tpr bilayer.gro bilayer.tpr; do
    gzip -9nc "$work/$file" >"$file.gz"
done
ls -l
