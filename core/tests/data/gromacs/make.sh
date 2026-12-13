#!/usr/bin/env bash
# Makes GROMACS's run inputs (.tpr) beside it for the reader's tests, with each version of GROMACS
# that .github/workflows/written-by-others.yml installs, as the file has changed with them. The
# systems are the same in every version, so that every file says the same:
#
# - water: Lys-Ala-Asp, its heavy atoms from ../amber/md.pdb.gz, built anew by pdb2gmx with
#   AMBER99SB-ILDN, in TIP3P water in a rhombic dodecahedron, a box that is not rectangular, with a
#   sodium and a chloride; its bonds to hydrogens are constraints, and SETTLE holds the waters.
# - vacuum: the same peptide with CHARMM27, alone in a cube, for its CMAP grids.
# - beads: a coarse-grained one, written here, beads of no element among beads of water, bonded,
#   constrained and bent as Martini's are.
#
#   make.sh systems     with the newest GROMACS: the systems' .gro and .top files, which every
#                       version then reads
#   make.sh tpr NAME    with the GROMACS on the PATH (gmx_d over gmx, or 4.6's grompp):
#                       NAME-water.tpr.gz, NAME-vacuum.tpr.gz and, from GROMACS 5 on, whose
#                       angles can be Martini's, NAME-beads.tpr.gz
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

if command -v gmx_d >/dev/null; then
    gmx=(gmx_d)
elif command -v gmx >/dev/null; then
    gmx=(gmx)
else
    gmx=()
fi
run() {
    local tool=$1
    shift
    if ((${#gmx[@]})); then
        "${gmx[@]}" -quiet "$tool" "$@"
    else
        "$tool" "$@"
    fi
}

# Run for no steps: what a system is matters, not what it would do.
mdp() {
    cat <<MDP
integrator    = md
nsteps        = 0
cutoff-scheme = Verlet
tcoupl        = v-rescale
tc-grps       = System
tau-t         = 0.1
ref-t         = 300
$1
MDP
}
atoms='coulombtype = PME
rcoulomb = 0.8
rvdw = 0.8'

systems() {
    # The peptide's heavy atoms, from the first of the Amber run's frames, without its caps.
    zcat ../amber/md.pdb.gz | awk '
        /^ENDMDL/ { done = 1 }
        !done && /^ATOM/ && substr($0, 18, 3) ~ /LYS|ALA|ASP/ && substr($0, 77, 2) !~ /H/ { print }
    ' >"$work/heavy.pdb"
    echo END >>"$work/heavy.pdb"

    (
        cd "$work"
        run pdb2gmx -f heavy.pdb -o peptide.gro -p water.top -i posre.itp \
            -ff amber99sb-ildn -water tip3p -ignh
        run editconf -f peptide.gro -o box.gro -bt dodecahedron -d 0.5 -c
        run solvate -cp box.gro -cs spc216.gro -o solvated.gro -p water.top
        mdp "$atoms" >ions.mdp
        run grompp -f ions.mdp -c solvated.gro -p water.top -o ions.tpr -po ions-out.mdp -maxwarn 1
        echo SOL | run genion -s ions.tpr -o water.gro -p water.top \
            -pname NA -nname CL -np 1 -nn 1 -seed 71277

        run pdb2gmx -f heavy.pdb -o alone.gro -p vacuum.top -i posre.itp \
            -ff charmm27 -water none -ignh
        run editconf -f alone.gro -o vacuum.gro -bt cubic -d 1.0 -c
    )
    cp "$work"/{water,vacuum}.{gro,top} .
    sed -i 's|^#include "posre.itp"|; (no position restraints)|' water.top vacuum.top

    # Lys, Ala and Asp in four beads and two, the water in beads of four waters each.
    cat >beads.top <<'TOP'
; Lys-Ala-Asp in beads and twenty beads of water, written for gizmol's tests: no element, bonds,
; a constraint, an angle that Martini bends, and charged beads.
[ defaults ]
; nbfunc  comb-rule  gen-pairs
  1       1          no

[ atomtypes ]
; name  mass   charge  ptype  c6      c12
  P5    72.0   0.000   A      0.0     0.0
  P4    72.0   0.000   A      0.0     0.0
  C3    72.0   0.000   A      0.0     0.0
  Qd    72.0   0.000   A      0.0     0.0
  Qa    72.0   0.000   A      0.0     0.0

[ moleculetype ]
; name  nrexcl
  PEP   1

[ atoms ]
; nr  type  resnr  residue  atom  cgnr  charge
  1   P5    1      LYS      BB    1      0.0
  2   C3    1      LYS      SC1   2      0.0
  3   Qd    1      LYS      SC2   3      1.0
  4   P5    2      ALA      BB    4      0.0
  5   P5    3      ASP      BB    5      0.0
  6   Qa    3      ASP      SC1   6     -1.0

[ bonds ]
; i  j  funct  length  force
  1  2  1      0.330   5000
  2  3  1      0.280   5000
  1  4  1      0.350   1250
  4  5  1      0.350   1250

[ constraints ]
; i  j  funct  length
  5  6  1      0.320

[ angles ]
; i  j  k  funct  angle  force
  1  4  5  10     127    25
  2  1  4  2      100    25

[ moleculetype ]
; name  nrexcl
  W     1

[ atoms ]
; nr  type  resnr  residue  atom  cgnr  charge
  1   P4    1      W        W     1     0.0

[ system ]
Lys-Ala-Asp in beads, in beads of water

[ molecules ]
PEP  1
W    20
TOP
    {
        echo "Lys-Ala-Asp in beads, in beads of water"
        echo 26
        awk 'BEGIN {
            split("LYS LYS LYS ALA ASP ASP", residue, " ")
            split("BB SC1 SC2 BB BB SC1", name, " ")
            split("1 1 1 2 3 3", number, " ")
            split("1.20 1.20 1.20 1.55 1.75 2.07", x, " ")
            split("1.75 2.08 2.36 1.75 1.46 1.46", y, " ")
            for (i = 1; i <= 6; i++)
                printf "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", number[i], residue[i], name[i], i, x[i], y[i], 1.75
            n = 6
            for (layer = 0; layer < 2; layer++)
                for (i = 0; i < 2; i++)
                    for (j = 0; j < 5; j++) {
                        n++
                        printf "%5d%-5s%5s%5d%8.3f%8.3f%8.3f\n", 3 + n - 6, "W", "W", n, 0.6 + 2.3 * i, 0.35 + 0.7 * j, 0.5 + 2.5 * layer
                    }
        }'
        echo "   3.50000   3.50000   3.50000"
    } >beads.gro
    ls -l
}

tpr() {
    local name=$1
    mdp "$atoms
constraints = h-bonds" >"$work/water.mdp"
    mdp "$atoms
constraints = none" >"$work/vacuum.mdp"
    mdp 'coulombtype = reaction-field
rcoulomb = 1.1
epsilon-r = 15
rvdw = 1.1' >"$work/beads.mdp"
    local systems=(water vacuum)
    if ((${#gmx[@]})); then
        systems+=(beads)
    fi
    for system in "${systems[@]}"; do
        cp "$system.gro" "$system.top" "$work/"
        (
            cd "$work"
            run grompp -f "$system.mdp" -c "$system.gro" -p "$system.top" -o "$name-$system.tpr" \
                -po "$system-out.mdp" -maxwarn 2
        )
        gzip -9nc "$work/$name-$system.tpr" >"$name-$system.tpr.gz"
    done
    ls -l ./*.tpr.gz
}

case ${1:-} in
systems) systems ;;
tpr) tpr "${2:?the name of the GROMACS that makes them}" ;;
*)
    echo "make.sh systems | make.sh tpr NAME" >&2
    exit 2
    ;;
esac
