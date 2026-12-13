"""Trp-cage in water with salt: its water placed by OpenMM, the system built by psfgen and run by
OpenMM with CHARMM36m. make.sh runs it, in a folder of CHARMM's files and the protein's atoms."""

import time

import openmm as mm
import parmed
from openmm import app, unit
from openmm.app.internal.unitcell import computeLengthsAndAngles
from psfgen import PsfGen

SEED = 71277

# Water and ions around the protein, its hydrogens in place, in a rhombic dodecahedron.
protein = app.PDBFile("protein.pdb")
amber = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
modeller = app.Modeller(protein.topology, protein.positions)
modeller.addHydrogens(amber, pH=7.0)
modeller.addSolvent(
    amber,
    model="tip3p",
    padding=0.8 * unit.nanometer,
    ionicStrength=0.15 * unit.molar,
    boxShape="dodecahedron",
)

# The water and the ions, as CHARMM names them, each in a file of its segment.
CHARMM = {
    "HOH": ("W", "TIP3", {"O": "OH2", "H1": "H1", "H2": "H2"}),
    "NA": ("I", "SOD", {"NA": "SOD"}),
    "CL": ("I", "CLA", {"CL": "CLA"}),
}
positions = modeller.positions.value_in_unit(unit.angstrom)
files = {"W": [], "I": []}
residues = {"W": 0, "I": 0}
for residue in modeller.topology.residues():
    if residue.name not in CHARMM:
        continue
    segment, name, atoms = CHARMM[residue.name]
    lines = files[segment]
    residues[segment] += 1
    for atom in residue.atoms():
        x, y, z = positions[atom.index]
        atom_name = atoms[atom.name.upper()]
        atom_name = atom_name if len(atom_name) == 4 else " " + atom_name.ljust(3)
        place = f"{x:8.3f}{y:8.3f}{z:8.3f}"
        lines.append(f"ATOM  {len(lines) + 1:5d} {atom_name} {name:<4s} {residues[segment]:4d}    {place}  1.00  0.00\n")
for segment, lines in files.items():
    with open(f"{segment}.pdb", "w") as f:
        f.writelines(lines)
        f.write("END\n")

# The system, by psfgen: its topology, CHARMM36's for proteins and the stream file's for water and
# ions, which psfgen reads as a topology alone.
with open("toppar/toppar_water_ions.str") as f:
    stream = f.read().splitlines()
start = next(k for k, line in enumerate(stream) if line.lower().startswith("read rtf card"))
end = next(k for k in range(start, len(stream)) if stream[k].strip().upper() == "END")
with open("water_ions.rtf", "w") as f:
    f.write("\n".join(stream[start + 1 : end + 1]) + "\n")
gen = PsfGen()
gen.read_topology("toppar/top_all36_prot.rtf")
gen.read_topology("water_ions.rtf")
gen.alias_atom(resname="ILE", top_atomname="CD", pdb_atomname="CD1")
gen.add_segment(segid="PROA", pdbfile="protein.pdb", first="NTER", last="CTER")
gen.read_coords(segid="PROA", filename="protein.pdb")
for segment in ("W", "I"):
    gen.add_segment(segid=segment, pdbfile=f"{segment}.pdb", first="none", last="none", auto_angles=False, auto_dihedrals=False)
    gen.read_coords(segid=segment, filename=f"{segment}.pdb")
gen.guess_coords()
gen.write_psf(filename="trp-cage.psf")
gen.write_psf(filename="trp-cage-charmm.psf", type="charmm")
gen.write_pdb(filename="trp-cage.pdb")
gen.write_namdbin(filename="trp-cage.coor")
print("psfgen: written", flush=True)

# The same, as ParmEd writes a PSF.
parmed.load_file("trp-cage.psf").save("trp-cage-parmed.psf")
print("ParmEd: written", flush=True)

# 5 ps of it, a frame every picosecond. (CHARMM's pairs of types of their own, NBFIX, are a custom
# force to OpenMM, which a CPU works out slowly: some 0.25 s a step here.)
psf = app.CharmmPsfFile("trp-cage.psf")
a, b, c, alpha, beta, gamma = computeLengthsAndAngles(modeller.topology.getPeriodicBoxVectors())
psf.setBox(a * unit.nanometer, b * unit.nanometer, c * unit.nanometer, alpha * unit.radian, beta * unit.radian, gamma * unit.radian)
parameters = app.CharmmParameterSet("toppar/top_all36_prot.rtf", "toppar/par_all36m_prot.prm", "toppar/toppar_water_ions.str")
system = psf.createSystem(
    parameters,
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.2 * unit.nanometer,
    switchDistance=1.0 * unit.nanometer,
    constraints=app.HBonds,
)
integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picosecond)
integrator.setRandomNumberSeed(SEED)
simulation = app.Simulation(psf.topology, system, integrator, mm.Platform.getPlatformByName("CPU"))
simulation.context.setPositions(app.PDBFile("trp-cage.pdb").positions)
began = time.perf_counter()
simulation.minimizeEnergy(maxIterations=500)
print(f"OpenMM: minimised in {time.perf_counter() - began:.0f} s", flush=True)
simulation.context.setVelocitiesToTemperature(300 * unit.kelvin, SEED)
simulation.reporters.append(app.DCDReporter("trp-cage.dcd", 500))
began = time.perf_counter()
simulation.step(2500)
print(f"OpenMM: run in {time.perf_counter() - began:.0f} s", flush=True)
print(psf.topology.getNumAtoms(), "atoms,", residues["W"], "waters,", residues["I"], "ions")
