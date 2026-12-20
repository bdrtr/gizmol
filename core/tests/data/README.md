# Test data

Entries from the Protein Data Bank, downloaded from RCSB PDB (`https://files.rcsb.org/download/`, the
BinaryCIF file from `https://models.rcsb.org/`) on 2026-12-10 and 11. Data in the PDB archive is free of
all copyright restrictions (CC0 1.0).

| file | entry |
|---|---|
| `1crn.pdb`, `1crn.cif`, `1crn.bcif.gz` | 1CRN, crambin (Teeter, M. M., 1984): 327 atoms, three disulfides |
| `1bna.pdb` | 1BNA, the Drew–Dickerson dodecamer (Drew, H. R. et al., 1981): B-DNA, two strands of 12 nucleotides, 80 waters |
| `1ejg_19-27.pdb` | 1EJG, crambin at 0.54 Å (Jelsch, C. et al., 2000), residues 19 to 27 alone: four of them in several conformations, two of those as two kinds of residue |
| `3d11_glycan.pdb` | 3D11, the Nipah virus's G glycoprotein (Xu, K. et al., 2008), residues 304 to 308 of chain A and the five sugars on the third of them |
| `1axm_heparin.pdb` | 1AXM, a dimer of fibroblast growth factor joined by heparin (DiGabriele, A. D. et al., 1998), the first two sugars of the heparin |

The same entry in three formats: `tests/entries.rs` checks that all read alike.

`uniprot/P01542.json` is not UniProt's: it is written for the tests in the shape of an entry of UniProt's as JSON
(`rest.uniprot.org/uniprotkb/P01542.json`), with crambin's disulfides and its two variants as they are, a binding
site that it has not, and a region without a beginning, which UniProt writes of other proteins.

`pdbe/1crn-mappings.json` is not PDBe's either: it has the shape of its answer to `mappings/1crn`, with crambin's
family in Pfam as it is, and its one domain of CATH's cut in two for the tests, the first of them in two pieces.

`wwpdb/1crn_validation.xml` is no report of the wwPDB's: it is written for the tests as its reports are, of four
residues of crambin, with what a report can say of one: a fit, clashes, odd angles, a second conformation, an
insertion code, a second model.

`crystals/rutile.cif` is rutile as a crystal's CIF has it, written for the tests: the cell and the two atoms of
Baur's refinement (1956), the sixteen operations of P 4₂/m n m, and a block before it that is not the crystal.

`molden/water.molden` is written for the tests in Molden's format, as quantum chemistry programs write it: water,
with one mode in which nothing moves, its bend, and a stretch that is made imaginary here.
