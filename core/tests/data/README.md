# Test data

Entries from the Protein Data Bank, downloaded from RCSB PDB (`https://files.rcsb.org/download/`, the
BinaryCIF file from `https://models.rcsb.org/`) on 2026-12-10 and 11. Data in the PDB archive is free of
all copyright restrictions (CC0 1.0).

| file | entry |
|---|---|
| `1crn.pdb`, `1crn.cif`, `1crn.bcif.gz` | 1CRN, crambin (Teeter, M. M., 1984): 327 atoms, three disulfides |
| `1bna.pdb` | 1BNA, the Drew–Dickerson dodecamer (Drew, H. R. et al., 1981): B-DNA, two strands of 12 nucleotides, 80 waters |
| `1ejg_19-27.pdb` | 1EJG, crambin at 0.54 Å (Jelsch, C. et al., 2000), residues 19 to 27 alone: four of them in several conformations, two of those as two kinds of residue |

The same entry in three formats: `tests/entries.rs` checks that all read alike.
