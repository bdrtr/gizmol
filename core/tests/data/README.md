# Test data

Entries from the Protein Data Bank, downloaded from RCSB PDB (`https://files.rcsb.org/download/`)
on 2026-12-10. Data in the PDB archive is free of all copyright restrictions (CC0 1.0).

| file | entry |
|---|---|
| `1crn.pdb`, `1crn.cif` | 1CRN, crambin (Teeter, M. M., 1984): 327 atoms, three disulfides |
| `1bna.pdb` | 1BNA, the Drew–Dickerson dodecamer (Drew, H. R. et al., 1981): B-DNA, two strands of 12 nucleotides, 80 waters |

The same entry in two formats: `tests/entries.rs` checks that both read alike.
