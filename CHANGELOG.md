# Changelog

## 0.2.0 (2026-12-04)

- Renamed from Ensemble Explorer to PocketScape (download cache starts empty once, because its name changed).
- MolSpur tool theme: dark tool bar with logo, Red Hat fonts (bundled, OFL), footer with credits, legal notice and privacy links.
- Viewer background menu: white (default), dark blue, black; the choice is remembered.
- `start.command` launcher for macOS; `ROADMAP.md` with planned features.

## 0.1.0 (2026-12-03)

First local test version.

- Search by UniProt accession, PDB ID or gene name; filters for method, resolution and number of entries.
- Downloads from RCSB PDB with an IndexedDB cache; one object per chain (`XXXX_A`).
- UniProt-numbered residue mapping (SIFTS), coverage track with selectable region.
- Iterative core-Cα superposition, pairwise RMSD, average-linkage clustering with live cut, medoid representatives, RMSD heatmap and MDS map.
- Pocket mode: click or type a ligand/residue, residues within a cutoff, heavy-atom pocket RMSD with symmetric side-chain matching, re-clustering, pocket-only display.
- Exports: clusters CSV, RMSD matrix CSV, PNG, PyMOL script.
