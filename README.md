# PocketScape

Pocket conformations across the PDB. PocketScape collects every PDB structure of one protein, superposes them in UniProt numbering and clusters them by conformation: globally, and around any pocket you pick by clicking a ligand or residue. Runs entirely in the browser.

[![PocketScape: MR1 Trp91 in the 6-formylpterin (4GUP) and 5-hydroxydiclofenac (5U72) complexes, superposed](preview.png)](https://molspur.de/tools/pocketscape/)

**Try it:** https://molspur.de/tools/pocketscape/ · https://molspur.de · Version: see `VERSION` and `CHANGELOG.md`.

![PocketScape with MR1 (Q95460): 160 chains from 89 entries, the pocket edited to Lys65, Trp91 and Arg116, two structures shown](screenshot.png)

*MR1 (Q95460): 160 chains from 89 PDB entries, clustered on a hand-edited pocket (Lys65, Trp91, Arg116). Shown: 4GUP_C with 6-formylpterin (teal) and 5U72_C with 5-hydroxydiclofenac (orange); Trp91 changes its position with the ligand.*

## Run it locally

Requires Python 3 (only to serve the files; all computation runs in the browser).

`count.php` is the anonymous usage counter used on molspur.de (one +1 per search, dates and counts only). The app only calls it when served from molspur.de, so local copies and forks never send anything; you can delete it when hosting PocketScape yourself.

```bash
python3 serve.py          # opens http://localhost:8765
```

On a Mac you can also double-click `start.command` in Finder.

Opening `index.html` directly from disk does not work: browsers block Web Workers and ES modules on `file://`.

## How to use it

1. **Search** a UniProt accession (`P00519`), a PDB ID (`2HYY`; its chain becomes the reference) or a gene name (`ABL1`).
2. **Filter** by method, resolution and number of entries (best resolution first), then **Load**. Files come from RCSB PDB and are cached in the browser (IndexedDB), so the second load is fast.
3. **Global clusters.** Each chain is one object (`2HYY_A`, `2HYY_B`, …). The default region is the best-covered domain; drag on the coverage track to choose another. Chains are superposed on the common core Cα (iterative fit, outliers > 2 Å rejected, PyMOL-style). Pairwise Cα RMSD over the common core → average-linkage clustering, cut with the slider. ★ = cluster representative (medoid).
4. **Pocket clusters.** Click a ligand or residue in 3D, or type `STI`, `T315`, `315` or `2HYY_A:STI`. Residues within 6 Å (UniProt numbering) define the pocket; chains are re-clustered on the heavy-atom RMSD of those residues (fit on pocket backbone, symmetric side chains matched; chains with < 60 % of the pocket left out). Only the pocket residues and pocket ligands of the selected objects are shown.
   Edit the pocket by hand in the residue bar or the sequence bar (click mode "Edit pocket"), then "Re-cluster". The per-residue chart shows which residues differ between clusters (deviation from the ensemble medoid, mean per cluster). Labels: pocket residues, chosen residues (click mode "Label") or off, on the first or on every shown object.
   **Display**: representations for all entries in the Display card; for one entry, click its colour square in the Objects list (own colour and representations). "2D ligand" in the toolbar shows the 2D structure of a ligand (SMILES from the PDB Chemical Component Dictionary, drawn with SmilesDrawer).
5. **Export**: clusters CSV, RMSD matrix CSV, image, and a PyMOL script that fetches the same chains, applies the same superposition and groups/colours them by cluster.

## Method notes

- Residue correspondence comes from the SIFTS mapping (RCSB `rcsb_polymer_entity_align`), so mutants, tags and different numbering schemes line up on UniProt numbers.
- Only the first model is used (NMR), first alternate location, no hydrogens or waters.
- A ligand belongs to a chain object if any of its atoms is within 4.5 Å of that chain.
- Pocket RMSD: residues present in both chains; for a mutated position only backbone + Cβ are compared. Phe/Tyr/Asp/Glu/Arg terminal atoms are matched in the order that gives the lower deviation.
- Missing residues lower the number of compared atoms; check the pocket completeness column before interpreting small clusters.

## Layout

```
index.html, css/app.css      page
js/main.js                   UI controller
js/worker.js                 Web Worker: downloads + all computation
js/rcsb.js                   UniProt / RCSB Search / RCSB Data (GraphQL) / file download + cache
js/cif.js                    mmCIF atom_site reader
js/analysis.js               chains, mapping, superposition, pocket analysis, PDB writer
js/geom.js                   optimal superposition (Horn quaternion)
js/cluster.js                UPGMA (NN-chain), tree cut, medoids, MDS
js/viewer.js                 3Dmol.js wrapper
js/plots.js                  coverage track, heatmap, MDS map
lib/3Dmol-min.js             3Dmol.js 2.5.5 (BSD-3-Clause), vendored
tests/                       Node engine test + headless-Chrome UI test (fixtures not in the repo)
```

## Tests

```bash
node tests/engine.test.mjs /path/to/fixtures       # entities.json + rcsb_pdb/*.cif
python3 tests/ui_test.py /path/to/fixtures out/     # needs playwright + Chrome, app served on :8765
```

## Versioning

Semantic versioning (`MAJOR.MINOR.PATCH`). Bump `VERSION`, `js/version.js` and `CHANGELOG.md` together, commit, then tag: `git tag -a v0.2.0 -m "v0.2.0"`.

## Licence

Copyright 2026 Jamal Shamsara. Licensed under the [Apache License 2.0](LICENSE); see [NOTICE](NOTICE).
The MolSpur name and logo are not covered by the licence.

Bundled third-party code: 3Dmol.js (BSD-3-Clause, `lib/3Dmol-LICENSE.txt`), SmilesDrawer (MIT, `lib/smiles-drawer-LICENSE.md`), Red Hat fonts (SIL OFL 1.1, `fonts/OFL.txt`).
Data at run time: RCSB PDB (CC0 1.0), UniProt (CC BY 4.0).
