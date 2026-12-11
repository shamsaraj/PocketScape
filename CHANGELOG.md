# Changelog

## 0.4.6 (2026-12-11)

- Phone layout (screens up to 760 px wide): one column with the search on its own row, the 3D viewer first at full width (58% of the screen height) with its toolbar below, then the panels. Cards fold with a tap on their title; Region, Display and Export start folded. After a search the page scrolls to the dataset, after loading back to the viewer. Desktop layout unchanged.
- Start screen: "type one in the Pocket panel" instead of "on the right".

## 0.4.5 (2026-12-07)

- Anonymous usage count on molspur.de: each search (a protein whose PDB entries were found) sends one request to `count.php`, which adds 1 to a daily count in `data/usage.json` (dates and counts only; no IP address, search term or cookie). `GET count.php` returns the total. Not sent from other hosts (local copies, forks). `data/` is closed to direct web access.

## 0.4.4 (2026-12-05)

- Link preview for LinkedIn and other sites: Open Graph tags and a 1200 × 627 preview image (`preview.png`, MR1 Trp91 with 6-formylpterin and 5-hydroxydiclofenac).

## 0.4.3 (2026-12-05)

- Prepared for molspur.de/tools/pocketscape/: logo and "molspur.de" links open in the same tab; `.htaccess` makes browsers revalidate the tool's files (updates show at once).

## 0.4.2 (2026-12-05)

- Per-residue chart: pointing at a cluster dot lists that cluster's structures with their deviation at this residue.
- Tooltips stay inside the window (they flip left of / above the pointer near the edges).
- One entry: separate protein and ligand colours (the colour square is split diagonally when the ligand has its own colour).

## 0.4.1 (2026-12-04)

- 2D ligand panel: one menu item per ligand and entry ("STI · 2HYY_A"); the caption names the entry and links to the ligand and the entry at RCSB.

## 0.4.0 (2026-12-04)

- Display card: representation for all entries: protein (cartoon, lines, sticks, ball and stick), pocket residues (sticks, lines, ball and stick), ligands (default, sticks, ball and stick, lines, spheres). Defaults unchanged.
- One entry: click its colour square in the Objects list to set its own colour and representations (overrides the cluster colour and the Display card).
- 2D ligand panel (toolbar "2D ligand"): SMILES from the PDB Chemical Component Dictionary (RCSB Data API), drawn in the browser with SmilesDrawer (MIT, loaded only when the panel is opened); name, formula, link to RCSB.
- Toolbar: "Cartoon" renamed "Rest of protein" (pocket view); toolbar wraps on narrow screens.

## 0.3.0 (2026-12-04)

- Editable pocket: the residue bar above the viewer (toggle "Residues") lists the pocket residues; click to remove or add, then "Re-cluster". "Back to the automatic set" restores the cutoff-based pocket.
- Sequence bar (toggle "Sequence") for one chosen entry, in UniProt numbering with gaps; click residues to add them to the pocket (pocket mode) or to start a pocket analysis (global mode).
- Click mode "Pocket / Label" for clicks on residues in 3D, in the residue bar and in the sequence.
- Labels: pocket residues, chosen residues or off; optionally on every shown object (capped at 400 labels).
- Per-residue deviation chart (pocket mode): mean deviation of each pocket residue from the ensemble medoid, with per-cluster means; click a bar to label the residue.
- MR1 (Q95460) added to the examples.
- `serve.py` / `start.command`: if PocketScape already runs on the port, just open the browser; if another program uses it, take the next free port.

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
