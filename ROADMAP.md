# Roadmap / ideas

Not built yet; roughly in order of value.

1. **Docking ensemble export**: save the cluster representatives (medoids) as superposed PDB files for ensemble docking. Links the tool to the virtual-screening service.
2. **What moves between clusters**: per-residue difference strip (which residues/side chains differ between two clusters); automatic kinase labels (DFG in/out, αC in/out).
3. **AlphaFold model** from AlphaFold DB as one more object, to compare predicted vs experimental states.
4. **Own structures**: load in-house crystal structures, docking poses or MD frames; processed only in the browser, nothing uploaded (confidentiality argument for pharma).
5. **Pocket volume** per structure (open/closed, cryptic pockets).
6. Shareable URL with the full state (region, threshold, pocket selection).
7. Peptide chains as "ligands" for pocket definition; biological assemblies / interfaces.
8. Single-file build that also opens by double-clicking index.html (bundle modules, inline the worker).

## Before publishing on molspur.de
- Update datenschutz.html: the visitor's browser contacts RCSB PDB (USA) and UniProt.
- Note: PDBe-KB already shows global conformational clusters per UniProt; the pocket re-clustering on click is what this tool adds.
