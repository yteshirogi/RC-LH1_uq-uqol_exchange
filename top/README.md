# Starting structures and topologies

Store the starting coordinates and matching topology together in each system directory. The repository distributes this guide only under `top/`. Molecular inputs are excluded from Git because permission to redistribute the third-party files has not been established.

## Local layout

All paths below are relative to `top/`. Each directory also contains its own `toppar/` and `index.ndx.gz`. Preserve the relative include paths when staging a run.

| System directory | Starting coordinates | Topology |
| --- | --- | --- |
| `quinone/abay/` | `abay.gro.gz` | `fftkangle.top` or `standard.top` |
| `quinone/a3ay3/` | `a3ay3.gro.gz` | `fftkangle.top` or `standard.top` |
| `quinol/abolayol/` | `abolayol.gro.gz` | `fftkangle.top` or `standard.top` |
| `quinol/a3olay3ol/` | `a3olay3ol.gro.gz` | `fftkangle.top` or `standard.top` |
| `quinone/uq/` | Separately equilibrated UQ endpoints at Q<sub>B</sub> and Q<sub>Y</sub> | `system.top` |
| `quinol/uqol/` | Separately equilibrated UQH₂ endpoints at Q<sub>B</sub> and Q<sub>Y</sub> | `system.top` |

For conventional MD, select the topology for the series in [stages.tsv](../mdp/stages.tsv). For the two pathway systems, supply the matching weighted `reference.pdb` and prepare the four endpoint structures separately. Expand compressed files in a separate run directory.

## Preparing a system

Use the matched system files from an authorized archive when available. The steps below describe how to build an independent model. Reproducing the original fitted parameters and equilibrated structures requires additional study-specific inputs.

1. Start from the biological dimer of [7VOR](https://www.rcsb.org/structure/7VOR) and compare [7VOT](https://www.rcsb.org/structure/7VOT) for ligand placement. Check missing residues, pigments, lipid occupancy, metal coordination and protonation. Keep Q<sub>A</sub> oxidized. Model UQ-10 and neutral UQH₂-10 separately.
2. Review the [CHARMM-GUI terms](https://www.charmm-gui.org/?doc=license_cgui). Obtain [CHARMM parameters](https://mackerell.umaryland.edu/charmm_ff.shtml) under the applicable terms. Use CHARMM36m protein, compatible lipid and ion parameters and TIP3P water. Obtain or independently validate the ligand, cofactor and nonheme iron terms, including fitted angles. [ffTK](https://www.ks.uiuc.edu/Research/vmd/plugins/fftk/) can support parameter fitting.
3. Build a POPC bilayer with [Membrane Builder](https://www.charmm-gui.org/?doc=demo&id=membrane_builder&lesson=2), approximately 25.6 × 25.6 × 14.1 nm with 0.15 M KCl and charge neutralization. Export a matched GROMACS topology, include tree, coordinates and index groups. Check atom order and restraints with `gmx grompp`. Remap every selection if the model changes.

Continue with the [simulation and analysis instructions](../USAGE.md).
