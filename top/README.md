# Initial structures and topologies

Each system directory contains its GROMACS topology, matching force-field includes and index groups. The four conventional MD systems also include their starting coordinates.

## Conventional MD

| System | Starting coordinates | Topology | Supporting files |
| --- | --- | --- | --- |
| [abay](quinone/abay/) | [abay.gro](quinone/abay/abay.gro) | [abay.top](quinone/abay/abay.top) | [toppar/](quinone/abay/toppar/) · [index.ndx](quinone/abay/index.ndx) |
| [a3ay3](quinone/a3ay3/) | [a3ay3.gro](quinone/a3ay3/a3ay3.gro) | [a3ay3.top](quinone/a3ay3/a3ay3.top) | [toppar/](quinone/a3ay3/toppar/) · [index.ndx](quinone/a3ay3/index.ndx) |
| [abolayol](quinol/abolayol/) | [abolayol.gro](quinol/abolayol/abolayol.gro) | [abolayol.top](quinol/abolayol/abolayol.top) | [toppar/](quinol/abolayol/toppar/) · [index.ndx](quinol/abolayol/index.ndx) |
| [a3olay3ol](quinol/a3olay3ol/) | [a3olay3ol.gro](quinol/a3olay3ol/a3olay3ol.gro) | [a3olay3ol.top](quinol/a3olay3ol/a3olay3ol.top) | [toppar/](quinol/a3olay3ol/toppar/) · [index.ndx](quinol/a3olay3ol/index.ndx) |

Each starting structure shares its base name with its topology. Use the `fftkangle` rows in [stages.tsv](../mdp/stages.tsv) with these files.

## String, umbrella sampling and unbiased MD

| System | Topology | Alignment reference | Supporting files |
| --- | --- | --- | --- |
| [UQ](quinone/uq/) | [uq.top](quinone/uq/uq.top) | [reference.pdb](quinone/uq/reference.pdb) | [toppar/](quinone/uq/toppar/) · [index.ndx](quinone/uq/index.ndx) |
| [UQH₂](quinol/uqol/) | [uqol.top](quinol/uqol/uqol.top) | [reference.pdb](quinol/uqol/reference.pdb) | [toppar/](quinol/uqol/toppar/) · [index.ndx](quinol/uqol/index.ndx) |

The reference PDBs define the protein alignment. The equilibrated Q<sub>B</sub> and Q<sub>Y</sub> endpoint coordinates for these two systems are outside this release.

Keep each topology with its own `toppar/` directory. See the [simulation and analysis instructions](../USAGE.md) for the run settings.

## Terms of use

The molecular files retain their original notices and applicable third-party terms. The repository’s MIT and CC BY 4.0 licenses cover the materials listed in [LICENSE](../LICENSE). See the [CHARMM-GUI license](https://www.charmm-gui.org/?doc=license_cgui) and [CHARMM force-field information](https://mackerell.umaryland.edu/charmm_ff.shtml).
