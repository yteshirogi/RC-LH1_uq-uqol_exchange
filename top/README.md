# Initial structures and topologies

Each system directory contains its GROMACS topology, matching force-field includes and index groups. The four conventional MD systems also include their starting coordinates.

## Conventional MD

| System | Starting coordinates | Topologies | Supporting files |
| --- | --- | --- | --- |
| [abay](quinone/abay/) | [abay.gro.gz](quinone/abay/abay.gro.gz) | [fftkangle.top](quinone/abay/fftkangle.top) · [standard.top](quinone/abay/standard.top) | [toppar/](quinone/abay/toppar/) · [index.ndx.gz](quinone/abay/index.ndx.gz) |
| [a3ay3](quinone/a3ay3/) | [a3ay3.gro.gz](quinone/a3ay3/a3ay3.gro.gz) | [fftkangle.top](quinone/a3ay3/fftkangle.top) · [standard.top](quinone/a3ay3/standard.top) | [toppar/](quinone/a3ay3/toppar/) · [index.ndx.gz](quinone/a3ay3/index.ndx.gz) |
| [abolayol](quinol/abolayol/) | [abolayol.gro.gz](quinol/abolayol/abolayol.gro.gz) | [fftkangle.top](quinol/abolayol/fftkangle.top) · [standard.top](quinol/abolayol/standard.top) | [toppar/](quinol/abolayol/toppar/) · [index.ndx.gz](quinol/abolayol/index.ndx.gz) |
| [a3olay3ol](quinol/a3olay3ol/) | [a3olay3ol.gro.gz](quinol/a3olay3ol/a3olay3ol.gro.gz) | [fftkangle.top](quinol/a3olay3ol/fftkangle.top) · [standard.top](quinol/a3olay3ol/standard.top) | [toppar/](quinol/a3olay3ol/toppar/) · [index.ndx.gz](quinol/a3olay3ol/index.ndx.gz) |

Select the topology for the parameter series listed in [stages.tsv](../mdp/stages.tsv). Both series use the same starting coordinates for a given system.

## String, umbrella sampling and unbiased MD

| System | Topology | Alignment reference | Supporting files |
| --- | --- | --- | --- |
| [UQ](quinone/uq/) | [system.top](quinone/uq/system.top) | [reference.pdb](quinone/uq/reference.pdb) | [toppar/](quinone/uq/toppar/) · [index.ndx.gz](quinone/uq/index.ndx.gz) |
| [UQH₂](quinol/uqol/) | [system.top](quinol/uqol/system.top) | [reference.pdb](quinol/uqol/reference.pdb) | [toppar/](quinol/uqol/toppar/) · [index.ndx.gz](quinol/uqol/index.ndx.gz) |

The reference PDBs define the protein alignment. The equilibrated Q<sub>B</sub> and Q<sub>Y</sub> endpoint coordinates for these two systems are outside this release.

Both archived reference PDBs contain 13,154 atom records. The carbonyl carbon of Ser54 in chain M and the iron atom share serial number 5205. Serial 13154 is absent. Check the mapping before using these serials as unique atom identifiers.

Keep each topology with its own `toppar/` directory. See the [simulation and analysis instructions](../USAGE.md) for the run settings.

## Terms of use

The molecular files retain their original notices and applicable third-party terms. The repository’s MIT and CC BY 4.0 licenses cover the materials listed in [LICENSE](../LICENSE). See the [CHARMM-GUI license](https://www.charmm-gui.org/?doc=license_cgui) and [CHARMM force-field information](https://mackerell.umaryland.edu/charmm_ff.shtml).
