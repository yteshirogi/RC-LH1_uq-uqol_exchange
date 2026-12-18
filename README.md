# RC–LH1 quinone transport simulations

These inputs describe molecular dynamics of ubiquinone (UQ) and ubiquinol (UQH₂) in a membrane-embedded bacterial reaction center–light-harvesting 1 complex. They cover conventional MD, a string method with swarms of trajectories, umbrella sampling and unbiased MD launched from individual images.

**What is included.** This repository provides the study protocols, run settings, PLUMED inputs, numerical paths, window and trajectory mappings, and workflow scripts. It supports offline checks and command planning without a molecular system. To start MD you must supply six prepared systems locally. The 487 system files and 154 original GROMACS run controls are excluded from the public package. The latter can be generated from the recorded settings with the command below.

[Obtain or rebuild the systems](#obtain-or-rebuild-the-systems) · [Protocol](METHODS.md) · [Validation](VALIDATION.md) · [Reuse decisions and sources](REUSE.md) · [Public file checksums](SHA256SUMS) · [Citation](#how-to-cite) · [Licenses](#licenses)

> **For maintainers.** A working folder can contain private files ignored by Git. Do not upload the working folder, a Finder archive of it, or a CHARMM-GUI job archive. Share only reviewed files listed in `SHA256SUMS` and the checksum file itself. Check the staged contents and history before pushing. Never force-add local inputs.

## Which files do I need?

| Calculation | Directory | Scope |
| --- | --- | --- |
| Prepared systems (local only) | [Inventory](system_files.tsv) | 4 conventional systems and 2 pathway systems, 8 starting GRO files, 6 index files and 10 topologies with their local includes |
| Conventional MD | [conventional](conventional/) | 2 parameter series × 4 systems × 3 replicas, 10 consecutive 50 ns production segments per replica |
| String method | [string](string/) | 2 starting directions per species, 32 restrained internal images initially, 32 swarm members per internal image, 200 updates |
| Umbrella sampling | [UQ](umbrella/uq/windows.tsv) · [UQH₂](umbrella/uqh2/windows.tsv) | 37 and 35 sampled windows per replica, respectively. Each has 250 ps of preparation and two 5 ns production segments |
| Unbiased MD | [UQ](unbiased/uq/starts.tsv) · [UQH₂](unbiased/uqh2/starts.tsv) | 22 and 30 images × 3 trajectories, respectively, 50 ns each |

## Quick start

Use Python 3.10 or later in the repository root. No account, force-field download or MD engine is needed for these steps.

```sh
python3 verify.py
python3 prepare_mdp.py
python3 prepare_mdp.py --check
python3 simulate.py conventional abay --series fftkangle --replica 1 --stage min
python3 simulate.py smd uq --side qb --segment 0
```

The first command verifies the public files and the path and window mappings. The second writes 154 local `.mdp` files from 74 distinct sets of simulation settings in [mdp_settings.json](mdp_settings.json). It preserves existing files and stops on conflicting settings. The third verifies the local controls. Comments, option order and whitespace can differ from the original templates. The final commands only print plans.

For an optional numerical check of the six path-pruning decisions, install NumPy and run `python3 string/check_pruning.py`.

## Obtain or rebuild the systems

### Route A — reproduce the archived inputs

If you have authorized access to the original project, retrieve the six matched system bundles, including both iron parameter variants for conventional MD, from your study archive. Otherwise ask the study authors which files or original build records they can provide under the applicable terms. Availability and permission to share the original inputs have not been established. Do not substitute a generic CHARMM download for those bundles.

[system_files.tsv](system_files.tsv) lists every expected relative path, role, byte count and SHA-256 digest from the study copy. Place the files at those paths, preserving each topology's relative includes. Do not merge the six `toppar` directories. For an unchanged copy run `python3 verify.py --exact` after generating the MDP files. This also runs the local system checks described below. The hashes for compressed files apply to the compressed bytes. Recompressing identical coordinates can change a hash.

### Route B — build an independent model

This route provides a starting point for a **new simulation**. The public structures lack the study-specific modeling decisions, fitted terms, solvent configuration and equilibrated endpoint states. Exact regeneration from these sources alone is not established.

1. **Select the structural model.** Download the dimeric biological assembly in mmCIF format from [7VOR, class 1](https://www.rcsb.org/structure/7VOR) and consult [7VOT, class 2](https://www.rcsb.org/structure/7VOT) for the alternative structure and quinone placement. Compare both with [Cao et al. (2022)](https://doi.org/10.1038/s41467-022-29563-3). Check the two reaction centers, missing residues, termini, protonation, pigments, metal coordination, bound lipids and ligand occupancy against the intended model. The site labels in [Methods](METHODS.md#1-conventional-md) identify the ligands tracked in each analysis. They do not specify all molecules in the dimer.
2. **Obtain compatible parameters.** Review the [CHARMM-GUI terms](https://www.charmm-gui.org/?doc=license_cgui) and use your own authorized access. Obtain original [CHARMM additive files and release information](https://mackerell.umaryland.edu/charmm_ff.shtml) directly from the provider. Use CHARMM36m for protein, the corresponding CHARMM36 lipid and ion terms and CHARMM-compatible TIP3P water. Record the release, patches, conversion software and checksums. See [version evidence](REUSE.md#version-evidence) before choosing a release.
3. **Prepare both redox states.** Keep the Q<sub>A</sub> copies oxidized. Use full-length UQ-10 (`UQ10`) and neutral ubiquinol-10 (`UQOL10`, protonated at O1 and O4) in the appropriate systems. Check the head-group bond orders and charges separately. If validated study parameters are unavailable, generate initial small-molecule parameters from separate, explicit-hydrogen MOL2 structures with correct bond orders through [CGenFF](https://cgenff.com/) under your own terms. Review assigned atom types, charge and bonded-term penalties, refine uncertain terms and validate them against independent reference data. The generated stream files are starting estimates. Neither a generic CGenFF run nor a redox-state name recreates the original parameters.
4. **Resolve custom components before production.** Obtain the validated pigment, cofactor and nonheme iron coordination models where permitted, or fit and validate replacements. For example, [VMD ffTK](https://www-s.ks.uiuc.edu/Research/vmd/plugins/fftk/) supports parameter fitting. Explicitly inspect the coordinated residues and Fe bond and angle terms. The study used distinct `PROABFE2P_fftk*` and `PRAHIFE2P_fftk*` includes for the two reaction centers. Conventional `standard` uses the `_fftk.itp` variants, while `fftkangle` and both pathways use `_fftkangle.itp`. Do not rename one set to impersonate the other. The original fitting targets and all model edits are not recoverable from this package.
5. **Assemble and convert.** Supply the authorized [custom topology and parameter files](https://www.charmm-gui.org/?doc=help&id=custom_ff) and build a POPC membrane with [CHARMM-GUI Membrane Builder](https://www.charmm-gui.org/?doc=demo&id=membrane_builder&lesson=2). Use a starting periodic box of approximately 25.6 × 25.6 × 14.1 nm, TIP3P water and nominal 0.15 M KCl, accounting for system charge. Select GROMACS output or convert the prepared CHARMM PSF/coordinates with the corresponding parameter set using [CHARMM-GUI Force Field Converter](https://www.charmm-gui.org/?doc=faq). Keep the matching include tree. The study UQ topologies reference `toppar/forcefield_ol.itp` and the UQH₂ topologies reference `toppar/forcefield.itp`. Verify their contents and relative paths. File names alone do not establish equivalence.
6. **Prepare the starting states.** For conventional MD, save the assembled, unminimized structure and both compatible topology variants. For each pathway independently prepare and equilibrate Q<sub>B</sub> and Q<sub>Y</sub> endpoints with the intended ligand in place. Include velocities where the run controls continue from an earlier state. Check ligand identity, protein alignment, cell and atom order at both ends. Do not substitute the conventional starting GRO for a pathway endpoint.
7. **Reconstruct selections.** Use `gmx make_ndx` or `gmx select` to build matching index groups. Inspect `tc_grps`, `comm_grps` and every `pull_group*_name` in the generated controls for that system, including `SOLU`, `MEMB`, `SOLV`, `SOLU_MEMB` and site-specific groups such as `U10_O1` and `HSD190_ND1` where used. For each path, create a weighted `reference.pdb` in the same coordinate frame as the path, using the intended L/M/H reaction-center unit and the correct PLUMED fit weights. The original protein selection spans atoms 1–13154. Check the mapping of every ligand-head atom and each ligand copy in the PLUMED files. A changed atom order requires remapping. A changed fit or origin also requires transforming or recomputing the path and umbrella centers. Keep revised protocols in a separate, documented working copy.

### Local layout and composition checks

Create the following layout in the repository root. Compress each GRO and NDX separately with gzip, retaining the exact names below. Keep PDB, TOP and ITP files uncompressed.

```text
systems/
  <abay|a3ay3|abolayol|a3olay3ol>/
    initial.gro.gz   index.ndx.gz   standard.top   fftkangle.top   toppar/
  <uq|uqh2>/
    qb.gro.gz   qy.gro.gz   index.ndx.gz   reference.pdb   system.top   toppar/
```

The following counts describe the archived dimer systems. An independent build may have different counts. Resolve differences before using any archived atom selections.

| Local ID | UQ10 | UQOL10 | POPC | TIP3 | Atoms |
| --- | ---: | ---: | ---: | ---: | ---: |
| `abay` | 4 | 0 | 1375 | 195489 | 867743 |
| `a3ay3` | 5 | 0 | 1375 | 195489 | 867896 |
| `abolayol` | 2 | 2 | 1375 | 195555 | 867945 |
| `a3olay3ol` | 2 | 3 | 1375 | 195555 | 868100 |
| `uq` | 5 | 0 | 1375 | 195489 | 867896 |
| `uqh2` | 2 | 3 | 1370 | 195555 | 867430 |

All six archived systems also contain 64 BCL, 4 BPH, 52 SPO, 2 TSCL, 38 DSPC, 544 POT and 573 CLA molecules or ions.

### Validate before running MD

`python3 verify.py --with-systems` requires all recorded file names and generated controls. It checks the local topology include trees and GRO record counts. It cannot validate chemical equivalence, atom identities, custom parameters, index membership or PLUMED alignment. A different include layout needs its own inventory and validation. A check against the original hashes should not be expected to pass for a new model.

Use [GROMACS preprocessing](https://manual.gromacs.org/2025.4/onlinehelp/gmx-grompp.html) to inspect charges, missing parameters, atom order and restraints for each build. Inspect the resulting processed topology and confirm the ligand centers from PLUMED against the intended structures. Before applying any warning allowance to a rebuilt system, inspect the warning independently. The two archived UQH₂ minimizations used a specific exception described in [Validation](VALIDATION.md). Do not apply it to unrelated warnings.

## Run the workflow

For simulations use GROMACS with a working `mdrun -plumed` interface for the biased stages, swarm observations and trajectory reruns. Specify `--gmx gmx_mpi` or an absolute path if needed. The helper uses the Python standard library, expands compressed inputs in the work directory and runs one task per invocation. Each simulation gets its own output directory. The cluster scheduler, number of processes, accelerators and parallel distribution of independent tasks are left to the user.

| Mode | Effect |
| --- | --- |
| `--mode plan` (default) | Print the proposed commands without writing files. A future swarm parent can be unresolved until the preceding update finishes. |
| `--mode prepare` | Stage inputs and run `grompp` only. The restraint stage also extracts its starting frame. |
| `--mode run` | Prepare and execute one new calculation, or compute one numerical string update. |

For example, to create an initial run input without starting MD, use

```sh
python3 simulate.py conventional abay --series fftkangle --replica 1 --stage min --work work/check --mode prepare
```

Use an empty work root for a new run. Keep the same root for dependent steps. Existing task directories are protected. After a prepare-only check, select a separate work root for production or launch the printed MD command manually in the prepared directory. Use `python3 simulate.py --help` for all options.

**Reproducibility boundary.** This package preserves the input conditions and the study's sampled window definitions. A new simulation generates new microscopic states and may follow a different path. The string setup helper reconstructs missing historical steps and records how the archived image selections enter the calculation. See [the string protocol](METHODS.md#2-string-method) before running large jobs. No published timeseries or free energy estimator is bundled.

## How to cite

If you use these protocols or data in your research, please cite the repository and report the commit you used. GitHub's **Cite this repository** menu uses [CITATION.cff](CITATION.cff) to provide the citation in APA and BibTeX formats.

> Teshirogi, Y., & Terada, T. (2026). *RC–LH1 quinone transport simulations* [Computer software and research data]. GitHub. https://github.com/yteshirogi/RC-LH1_uq-uqol_exchange

Please also cite the structural study, force fields, software and parameter sources you actually use. See the [CHARMM-GUI citation guidance](https://www.charmm-gui.org/?doc=citations) for the relevant modules.

## Licenses

| Material | License |
| --- | --- |
| Python scripts, repository configuration and PLUMED instructions and templates | [MIT](LICENSES/MIT.txt) |
| Numerical paths, pruning results, run settings, tables, documentation and citation metadata | [CC BY 4.0](LICENSES/CC-BY-4.0.txt) |

Use the [file-by-file scope and attribution guidance](LICENSE) to distinguish PLUMED instructions from numerical paths. Both use the `.dat` extension. When sharing CC-licensed material, credit the contributors, retain applicable notices, link to [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and indicate any changes.

These licenses cover the contributors' own material. Separately obtained molecular systems, third-party force fields and external tools remain subject to their own terms. See [REUSE.md](REUSE.md) for details.
