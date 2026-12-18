# RC–LH1 quinone exchange

Simulation inputs and analysis for ubiquinone (UQ, `uq`) and ubiquinol (UQH₂, `uqol`) in the *Rhodobacter sphaeroides* RC–LH1 dimer. The path runs from Q<sub>B</sub> toward Q<sub>Y</sub>. Image numbers start at zero. Coordinates are in nm and times in ps unless stated otherwise.

| Directory | Contents |
| --- | --- |
| [mdp](mdp/) | 74 distinct GROMACS parameter sets shared across systems and stages |
| [plumed](plumed/) | Seven templates and tables for atom selections, targets, force constants and starting states |
| [string](string/) | [Pruning](string/pruning.py) and mean paths for [UQ](string/mfep_uq.dat) and [UQH₂](string/mfep_uqol.dat) |
| [analysis](analysis/) | [MBAR and profile extraction](analysis/mbar.py), [local diffusion](analysis/local_diffusion.py) and [mean first-passage times](analysis/mfpt.py) |

## Molecular inputs

**Keep `topology/` and `structure/` local.** These ignored directories may contain third-party files. Never upload a working-folder archive. The public files omit molecular systems, force fields, trajectory data and scheduler scripts. Obtain the corresponding bundles from an authorized archive when available. To build an independent model, follow the steps below. The original fitted parameters and equilibrated structures cannot be recovered from the public coordinates alone.

1. Start from the biological dimer of [7VOR](https://www.rcsb.org/structure/7VOR) and compare [7VOT](https://www.rcsb.org/structure/7VOT) for ligand placement. Check missing residues, pigments, lipid occupancy, metal coordination and protonation. Keep Q<sub>A</sub> oxidized. Model UQ-10 and neutral UQH₂-10 separately.
2. Review the [CHARMM-GUI terms](https://www.charmm-gui.org/?doc=license_cgui). Obtain [CHARMM parameters](https://mackerell.umaryland.edu/charmm_ff.shtml) under the applicable terms. Use CHARMM36m protein, compatible lipid and ion parameters and TIP3P water. Obtain or independently validate the ligand, cofactor and nonheme iron terms, including fitted angles. [ffTK](https://www.ks.uiuc.edu/Research/vmd/plugins/fftk/) can support parameter fitting.
3. Build a POPC bilayer with [Membrane Builder](https://www.charmm-gui.org/?doc=demo&id=membrane_builder&lesson=2), approximately 25.6 × 25.6 × 14.1 nm with 0.15 M KCl and charge neutralization. Export a matched GROMACS topology, include tree, coordinates and index groups. Check atom order and restraints with `gmx grompp`. Remap every selection if the model changes.

| Local system | Location beneath `topology/` | Starting structure |
| --- | --- | --- |
| Conventional UQ | `quinone/abay`, `quinone/a3ay3` | `structure/<system>.gro.gz` |
| Conventional UQH₂ | `quinol/abolayol`, `quinol/a3olay3ol` | `structure/<system>.gro.gz` |
| Pathways | `quinone/uq`, `quinol/uqol` | Separately prepare equilibrated Q<sub>B</sub> and Q<sub>Y</sub> endpoints for each species |

Each system uses its own `toppar/` and `index.ndx.gz`. Expand compressed files in a separate run directory. Pathway systems use `system.top` and the matching weighted `reference.pdb`. The four pathway endpoint GRO files are outside this compact set.

## Simulation inputs

**Conventional MD.** Follow [stages.tsv](mdp/stages.tsv) in row order for one system and series. Paths in this table are relative to `mdp/`. Select the matching `fftkangle.top` or `standard.top`. These series use different iron parameters. The former supplied the distance traces and the latter the hydrogen-bond and interaction-energy analyses. Use the last GRO from the source stage, retain velocities when continuing, and supply the initial reference and index when flagged. Apply the replica 3 override where present. Each replica has ten successive 50 ns production segments. Minimize before equilibration and inspect any preprocessing warnings.

**PLUMED.** Use GROMACS with PLUMED support. Align the recorded L/M/H unit (atoms 1–13154) to `reference.pdb`. Copy a template into the run directory and replace every applicable token before use.

| Token | Value |
| --- | --- |
| `@ATOMS@` | Comma-separated head-group indices from [heads.tsv](plumed/heads.tsv), matched by species and group. UQH₂ uses the same indices at both endpoints in the archived models. |
| `@XYZ@` | Comma-separated x,y,z center in nm from the corresponding row or current path image |
| `@K@` | Force constant in kJ mol⁻¹ nm⁻² for each Cartesian component. Use the preparation or production column as appropriate. |

**String and pruning.** Run 51 consecutive 1 ns segments per direction using [smd.tsv](plumed/smd.tsv) and `smd.dat`. Select the frames in [restraint.tsv](plumed/restraint.tsv) and restrain each of the 32 internal images for 10 ns with `restraint.dat`. At each update, use `string_pre.dat` for 30 ps at the previous target, then run 32 independent 10 ps members with `swarms.dat`. Average their final positions, fix the endpoints and redistribute along arc length. At updates 50, 100 and 150, prune the raw path and redistribute again.

```sh
python string/pruning.py --path work/mfep_raw50.dat --drift work/swarm_drift_summary50.dat --out results/pruning50
```

The path has three columns. The optional drift file gives a zero-based image index, mean starting xyz and mean displacement xyz. Omitting it permits geometric pruning alone. The script writes retained indices, pruned and resampled paths and a summary. Use the closest swarm endpoint to the next target within the same image, searching all internal images after pruning. The historical UQ raw input at update 150 matched saved path 100. The supplied mean paths average indices **160–200 inclusive** (41 paths) and contain 22 and 30 images.

**Umbrella sampling.** [windows.tsv](plumed/windows.tsv) lists starting endpoints or iteration-200 image/member pairs for each replica. Run `umbrella_pre.dat` for 250 ps. For rows marked `use_for_fes=1`, run `umbrella.dat` twice for 5 ns each, continuing from the previous final GRO. Set the second output to `COLVAR2`. UQ has 37 sampled windows including `i1_3` and `i2_inter2` in place of `i1` and `i2_inter`. UQH₂ has 35. The original UQ `i1` is retained for preparation only.

**Unbiased MD.** Launch 50 ns from each base image's prepared state before umbrella production. Use [unbiased.tsv](plumed/unbiased.tsv) to select the preparation replica and group. Extract head positions by rerunning the saved trajectory with `com_position.dat` at 10 ps frame intervals. UQH₂ replicas 2 and 3 at i13–i29 share preparation 2 coordinates and velocities. Distinct subsequent trajectories do not give three independent initial configurations at those images.

## Analysis

Use Python 3.10 or later and NumPy. MBAR also needs PyMBAR 4 and SciPy. Run from the repository root with fresh output paths. The following commands use UQ data under `work/uq/`. For UQH₂ replace `uq` with `uqol` throughout and set `--start 0 --end 22`.

```sh
python -m pip install numpy scipy 'pymbar>=4,<5'
python analysis/mbar.py --species uq --root work/uq --out results/uq/fes
python analysis/local_diffusion.py --path string/mfep_uq.dat --trajectories work/uq --out results/uq/diffusion
python analysis/mfpt.py --path string/mfep_uq.dat --fes results/uq/fes/profile.csv --diffusion results/uq/diffusion/profile.csv --start 20 --end 0 --out results/uq/mfpt.csv
```

**MBAR.** Provide `us_straight_drift_<1–3>/<window>/{COLVAR,COLVAR2}` under the species directory. Each file needs the PLUMED fields `time p.x p.y p.z`. A single numeric suffix is accepted. Resolve ambiguous files before running. The analysis pools replicas within each bias state at 303.15 K, computes unbiased weights and bins positions on a 0.1 nm grid. It writes the populated grid, the overlap matrix in table order and a profile. Each image uses the arithmetic mean of populated voxel free energies in a 3 × 3 × 3 neighborhood. The central curve comes from pooled MBAR. The SEM uses three separate fits, each shifted to its own profile minimum.

**MBAR validation limit.** This is a reconstruction from local window definitions, earlier scripts and archived 10 ns tables. The original final code and raw 10 ns series were unavailable for comparison. The reader assumes two 50,001-frame segments at 0.1 ps intervals, drops the second segment's first frame and takes every tenth frame starting at zero-based index 9. The second clock may restart at zero. Check these assumptions before quantitative reuse. Change `--stride` and `--offset` to change the sampling convention. Profile extraction and SEM were checked against archived data. The full fitting workflow was tested on synthetic samples.

**Local diffusion.** Provide `transition_<1–3>/i<image>/COM_POSITION` with time in ps and aligned xyz in nm. Within each trajectory, assign each time origin to the nearest image without a distance cutoff. Project displacements onto the normalized sum of the neighboring unit segment vectors, using one-sided tangents at the endpoints. Within each replica, pool origins across launch images and fit the sample variance at 10–100 ps through zero. Half the slope gives the parallel diffusion coefficient in nm²/ns. The output reports the mean and SEM over three replicas.

**MFPT.** The script linearly interpolates free energy (kcal/mol) and diffusion along the physical arc length. It integrates the one-dimensional Smoluchowski first-passage expression in both directions with a reflecting start and absorbing target. Each result covers only the selected interval. It excludes other steps of quinone exchange.

## Citation and licenses

Cite the repository using [CITATION.cff](CITATION.cff) and identify the version used. [MIT](LICENSES/MIT.txt) covers the scripts, PLUMED templates and repository configuration. [CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers the study's numerical settings, paths, tables and documentation. See [LICENSE](LICENSE) for attribution and the scope of each license. Third-party terms still apply to molecular inputs.
