# Protocol and provenance

Supply the [local systems](README.md#obtain-or-rebuild-the-systems) and run `python3 prepare_mdp.py` before preparing simulations. The public release contains the settings and workflow. The molecular inputs in this protocol refer to the original local study systems.

Paths are relative to this repository. Coordinates and path centers are in nm, time is in ps, and the force constants in the window tables are in kJ mol⁻¹ nm⁻². The GROMACS input and PLUMED files define the actual parameters. All example commands below default to a dry run. Append `--mode run` only when the upstream tasks have finished.

## 1. Conventional MD

| System | Ligand | Sites tracked in distance analysis | Preparation after equilibration |
| --- | --- | --- | --- |
| `abay` | UQ | Q<sub>B</sub> and Q<sub>Y</sub> | 8 release steps for fftkangle, 4 for standard |
| `a3ay3` | UQ | Q<sub>3</sub> | 4 release steps |
| `abolayol` | UQH₂ | Q<sub>B</sub> and Q<sub>Y</sub> | 8 release steps for fftkangle, 4 for standard |
| `a3olay3ol` | UQH₂ | Q<sub>3</sub> | 4 release steps |

The table identifies the ligands tracked in the conventional distance analysis. Other ligand copies are present. The topology molecule list and GRO file specify every ligand present in the dimer. `fftkangle` matches the conventional distance traces identified in the plotting inputs. `standard` matches the separate hydrogen-bond and head-group interaction analyses. Do not interchange their topologies or combine the two datasets as equivalent replicas.

For each system, series and replica (1–3), follow the corresponding `stages.tsv` in order. The source column identifies the preceding structure. Position restraints use the original reference structure when indicated. Index groups are supplied during preparation. Both equilibration sequences include a step numbered 6 in the source scripts, so `eq1_06` and `eq2_06` are distinct stages. Each later segment starts with the previous final GRO, including its velocities. The ten production segments use the same MDP. Replicas share settings except for the archived overrides in `conventional/abay/fftkangle/r3/` in [the recorded settings](mdp_settings.json) for release steps 5–8.

```sh
python3 simulate.py conventional abay --series fftkangle --replica 1 --stage min
python3 simulate.py conventional abay --series fftkangle --replica 1 --stage eq1_01
python3 simulate.py conventional abay --series fftkangle --replica 1 --stage md01
```

The last example requires all previous stages. The two conventional UQH₂ structures contain a POPC exclusion spanning 1.490 nm before minimization. Only these minimizations use the original allowance of one warning. Inspect the warning and minimize before proceeding. Never start equilibration or production directly from those structures. See [validation](VALIDATION.md).

## 2. String method

Use either `uq` or `uqh2` consistently. Both pathway systems have separate starting coordinates and parameters from the conventional systems. The moving collective variable is a three-dimensional ligand-head center of mass after protein alignment. The QB and QY labels select the corresponding ligand copy. The PLUMED atom selections and the weighted reference PDB are species-specific.

### Generate the first restrained images

1. From each of `qb.gro.gz` and `qy.gro.gz`, run the 51 successive segments numbered 0–50 in `string/<species>/smd/`. Each is 1 ns. Its PLUMED file defines the target and restraint. Segment 0 uses the endpoint structure. Later segments use the preceding final GRO.
2. For i1–i32, read `restraint/frames.tsv`. It records the direction, segment and time derived from the archived selected-frame names. The helper extracts the full system from the new XTC with `gmx trjconv -dump` and group 0, then runs the 10 ns restrained stage with the image-specific PLUMED file. Using the same time in a new trajectory need not give the original configuration. This preserves the historical frame-selection schedule.
3. The resulting structures seed the first iteration. `paths/mfep0.dat` contains the two fixed endpoints and the 32 initial restraint centers. Only internal images have swarms.

```sh
python3 simulate.py smd uq --side qb --segment 0
python3 simulate.py smd uq --side qy --segment 0
python3 simulate.py restraint uq --image 1
```

### Iterate

The driver uses a new work tree. The portable basename `md` replaces historical job-specific names such as `swarms` and `prod`. The following order is required for each iteration t from 1 to 200.

1. For each internal image i, run `pre` for 30 ps at the target in path t−1. A template and the center rounded to three decimals generate the input. Iteration 1 starts from the corresponding restrained structure. Later ones use the restart map from the preceding update.
2. Run `swarm` for members 1–32 independently from the prepared structure. Each member generates velocities and propagates for 10 ps. PLUMED writes the initial and final head positions to `COM_POSITION`.
3. Run `update` once after all members of all internal images finish. Preserve the preceding swarm structures until the next preparation has read them. Use a fresh work root for a separate policy or independent run.

```sh
python3 simulate.py pre uq --iteration 1 --image 1
python3 simulate.py swarm uq --iteration 1 --image 1 --member 1
python3 simulate.py update uq --iteration 1
```

| Path indices, inclusive | UQ internal images | Last UQ QB image | UQH₂ internal images | Last UQH₂ QB image |
| --- | ---: | ---: | ---: | ---: |
| 0–49 | 32 | 15 | 32 | 15 |
| 50–99 | 24 | 13 | 29 | 13 |
| 100–149 | 21 | 12 | 28 | 13 |
| 150–200 | 20 | 12 | 28 | 13 |

For path k these assignments apply to the simulations of iteration k+1. The initial split follows the restraint inputs. Intermediate splits were reconstructed by propagating labels through retained indices. The final splits and all 48 final internal-image restraint inputs were checked against iteration 200. The full historical first-iteration template set was unavailable. The driver uses the archived working 30 ps and 10 ps settings throughout.

### Two ways to generate restart maps

**New path with the study's pruning schedule.** By default, `update` averages the 32 final positions of each image, fixes the two endpoints, and redistributes the points at equal arc length. At updates 50, 100 and 150 it applies the recorded retained indices and redistributes again. These choices reconstruct the archived point counts. A fully adaptive new optimization may retain different images. The historical UQ input before pruning at update 150 equals saved path 100. The default driver uses the newly computed path at that step. This distinction is relevant when comparing new pathways with the study.

**Follow the archived targets.** Use `--archived` on every `update` to read the saved path at that step. This reproduces the sequence of target centers while regenerating molecular configurations. It still requires the new swarm trajectories. In both modes, the next image starts from the swarm endpoint nearest its target among members of the same image. At pruning steps the search spans all internal images. The driver stores the selected parent and member in `update/next.tsv`.

Preserved numerical routines in [path_cleaning.py](string/path_cleaning.py) support independent inspection of greedy pruning, including the drift criterion. [check_pruning.py](string/check_pruning.py) compares the retained indices and redistributed paths against all six archived decisions using the available drift summaries. The fixed schedule in the driver is a deliberate choice for matching the historical dimensions.

The stored `mfep_last40.dat` is the arithmetic mean over paths **160 through 200 inclusive (41 paths)**. The driver writes a separate mean of the regenerated paths at update 200. The shipped umbrella potentials always use the archived centers and recorded swarm-member labels. Reoptimizing the umbrella locations for a newly estimated path would define a different calculation.

## 3. Umbrella sampling

Each `windows.tsv` lists every replica and preparation. The `start` field is either a prepared endpoint or an image/member pair from iteration 200. The columns `pre`, `sample` and `extension` point to the actual PLUMED inputs. Identical files share one filename based on their contents. Each task stages the correct reference as `reference.pdb`.

For each row, run `us-pre` for 250 ps. For rows with `use_for_fes=1`, run `us` for 5 ns followed by `extend` for another 5 ns. The latter uses `us.mdp` and the preceding final GRO including velocities, following the recovered extension scripts. The two separate output directories avoid collisions when both files are named COLVAR. A fresh time origin may appear in the second segment.

```sh
python3 simulate.py us-pre uq --replica 1 --window i1_3
python3 simulate.py us uq --replica 1 --window i1_3
python3 simulate.py extend uq --replica 1 --window i1_3
```

- UQ has 37 selected windows per replica. The re-sampled `i1_3` represents i1 in the free energy calculation, and `i2_inter2` replaces `i2_inter`. The original `i1` is retained for preparation only. The production force constants are 1,000, 4,000 or 16,000 kJ mol⁻¹ nm⁻².
- UQH₂ has 30 base windows and five intermediate windows at i2, i7, i11, i16 and i27 per replica. Their production force constant is 1,000 kJ mol⁻¹ nm⁻².
- The extension conditions were checked for all 216 selected runs. The UQH₂ base-window replica 3 uses the final rerun input. The tables exclude unused exploratory windows.

## 4. Unbiased MD and observation

Launch `unbiased` using the pre-equilibrated structure of the base image, before either 5 ns umbrella segment. Keep the velocities from preparation. There is no umbrella potential during the 50 ns production trajectory. The optional `observe` step uses GROMACS rerun with the archived PLUMED definitions and writes the aligned head positions from the stored XTC.

```sh
python3 simulate.py us-pre uq --replica 1 --window i1
python3 simulate.py unbiased uq --replica 1 --image 1
python3 simulate.py observe uq --replica 1 --image 1
```

The [UQ starts](unbiased/uq/starts.tsv) cover i0–i21. The [UQH₂ starts](unbiased/uqh2/starts.tsv) cover i0–i29. For UQH₂ i13–i29, replicas 2 and 3 share the same starting coordinates and velocities from preparation 2. Their stochastic seeds and resulting time series differed. These 17 pairs must not be interpreted as three independent starting configurations per image.

The archived UQ production input was recovered from a separate saved copy. Every explicit MDP field was checked against all 66 processed parameter files for the analyzed trajectories. The UQH₂ production input was checked against all 90 corresponding files. This supports regeneration of the recorded settings. Random seeds and the microscopic trajectories can vary between runs.
