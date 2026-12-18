# Validation and limits

## Public package

Run `python3 verify.py` from a clean checkout to check public SHA-256 hashes, protocol settings, images, windows and launch mappings. No molecular system is required. Then run `python3 prepare_mdp.py` and `python3 prepare_mdp.py --check`. The 154 sets of per-file options match the original run controls after removing comments and normalizing spacing and option order. They represent 74 distinct configurations. This comparison does not test a new force field.

After [local assembly](README.md#obtain-or-rebuild-the-systems), `python3 verify.py --with-systems` adds the file inventory, topology includes and GRO record checks. Use `python3 verify.py --exact` to require the archived system-file hashes as well. Neither test replaces preprocessing or checking atom selections, charges and the collective variables.

## Historical tests with the original local systems

The following results and [GROMACS test table](validation/grompp.tsv) describe the archived input set before the public exclusions. They do not constitute a test of an independently rebuilt model. File checksums were verified during transfer. Run `python3 string/check_pruning.py` with NumPy for the optional numerical check.

| Check | Result |
| --- | --- |
| System inputs | 8 compressed starting GRO files, 6 index files and 10 complete local topology include trees |
| Conventional MD | 140 MDP files across the two parameter series and four systems, including four replica-specific overrides |
| String method | 201 saved paths per species, 64 initial frame selections and 48 final internal-image targets |
| Pruning | Retained image indices reproduced at all six updates. Resampled coordinates agree with the saved values within 0.000001 nm |
| Path means | Averaging updates 160–200 inclusive reproduces both stored means within 10⁻¹² nm |
| Umbrella sampling | 219 preparations, 216 first segments and 216 matching extensions, with centers and bias constants checked |
| Unbiased MD | 156 launch mappings. Each was checked against the atom count and a sample of the first 32 atomic coordinates at step 0 of the original trajectory |
| Portable workflow | 3,857 command plans and two synthetic hand-off tests (one per species) checked locally |

## GROMACS preprocessing

The 154 distinct MDP file paths all passed local `grompp` tests with GROMACS 2025.4, mixed precision. Two additional tests checked the other pathway endpoint for each species, giving 156 successful input combinations. The [test table](validation/grompp.tsv) identifies the coordinates and any warning allowance used in each check.

These were topology and parameter compatibility checks. For conventional systems, minimization used the supplied starting structure. During the first pass, both UQH₂ starting structures triggered a 1.490 nm exclusion-distance warning for a POPC lipid. Direct tests of subsequent stages on the unminimized structures failed. In the final checks, the four UQH₂ minimization cases used the original single-warning allowance. The later stages were checked with the corresponding archived, minimized coordinates. The maximum exclusion distance after minimization was about 0.58 nm. Those intermediate coordinates are omitted. Regenerate them by running minimization. Do not suppress additional warnings.

The remaining conventional checks used the starting structure as a topology-compatible test configuration. The pathway checks used the prepared endpoint structures. The tests did not reproduce every intermediate state. The command helper was additionally tested in prepare-only mode for a conventional UQH₂ minimization and the first UQ steering segment.

## What remains untested

- No production MD, full sequence of string iterations, or PLUMED-enabled trajectory rerun was performed during packaging. GROMACS preprocessing does not execute PLUMED. Check the PLUMED interface with the chosen build before a large deployment.
- Some original site-specific launchers and initial string templates were unavailable. The portable helper reconstructs their essential operations. It preserves the recorded image count schedule and window definitions. Read [the protocol](METHODS.md) for the reconstructed choices and the distinction between a new path estimate and archived targets.
- The historical workflow starts with prepared all-atom systems. It does not reconstruct model building, ligand parameter fitting or the original random-number streams. Simulations must be assessed statistically. The manuscript figures, MBAR estimator and kinetic analyses have separate data requirements.
