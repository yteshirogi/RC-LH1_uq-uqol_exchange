# RC–LH1 ubiquinone/ubiquinol exchange

Simulation inputs and analysis scripts for ubiquinone (UQ) and ubiquinol (UQH₂) exchange in the *Rhodobacter sphaeroides* RC–LH1 complex.

## Contents

| Directory | Contents |
| --- | --- |
| [top/](top/) | Starting structures, GROMACS topologies, force-field includes, index groups and alignment references |
| [mdp/](mdp/) | GROMACS parameters for conventional MD, string calculations, umbrella sampling and unbiased MD |
| [plumed/](plumed/) | PLUMED templates, atom selections and window definitions |
| [string/](string/) | Path pruning and mean UQ and UQH₂ pathways |
| [analysis/](analysis/) | MBAR free-energy profiles, local diffusion coefficients and mean first-passage times |

[Simulation and analysis instructions](USAGE.md) · [Citation](CITATION.cff)

## License

[MIT](LICENSES/MIT.txt) covers code, PLUMED templates and repository configuration. [CC BY 4.0](LICENSES/CC-BY-4.0.txt) covers numerical settings, paths, tables and documentation. The [molecular inputs](top/) retain their respective terms. See [LICENSE](LICENSE) for details.
