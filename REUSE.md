# Redistribution review

Reviewed 18 December 2026. This document records the release decision for this specific collection. For the licenses granted by the contributors, see [LICENSE](LICENSE). This review describes the treatment of third-party materials and is not a legal opinion.

**Decision.** Release the study workflow and protocol data separately from the prepared molecular systems. The public sources below do not establish a blanket permission to republish this mixed collection of converted force-field files, fitted models and CHARMM-GUI outputs. They also do not establish that every generated file is prohibited from redistribution. The exclusions are precautionary.

## Scope of the public package

| Material | Treatment | Basis |
| --- | --- | --- |
| 10 TOP and 441 ITP files | Local only | The file headers identify CHARMM-GUI FF-Converter. The files contain or reference third-party terms and system-specific conversions. A generator credit alone does not establish permission. |
| 20 remaining ITP files | Local only | The `PROABFE2P_fftk*` and `PRAHIFE2P_fftk*` models combine study edits with underlying topology data. No separate grant covering the combined files was verified. |
| 8 compressed GRO, 6 compressed NDX, 2 reference PDB files | Local only | These are prepared system assets, including endpoint states and weighted fit references. Their provenance is mixed. This precaution does not imply that raw structural observations or atom numbers are restricted. |
| 154 original MDPs | Local only | The preparation series shows template ancestry. The repository instead records the simulation options as 74 distinct parameter sets and generates plain controls locally. It contains no original MDP template comments or formatting. |
| Project scripts and PLUMED instructions | [MIT](LICENSES/MIT.txt) | The grant covers original code and input instructions. It does not extend to the external software used to run them. |
| Research data and documentation | [CC BY 4.0](LICENSES/CC-BY-4.0.txt) | The grant covers original documentation and protected contributions to data and compilations. It does not restrict the use of unprotected facts. |

[LICENSE](LICENSE) lists the path patterns for the two categories, including the different uses of `.dat`. [CITATION.cff](CITATION.cff) identifies the repository for scholarly citation.

For the exact file list, see [system_files.tsv](system_files.tsv). For independent acquisition, model preparation and limitations, see the [README](README.md#obtain-or-rebuild-the-systems).

## Sources and interpretation

- **CHARMM-GUI.** The [service license](https://www.charmm-gui.org/?doc=license_cgui) offers free academic and governmental use. Commercial use and collaborations with commercial entities fall outside that offer. The posted text does not explicitly address public mirroring of these GROMACS files. Follow the [citation guidance](https://www.charmm-gui.org/?doc=citations), including the relevant modules, CHARMM and the input generator. Citation does not resolve redistribution rights. Use the [contact page](https://www.charmm-gui.org/?doc=contact) to clarify publication of specific outputs.
- **CHARMM36, CHARMM36m and the CGenFF data files.** The [MacKerell Laboratory distribution page](https://mackerell.umaryland.edu/charmm_ff.shtml) supplies additive force fields and release information. Public download access alone does not establish permission to mirror the converted, modified files here. Distinguish parameter data from the licenses for CHARMM software and the CGenFF assignment program. Check notices accompanying the precise release and port you obtain.
- **CGenFF software and service.** Consult the [academic and commercial access guidance](https://www.charmm-gui.org/?doc=license_cgenff) and [provider](https://cgenff.com/). Under the [SilcsBio Cloud Services Agreement dated 24 January 2024](https://app.cgenff.com/static/media/CGENFF_CSA_V1.06ee2d3b175621510266.pdf), §1(f) defines Results in terms of direct outputs paid for by the customer. Section 8 assigns ownership of Customer Data and those Results to the customer as between the contracting parties. Section 2(c) limits distribution of the service and documentation. It does not impose a general ban on sharing all results. We could not establish which agreement or access route applied to the original assignments, or that every bundled file qualifies as a Result. Customer ownership of particular results does not settle rights in third-party tables or the complete converted topology.
- **Structures.** The [PDB archive policy](https://www.rcsb.org/pages/usage-policy) makes archive data available under CC0. Cite the structure entries and original publication. The deposited structures are distinct from the modeled, solvated and parameterized systems in this study.
- **GitHub.** [GitHub Terms of Service, section D](https://docs.github.com/en/site-policy/github-terms/github-terms-of-service#d-user-generated-content) require contributors to have the necessary rights. Public repositories permit viewing and forking. A repository license cannot confer rights the uploader does not hold. The file-specific grants in [LICENSE](LICENSE) apply only to the rights the contributors can license.

## Version evidence

The local preparation records include CHARMM-GUI GROMACS README versions 3.5 and 3.7. An archived ubiquinol preparation contains a 2022 structure record, the protein parameter filename `par_all36m_prot.prm` and a CGenFF topology header marked 4.6. These are historical clues. They do not identify a complete force-field release for all six systems or prove which contract applied. Installing a current distribution cannot establish historical identity.

## Before expanding the public package

1. Identify the original job, program and force-field versions, accompanying notices, access route, rights holders and any institutional or collaboration restrictions.
2. Obtain confirmation covering the actual filenames and modifications from the relevant providers or rights holders where existing terms are silent. Specify public GitHub hosting, downloads, forks, commercial access, attribution, modifications and any downstream conditions. Preserve the decision with the project records.
3. Keep private inputs outside the public archive. Review tracked paths, staged changes and prior commits as well as ignored files. Git ignore rules do not remove previously committed blobs or protect a manual directory upload. Keep approved notices and update the inventory, checksums and validation record if the scope changes.
