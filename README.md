![PoreMS](https://raw.githubusercontent.com/PoreMS/PoreMS/main/docs/source/_static/logo_text_sub.svg)

---

[![PyPI Version](https://img.shields.io/pypi/v/porems?label=PyPI)](https://pypi.org/project/porems/)
[![CI](https://img.shields.io/github/actions/workflow/status/PoreMS/PoreMS/ci.yml?branch=main&label=CI)](https://github.com/PoreMS/PoreMS/actions/workflows/ci.yml)
[![Docs](https://img.shields.io/github/actions/workflow/status/PoreMS/PoreMS/docs.yml?branch=main&label=docs)](https://porems.github.io/PoreMS/)
[![CodeQL](https://img.shields.io/github/actions/workflow/status/PoreMS/PoreMS/codeql.yml?branch=main&label=CodeQL)](https://github.com/PoreMS/PoreMS/actions/workflows/codeql.yml)
[![codecov](https://img.shields.io/codecov/c/github/PoreMS/PoreMS/main?label=coverage)](https://codecov.io/gh/PoreMS/PoreMS)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14028652.svg)](https://doi.org/10.5281/zenodo.14028652)
[![Python](https://img.shields.io/badge/python-3.12%2B-blue)](https://www.python.org/)
[![License: GPLv3](https://img.shields.io/github/license/PoreMS/PoreMS)](LICENSE)

<!-- start elevator-pitch -->

PoreMS is a Python package that generates pore structures for molecular
simulations. A silica block is carved into the desired pore geometry, the
surface is saturated with silanol groups and siloxane bridges, and molecules can
be attached to it in a targeted manner. The operating principle is described in
**Kraus et al.**, Molecular Simulation, 2021
(doi:[10.1080/08927022.2020.1871478](https://doi.org/10.1080/08927022.2020.1871478)).
Features include:

- **Pore geometries** from crystalline β-cristobalite or an amorphous silica block
    * cylindrical, slit, capsule and conical pores
    * multi-channel pores and pores composed of several shapes
- **Surface chemistry** with a target silanol concentration, siloxane bridges and
  the attachment of arbitrary molecules on the inner and outer surface
- **Molecule construction** from scratch or from structure files, with a library
  of generic molecules
- **Output** of the structure as GRO, PDB, XYZ or LAMMPS file together with the
  GROMACS topology, and a pore description file for
  [PoreSim](https://github.com/PoreMS/PoreSim) and
  [PoreAna](https://github.com/PoreMS/PoreAna)
- **Pore properties** such as diameter, roughness, surface, volume and surface
  allocation, as table, plain text or LaTeX

<!-- end elevator-pitch -->

<img src="https://raw.githubusercontent.com/PoreMS/PoreMS/main/docs/source/images/pore.svg" alt="Functionalised cylindrical silica pore" width="60%">

## Installation

<!-- start installation -->

PoreMS targets Python 3.12 or 3.13

```bash
python -m pip install porems
```

To install the current development version directly from GitHub instead:

```bash
python -m pip install git+https://github.com/PoreMS/PoreMS.git
```

<!-- end installation -->

## Usage

A detailed usage guide can be found in the
[documentation](https://porems.github.io/PoreMS/). It gives further information
on

- [Generating molecules](https://porems.github.io/PoreMS/molecule.html)
- [Generating pores](https://porems.github.io/PoreMS/pore.html)
- [Shape examples](https://porems.github.io/PoreMS/shape_examples.html)
- [A simulation workflow with GROMACS](https://porems.github.io/PoreMS/workflow.html)
- [API reference](https://porems.github.io/PoreMS/api.html)

## PoreMS App

A browser-based interface for PoreMS is available at
[github.com/PoreMS/PoreMS-App](https://github.com/PoreMS/PoreMS-App). It provides
a step-by-step wizard for configuring the pore geometry, attaching surface
molecules and downloading a GROMACS-ready structure, without Python scripting.

## Development

PoreMS development takes place on GitHub:
[github.com/PoreMS/PoreMS](https://github.com/PoreMS/PoreMS). Please submit any
reproducible bugs you encounter to the
[issue tracker](https://github.com/PoreMS/PoreMS/issues).

The project uses [uv](https://docs.astral.sh/uv/) for environment and dependency
management:

```bash
uv sync --group dev          # create the environment with the test tools
uv run pytest                # run the test suite
uv run pytest -m "not slow"  # ... without the slow integration tests
uv run pytest --cov          # ... with a coverage report
uv run ruff check            # lint
uv run ruff format           # format
```

The generation speed benchmarks are deselected by default:

```bash
uv run pytest -m bench                         # wall-clock benchmarks
uv run python tests/bench_compare.py           # local build vs latest PyPI release
uv run python tests/bench_compare.py --quick   # smaller subset, faster run
```

To build the documentation locally:

```bash
uv sync --group docs
uv run sphinx-build -b html docs/source docs/build
```

## Citation

When citing PoreMS please use the following: **Kraus et al., Molecular
Simulation, 2021, DOI:
[10.1080/08927022.2020.1871478](https://doi.org/10.1080/08927022.2020.1871478)**

Additionally, to ensure reproducibility of the generated pore systems, please cite
the [Zenodo DOI](https://doi.org/10.5281/zenodo.14028652) of the PoreMS version you
used. The metadata in [`CITATION.cff`](CITATION.cff) drives GitHub's "Cite this
repository" button.

## Published Work
* Rautenbach et al., 2026. Mesoporous confinement enables activity boost in cooperative asymmetric catalysis in analogy to enzymes. ACS Catalysis, doi:[doi.org/10.1021/acscatal.6c01499](https://doi.org/10.1021/acscatal.6c01499)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-5388](https://doi.org/10.18419/DARUS-5388)
* Bhattacharya et al., 2026. Ethylene oligomerization under confinement using supported Cr(ii) and Cr(iii) catalysts. Catalysis Science & Technology, doi:[doi.org/10.1039/d5cy01483b](https://doi.org/10.1039/d5cy01483b)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-5511](https://doi.org/10.18419/DARUS-5511)
* Wimmer et al., 2026. Palladium Hydride Catalysts Confined in Silica Mesopores: Effects on Catalytic Enyne Cyclization. Organometallics, doi:[doi.org/10.1021/acs.organomet.6c00033](https://doi.org/10.1021/acs.organomet.6c00033)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-5129](https://doi.org/10.18419/DARUS-5129)
* Probst et al., 2025. Ring-Expansion Metathesis Polymerization under Confinement. Journal of the American Chemical Society, doi:[doi.org/10.1021/jacs.4c18171](https://doi.org/10.1021/jacs.4c18171)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-4537](https://doi.org/10.18419/DARUS-4537)
* Högler et al., 2024. Influence of Ionic Liquid Film Thickness and Flow Rate on Macrocyclization Efficiency and Selectivity in Supported Ionic Liquid-Liquid Phase Catalysis. Chemistry – A European Journal, doi:[doi.org/10.1002/chem.202403237](https://doi.org/10.1002/chem.202403237)
  - Data-Repository: doi:[10.18419/DARUS-4063](https://doi.org/10.18419/DARUS-4063)
* Nguyen et al., 2024. Effects of Surfaces and Confinement on Formic Acid Dehydrogenation Catalyzed by an Immobilized Ru–H Complex: Insights from Molecular Simulation and Neutron Scattering. ACS Catalysis, doi:[doi.org/10.1021/acscatal.4c02626](https://doi.org/10.1021/acscatal.4c02626)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-3584](https://doi.org/10.18419/DARUS-3584)
* Kraus et al., 2023. Axial Diffusion in Liquid-Saturated Cylindrical Silica Pore Models. The Journal of Physical Chemistry C, doi:[10.1021/acs.jpcc.3c01974](https://doi.org/10.1021/acs.jpcc.3c01974).
  - Data-Repository: doi:[10.18419/darus-3067](https://doi.org/10.18419/darus-3067)
* Kraus and Hansen, 2022. An atomistic view on the uptake of aromatic compounds by cyclodextrin immobilized on mesoporous silica. Adsorption, doi:[10.1007/s10450-022-00356-w](https://doi.org/10.1007/s10450-022-00356-w).
  - Data-Repository: doi:[10.18419/darus-2154](https://doi.org/10.18419/darus-2154)
* Kraus et al., 2021. PoreMS: a software tool for generating silica pore models with user-defined surface functionalisation and pore dimensions. Molecular Simulation, 47(4), pp.306-316, doi:[10.1080/08927022.2020.1871478](https://doi.org/10.1080/08927022.2020.1871478).
  - Data-Repository: doi:[10.18419/darus-1170](https://doi.org/10.18419/darus-1170)
* Ziegler et al., 2021. Confinement Effects for Efficient Macrocyclization Reactions with Supported Cationic Molybdenum Imido Alkylidene N-Heterocyclic Carbene Complexes. ACS Catalysis, 11(18), pp. 11570-11578, doi:[10.1021/acscatal.1c03057](https://doi.org/10.1021/acscatal.1c03057)
  - Data-Repository: doi:[10.18419/darus-1752](https://doi.org/10.18419/darus-1752)
* Kobayashi et al., 2021. Confined Ru-catalysts in a Two-phase Heptane/Ionic Liquid Solution: Modeling Aspects. ChemCatChem, 13(2), pp.739-746, doi:[10.1002/cctc.202001596](https://doi.org/10.1002/cctc.202001596).
  - Data-Repository: doi:[10.18419/darus-1138](https://doi.org/10.18419/darus-1138)
* Ziegler et al., 2019. Olefin Metathesis in Confined Geometries: A Biomimetic Approach toward Selective Macrocyclization. Journal of the American Chemical Society, 141(48), pp.19014-19022, doi:[10.1021/jacs.9b08776](https://doi.org/10.1021/jacs.9b08776).
  - Data-Repository: doi:[10.18419/darus-477](https://doi.org/10.18419/darus-477)

## License

This project is licensed under GPL-3.0-or-later.
