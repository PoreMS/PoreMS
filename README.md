<img src="https://github.com/PoreMS/PoreMS/blob/main/docs/source/_static/logo_text_sub.svg" width="60%">

--------------------------------------

[![PyPI Version](https://img.shields.io/badge/PyPI-1.0.0-orange)](https://pypi.org/project/porems/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://github.com/PoreMS/PoreMS/blob/main/LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.14028652.svg)](https://doi.org/10.5281/zenodo.14028652)
[![Build Status](https://github.com/PoreMS/PoreMS/actions/workflows/workflow.yml/badge.svg)](https://github.com/PoreMS/PoreMS/actions/workflows/workflow.yml)
[![codecov](https://codecov.io/gh/PoreMS/PoreMS/branch/main/graph/badge.svg)](https://codecov.io/gh/PoreMS/PoreMS)

## Documentation

Online documentation is available at [porems.github.io/PoreMS](https://porems.github.io/PoreMS/).

<img src="https://github.com/PoreMS/PoreMS/blob/main/docs/source/images/pore.svg" width="60%">

The docs include tutorials for generating [molecules](https://porems.github.io/PoreMS/molecule.html) and [pores](https://porems.github.io/PoreMS/pore.html), and a full [API reference](https://porems.github.io/PoreMS/api.html). Visit [workflow](https://porems.github.io/PoreMS/workflow.html) for an example simulation setup with GROMACS.

## PoreMS App

A browser-based interface for PoreMS is available at [github.com/PoreMS/PoreMS-App](https://github.com/PoreMS/PoreMS-App).
It provides a step-by-step wizard for configuring pore geometry, attaching surface molecules, and downloading a GROMACS-ready structure — no Python scripting required.

## Dependencies

PoreMS requires Python 3.12+.

Installation requires [numpy](https://numpy.org/), [scipy](https://scipy.org/), [pandas](https://pandas.pydata.org/), [matplotlib](https://matplotlib.org/), and [pyyaml](https://pyyaml.org/).


## Installation

The latest stable release (and older versions) can be installed from PyPI:

    pip install porems

You may instead want to use the development version from Github:

    pip install git+https://github.com/PoreMS/PoreMS.git#egg=porems

Or download the repository and install in the top directory via:

    pip install .


## Testing

Install in editable mode with test dependencies:

    pip install -e ".[dev]"

Then run the tests:

    pytest tests/test_unit.py          # fast unit tests
    pytest tests/test_integration.py   # full integration tests (slow)
    pytest -m bench                    # generation speed benchmarks

To compare generation speed against a specific PyPI release:

    python tests/bench_compare.py              # local build vs latest PyPI (0.3.0)
    python tests/bench_compare.py --pypi 0.3.0  # pin a specific PyPI version
    python tests/bench_compare.py --quick       # smaller subset, faster run


## Development

PoreMS development takes place on Github: [www.github.com/PoreMS/PoreMS](https://github.com/PoreMS/PoreMS)

Please submit any reproducible bugs you encounter to the [issue tracker](https://github.com/PoreMS/PoreMS/issues).


## How to Cite PoreMS

When citing PoreMS please use the following: **Kraus et al., Molecular Simulation, 2021, DOI: [10.1080/08927022.2020.1871478](https://doi.org/10.1080/08927022.2020.1871478)**

Additionally, to ensure reproducibility of the generated pore systems, please cite the **Zenodo DOI** corresponding to the used PoreMS version. (Current DOI is listed in the badges.)

## Published Work
* Rautenbach et al., 2026. Mesoporous confinement enables activity boost in cooperative asymmetric catalysis in analogy to enzymes. ACS Catalysis, doi:[doi.org/10.1021/acscatal.6c01499](https://doi.org/10.1021/acscatal.6c01499)
  - Data-Repository: doi:[doi.org/10.18419/DARUS-5388](https://doi.org/10.18419/DARUS-5388)
* Bhattacharya etl al., 2026. Ethylene oligomerization under confinement using supported Cr(ii) and Cr(iii) catalysts. Catalysis Science & Technology, doi:[doi.org/10.1039/d5cy01483b](https://doi.org/10.1039/d5cy01483b)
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
