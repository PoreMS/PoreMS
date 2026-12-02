# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

Planned as 1.0.0.

Pore generation is about twice as fast as in 0.3.0, benchmarked on a 16-core
macOS machine with `python tests/bench_compare.py`:

| Benchmark | v1.0.0 | v0.3.0 | Speedup |
|---|---|---|---|
| BetaCristobalit pattern 4³ | 0.033 s | 0.046 s | **1.4×** |
| BetaCristobalit pattern 8³ | 0.137 s | 0.160 s | **1.2×** |
| PoreCylinder 4 nm | 0.213 s | 1.131 s | **5.3×** |
| PoreCylinder 6 nm | 0.686 s | 1.441 s | **2.1×** |
| PoreCylinder 8 nm | 1.398 s | 1.967 s | **1.4×** |
| PoreSlit 6 nm | 0.676 s | 1.458 s | **2.2×** |
| **Geometric mean** | | | **~2×** |

### Upgrading from 0.3.0

- Python 3.12 or newer is required.
- `Atom` no longer stores a position: `Atom(pos, atom_type, ...)` becomes
  `Atom(atom_type, ...)`, and `Atom.get_pos()` and `Atom.set_pos()` are gone.
  Positions live in the `Molecule` and are read and written with
  `Molecule.pos()` and `Molecule.put()`.
- `Pore.attach()` and `PoreKit.attach()` have a new argument `is_g`, which
  defaults to `True` and so keeps the old behaviour.
- `.obj` files pickled with 0.3.0 can still be loaded.

### Added

- Pore systems and shapes:
  - `PoreCone`, a conical pore whose diameter changes linearly from
    `diam_in` to `diam_out` along the pore axis;
  - `PoreMultiChannel`, *N* parallel cylindrical channels in one
    β-cristobalite block, side by side along x with a given spacing;
  - `Hourglass`, a shape with a cosine radius profile, an analytical volume
    and a numerical surface area, with `is_in()` and `normal()`.
- `is_g` in `Pore.attach()` and `PoreKit.attach()`: with `is_g=False`
  molecules are attached to single (non-geminal) binding sites only.
- `PoreKit.table()` has a `fmt` argument:
  - `fmt="plain"` returns a string with box-drawing characters, section
    headers, aligned columns and the units μmol/m² and nm³;
  - `fmt="latex"` returns a `longtable` environment with booktabs rules,
    indented sub-rows and LaTeX units, ready to include in a paper.
- `Molecule` and `PoreKit` convert objects pickled with 0.3.0 when they are
  loaded (`__setstate__`).
- `__version__` in the `porems` package, read by the build and the docs.
- `CITATION.cff`, which drives GitHub's "Cite this repository" button and
  points to the paper of Kraus et al. (2021) as the preferred citation.
- `docs/DESIGN.md`, documenting the three-colour blue palette of the logo,
  and a new favicon.
- GitHub Actions workflows:
  - `ci.yml`: ruff lint and format check, the test suite with coverage on
    Python 3.12 and 3.13 with upload to Codecov, and a package build checked
    with `twine check`;
  - `docs.yml`: the documentation built with `sphinx-build -W` and deployed to
    GitHub Pages from `main`;
  - `security.yml`: a `pip-audit` of the runtime dependencies on every change
    and weekly;
  - `codeql.yml`: CodeQL code scanning;
  - Dependabot updates for GitHub Actions and uv.
- Tests:
  - `tests/test_unit.py` with fast tests for the utilities, the geometry
    functions, the database, `Atom`, `Molecule`, the generic molecules and
    `Store`;
  - `tests/test_integration.py` with the patterns, `Dice` and `Matrix`, the
    shapes, `Pore` with its exterior surface, `PoreKit` and the cylinder,
    slit, capsule and amorphous pores, `attach_special()` and the table
    formats;
  - `tests/test_bench.py` with wall-clock limits for the pattern generation
    and the pore systems, deselected by default (`pytest -m bench`);
  - `tests/bench_compare.py`, which produced the table above.

  Line and branch coverage together are 92 percent, the bond search in the
  worker processes of `Dice` included.

### Changed

- Speed-up:
  - `geometry.py`: the vector functions (`cross_product`, `length`,
    `dot_product`, `unit`, `angle`, `rotate`) work on plain floats with the
    `math` module instead of NumPy, which saves the NumPy overhead for single
    3D vectors called about 16 000 times per pore; `rotate()` takes a list
    path for single vectors and `numpy.einsum` for arrays;
  - `Molecule` keeps the positions in one NumPy array, and bulk operations do
    without per-atom Python loops;
  - `Molecule.overlap()` uses a SciPy `KDTree` (Chebyshev metric) instead of
    an O(n²) loop;
  - `Dice.find_parallel()` hands a module-level `_find_bond_task()` to
    `starmap()` instead of a bound method, so the `Molecule` is no longer
    pickled for every worker; on single-threaded Unix processes the workers
    are forked and share the memory copy-on-write, on Windows and in tests
    they are spawned;
  - `Dice.find_bond()` checks the pair distances with NumPy broadcasting, with
    the box array computed once in the constructor;
  - `Dice.neighbor()` filters with `n != cube_id` instead of removing a magic
    index with `pop(13)`;
  - `Store.gro()` and `Store.pdb()` collect the lines in a list and write them
    with `writelines`, and `Store.lmp()` looks the atom types up in a dict
    instead of with `list.index()`;
  - `Pore.sites()` tests the exterior oxygens against a set, `Pore.attach()`
    and the siloxane search use a dict instead of `list.index()`, and
    `Pore.prepare()` counts the bound oxygens once per iteration instead of
    twice;
  - `PoreKit.prepare()` checks the sections once per site instead of once per
    shape;
  - nested lists are flattened in linear time instead of with
    `sum(lists, [])`.
- `attach_special()` moved to the `PoreKit` base class and replaces the
  identical copies in `PoreCylinder`, `PoreSlit` and `PoreAmorphCylinder`.
- `diameter()` and `roughness()` of `PoreKit` share the radius calculation in
  `_radii_per_shape()`.
- Functions and methods no longer use mutable default arguments, and the
  classes call `super().__init__()` without arguments.
- Dependencies:
  - `numpy` and `scipy`, which were used but not declared, are dependencies;
  - `matplotlib`, which `porems.shape` imports, is a dependency;
  - `seaborn`, which nothing imports, is no longer one;
  - all dependencies have lower bounds (`matplotlib>=3.8`, `numpy>=1.26`,
    `pandas>=2.0`, `pyyaml>=6.0`, `scipy>=1.11`).
- Packaging moved from `setup.py`, `MANIFEST.in`, `requirements.txt` and
  `pytest.ini` to a single PEP 621 `pyproject.toml`:
  - the version is taken from `porems.__version__`;
  - the licence is declared as the SPDX expression `GPL-3.0-or-later`;
  - test and docs tooling live in the PEP 735 dependency groups `dev` and
    `docs`, resolved with [uv](https://docs.astral.sh/uv/);
  - the pytest, coverage and ruff configuration is part of the file.
- Python 3.12 or newer is required (before: 3.5); 3.12 and 3.13 are tested.
- The code base is formatted with `ruff format` and passes `ruff check` with
  the rule sets E, F, I, UP, B, C4 and RUF.
- Documentation:
  - the sources moved from `docsrc/` to `docs/source/` and were converted
    from reStructuredText to MyST Markdown;
  - the theme is furo, with the brand colours for links and a white plate
    behind the figures in dark mode;
  - the API reference is generated with autosummary;
  - the shape illustrations are SVG instead of PDF, which browsers cannot
    show inline, and the logo is no longer clipped at the top;
  - the start page reuses the introduction of the README and mentions the
    PoreMS App.
- The README has badges for PyPI, CI, docs, CodeQL, coverage, DOI, Python and
  licence, installation, usage and development instructions with uv, and the
  citation.
- The test suite moved from unittest to pytest. It runs from `tests/`
  regardless of the working directory, restores the directory afterwards and
  does not collect the files it writes to `tests/output/`.

### Fixed

- `Pore.amorph()` checked the bond lengths at the old position, so every
  displacement was accepted. The atom is now moved, checked and moved back
  if the bonds leave the accepted range.
- `Cone`: the radius was interpolated over grid indices
  (`r_1 + (r_2 - r_1) / (length - 1) * (z - 1)`), which gave 2.3 nm instead
  of 2 nm at z = 0; it now follows `r_1 + (r_2 - r_1) / length * z`.
- `Cone.normal()` computed the normal with a wrong rotation; it uses the
  cross product now.
- `PoreAmorphCylinder.attach_special()` passed a nonexistent
  `self._normal_in` and failed with an `AttributeError`.
- `PoreKit.attach()`:
  - with several shapes and `shape="all"` (the default), the molecule was
    replaced by the last attached one after the first shape, often a silanol
    placed nearby, so the other shapes got silanols instead of the requested
    groups; the molecules were also counted under the last shape in
    `table()`, and only those of the last shape were added to the sort list;
  - occupied sites were removed from the site list of a shape while
    iterating over it, which left every site after a removed one in the list;
  - `inp="percent"` added the geminal sites of the whole interior to the OH
    groups of every shape, so small shapes got too many groups, and on the
    exterior it raised an `UnboundLocalError`; it now counts the OH groups of
    the free sites of the chosen surface;
  - the shape index was read with `int(shape[-1])`, so `"shape_10"` selected
    shape 0; it is now the number after the last underscore.
- `PoreKit.table()`:
  - failed on pores without siloxane bridges or with sites that were not
    assigned to a shape; missing counts are taken as zero, and the bucket of
    unassigned sites has a name (`_UNASSIGNED_KEY`) instead of the number 20;
  - a bare `except: pass` hid every error; only the expected
    `AttributeError` is caught;
  - the roughness was formatted wrongly.
- `Store.lmp()` numbered the atom types in hash order, so the same structure
  got different atom type ids from run to run.
- `PoreKit.prepare()` checked the sections once for every shape because a
  loop variable was shadowed; the result was the same.
- `pytest` collected `tests/output/test/test.txt` as a doctest and aborted on
  the second run.
- `test_amorph_no_interior_sioh` counted the Si removed by the surface rules
  and the Si of the siloxane bridges as unsaturated and failed at random.

### Removed

- `Atom.get_pos()`, `Atom.set_pos()` and the `pos` argument of `Atom`, see
  *Upgrading from 0.3.0*.
- `setup.py`, `MANIFEST.in`, `requirements.txt`, `pytest.ini`,
  `docs/requirements.txt`, `docs/html.sh` and the template that forced the
  docs into light mode.
- The committed HTML builds of the documentation in `docs/` and
  `docs/v0.3/`; the documentation of an older version is built from its
  release.
- The unittest suite `tests/test_simple.py`, replaced by the pytest suite,
  and `tests/venv.txt`.
- The workflows `workflow.yml` and `lint.yml`, replaced by `ci.yml` and
  `docs.yml`.

## [0.3.0] - 2024-11-02

- Reworked generation methodology for easier shape combination and pattern usage
- Added new alpha-cristobalite pattern
- Generalization of connectivity search
- New Lennard Jones parameter (Coasne, B.; Fourkas, J. T. from 10.1021/jp203831q)

## [0.2.5] - 2021-12-24

- Add properties output in yaml format

## [0.2.4] - 2021-12-21

- Add PoreAmorphCylinder class for amorphous generation
- Rewrite exterior surface site determination - now works independet of exterior surface
- Distance search now takes in a range instead of a distance and error
- Bugfixes and quality of life improvements

## [0.2.3] - 2021-11-11

- Bugfixes and quality of life improvements

## [0.2.2] - 2021-05-05

- System Class: Move duplicate methods of child classes to parent class
- System Class: Remove other output tables except full table
- Slit-Pore: Possibility to add reservoir
- Slit-Pore: Possibility to add siloxan bridges
- Cylinder-Pore: Possibility to remove reservoir
- Capsule-Pore: Possibility to remove reservoir
- Capsule-Pore: Possibility to add siloxan bridges
- Store Class: Add LAMMPS structure storage function

## [0.2.1] - 2021-02-09

- Bugfixes and Improvements
