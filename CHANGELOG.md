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

### Added

- `PoreCone`: convenience class for conical pores (linearly varying diameter)
- `Hourglass` shape class added to `shape.py` with correct `is_in()` and `normal()` implementations
- `PoreKit.table()`: new `fmt` parameter — `fmt="plain"` returns a Unicode-box styled string (μmol/m², nm³ units; section headers; aligned columns), `fmt="latex"` returns a `longtable` environment (booktabs rules, `\quad`-indented sub-rows, LaTeX math units) suitable for direct inclusion in papers
- `CITATION.cff`, which drives GitHub's "Cite this repository" button.
- CodeQL code scanning and Dependabot updates for GitHub Actions and uv.

### Changed

- `attach_special()` moved to `PoreKit` base class — removed identical duplicate methods from `PoreCylinder`, `PoreSlit`, and `PoreAmorphCylinder`
- Key changes behind the speed-up:
  - `geometry.py`: scalar functions (`cross_product`, `length`, `dot_product`, `unit`, `angle`, `rotate`) rewritten with `math` module and manual formulas — eliminates NumPy Python-layer overhead (`normalize_axis_tuple`, `moveaxis`) for 3D vectors called ~16k times per pore; `rotate()` uses a fast list path for single vectors and NumPy `einsum` for arrays
  - `Dice.find_parallel()`: replaced bound-method `apply_async(self.find_bond, ...)` with module-level `_find_bond_task()` and `starmap()` to avoid pickling the full `Molecule` object per worker; uses `fork` context on single-threaded Unix processes (zero-copy via copy-on-write) with `spawn` fallback on Windows and in test environments
  - `Dice.find_bond()`: vectorized pairwise distance check with NumPy broadcasting; pre-computed `mol_box` array moved to constructor
  - `Dice.neighbor()`: replaced fragile `pop(13)` magic index with explicit `n != cube_id` filter
  - `Molecule`: positions stored as a NumPy array; bulk operations avoid per-atom Python loops
  - `Molecule.overlap()`: replaced O(n²) loop with SciPy `KDTree` (Chebyshev metric)
  - `Store.gro()`, `Store.pdb()`: replaced per-atom string concatenation with list + `writelines`
  - `Store.lmp()`: replaced `list.index()` per atom with pre-built dict for O(1) atom-type lookup
  - `Pore.sites()`: `_oxygen_ex` converted to set for O(1) membership test
  - `Pore.attach()`: pre-built `{si_id: idx}` dict replaces `list.index()` in placement loop
  - `Pore.prepare()`: Counter over bound O atoms computed once per while-iteration, not twice
- Nested lists are flattened in linear time instead of with `sum(lists, [])`,
  and `PoreKit.prepare()` checks the sections once per site instead of once
  per shape.
- Packaging moved from `setup.py`, `MANIFEST.in` and `pytest.ini` to a single
  PEP 621 `pyproject.toml` with the version taken from `porems.__version__`,
  and from `requirements.txt` to PEP 735 dependency groups (`dev`, `docs`)
  resolved with [uv](https://docs.astral.sh/uv/).
- Python 3.12 or newer is required; 3.12 and 3.13 are tested.
- `matplotlib`, which `porems.shape` imports, is a declared dependency;
  `seaborn`, which nothing imports, is no longer one.
- CI runs on uv: ruff lint and format check, the full test suite with
  coverage, a package build with `twine check`, the docs build with
  `sphinx-build -W` and its deployment to GitHub Pages, and a weekly
  `pip-audit` of the runtime dependencies.
- Documentation sources moved from `docs/` to `docs/source/`, the API
  reference is generated with autosummary instead of sphinx-autoapi, and the
  theme is furo with MyST Markdown.
- The code base is formatted with `ruff format` and passes `ruff check`.
- The wall-clock benchmarks in `tests/test_bench.py` are deselected by default;
  run them with `pytest -m bench`.

### Fixed

- `Pore.amorph()`: bond check now correctly evaluates the trial (displaced) position; atoms are tentatively moved, checked, and reverted on rejection — previously the pre-displacement position was always checked, making every displacement pass
- `PoreAmorphCylinder.attach_special()`: removed spurious `self._normal_in` positional argument that did not exist and would raise `AttributeError` at runtime; argument list now matches `Pore.attach()` signature
- `system.py:table()`: bare `except: pass` replaced with `except AttributeError`; magic literal `20` replaced with `_UNASSIGNED_KEY`; `sites_attach_mol[i]["SL"]`/`["SLG"]` accesses use `.get()` with default 0 to guard against incomplete site dictionaries
- `system.py:attach()`: shape index parsing changed from `int(shape[-1])` (broke for indices ≥ 10) to `int(shape.split("_")[1])`
- `Store.lmp()` numbered the atom types in hash order, so the same structure
  gave different atom type ids from run to run.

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
