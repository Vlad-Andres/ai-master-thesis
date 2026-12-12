# Project

Master's thesis, Utrecht University. Student: Vlad Andres. Supervisor: Sanne Abeln.

**Active Learning for High-Affinity Peptide Sequence Design Using Stochastic Binding
Simulations.** The thesis compares machine-learning strategies for proposing peptide
sequences that bind a target, using a coarse-grained lattice Monte Carlo simulator as a
stand-in for laboratory binding experiments. The question is methodological: which model
configuration, active-learning strategy and simulator settings reach good binding energies
in the fewest simulation steps.

Everything here is computational and runs on a toy lattice: residues sit on integer grid
sites, energies are arbitrary simulator units, and the designs are 2D footprints on an
80x80x80 grid. No wet-lab protocol, sequence or product comes out of this repo. The point
of comparison is the learning strategy, not any particular peptide.

`THESIS.md` holds the abstract, the simulator's role as an oracle, and the maths.

## Layout

| Path | What it is |
|---|---|
| `THESIS.md` | Abstract, method notes, formulas |
| `src/peptide_al/` | The Python package: one module per phase, plus the simulator wrapper and viewer |
| `src/peptide_al/paths.py` | Every repository folder the code reads or writes |
| `notebooks/` | Presentation of each phase; they only call `peptide_al` functions |
| `data/targets/` | Target PDBs (hand-made inputs) |
| `results/designs/` | Designs cited in the thesis (tracked) |
| `runs/` | Raw simulator output, regenerable (ignored) |
| `docs/` | Planning notes |
| `simulators/` | Build and run wrappers for both simulators |
| `simulators/external/LatticeWater/` | Submodule, own fork: the `grancan` binary |
| `simulators/external/hb-lattice/` | Submodule: the `hblattice` binary |
| `simulators/visualise/` | The lattice viewer, embedded in notebooks by `src/peptide_al/viewer.py` |
| `papers/` | Reference PDFs |

The lattice model is Abeln, Vendruscolo, Dobson and Frenkel (2014), *A Simple Lattice Model
That Captures Protein Folding, Aggregation and Amyloid Formation*, PLoS ONE 9(1), e85185.

## Running things

The repository root is one `uv` project; the package is installed into `.venv`, so imports
work from any directory. New code goes in `src/peptide_al/`, not in notebook cells.

```sh
uv run ruff check                                  # lint (strict config in pyproject.toml)
uv run mypy                                        # types, strict (config in pyproject.toml)
uv run peptide-al --help                           # the pipeline
```

Rebuilding a simulator after a source change, from `simulators/`:

```sh
make build
make test
```

## Python style

- Explicit, descriptive names even when long (`temp_run_directory`, not `run`;
  `LatticeSite2D`, not `Site`). Function names say what the function does.
- Short paragraphs of statements separated by blank lines; a blank line before every
  `return` and around blocks.
- Wrapping a call that doesn't fit on one line: opening bracket at the end of the line, one
  argument per line indented one level, closing bracket on its own line, no trailing comma.
  Never align arguments under the opening bracket. Calls that fit stay on one line.
- Return type annotations everywhere; dataclasses in `src/peptide_al/structs.py` instead of dicts
  or tuples carrying data.
- Keep existing comments verbatim. Don't add comments or docstrings where a name already
  makes the meaning clear.
- Don't run `ruff format`: it splits the paired simulator flag lists and moves comments onto
  the wrong lines.
