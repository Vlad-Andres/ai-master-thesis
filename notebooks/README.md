# Notebooks

The notebooks present each phase: plots, the lattice viewer and the reasoning. The code they run lives in
`src/peptide_al/`; the same functions make up the pipeline (`uv run peptide-al`).

| Notebook | Phase |
|---|---|
| `01-initial-candidates.ipynb` | Initial candidates: design sequences for a target |
| `01b-mutated-attractive-residues.ipynb` | Initial candidates from a folded HIS/TYR pair |
| `02-binding-temperature.ipynb` | Binding temperature for one design |

Run them in VS Code with the repository's `.venv` as the kernel, after:

   ```sh
   uv sync --locked --python 3.13
   ```

Targets are read from `data/targets/`, designs are written to `results/designs/`.
