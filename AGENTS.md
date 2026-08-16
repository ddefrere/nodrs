# AGENTS.md

## Cursor Cloud specific instructions

This repo is the LBTI `nodrs` nulling data reduction pipeline. The original code is IDL
(`main/`, `batch/`, `lib/`, `*.pro`); an in-progress Python port lives in `python/nodrs/`
and is the only part that runs here (no IDL interpreter is installed). There is no GUI,
database, or external service — it is a single Python CLI package.

### Environment

- Python dependencies are installed into a project virtualenv at `.venv/` (gitignored).
  The startup update script creates it and runs `pip install -e ".[dev]"`.
- Always invoke tools through the venv, e.g. `.venv/bin/pytest`, `.venv/bin/ruff`,
  `.venv/bin/nodrs`. (Or `source .venv/bin/activate` first.) The system `python3` does not
  have the project dependencies and is PEP 668 externally-managed.
- The editable install exposes the `nodrs` console script (see `[project.scripts]` in
  `pyproject.toml`).

### Lint / test / run

- Lint: `.venv/bin/ruff check python/`. Note: the current tree has pre-existing ruff
  findings; a clean exit is not expected until they are fixed.
- Test: `.venv/bin/pytest` (config in `pyproject.toml`; `testpaths=python/tests`,
  `pythonpath=python`).
- Run: `.venv/bin/nodrs <yymmdd> <cfg_file>`, e.g. `.venv/bin/nodrs 130524 hosts.cfg`.
  Config files live in `cfg/`.

### Gotchas

- The pipeline is at the "bootstrap" phase: `run_lbti_drs` only loads config/paths and
  prints a planned-stage list; the reduction stages are not yet ported, so running the CLI
  does not process real data.
- `python/nodrs/paths.py` locates the repo root by walking up for a dir containing both
  `cfg/` and `main/`, falling back to `results/` and `input/` under the repo when the
  configured LBT data/result mounts are absent. Set `NODRS_ROOT` to override the root if you
  run from an unusual layout. No LBT data mounts exist in this environment, so
  `data_path_for_date` points inside the repo and no raw frames are present.
