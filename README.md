# nodrs: LBTI nulling data reduction pipeline. See directory "doc" for user manual

## Python port (in progress)

An incremental Python reimplementation lives in `python/nodrs/`. Install and run:

```bash
pip install -e ".[dev]"
pytest
nodrs 130524 hosts.cfg
```

Set `NODRS_ROOT` if the repository is not laid out with `cfg/` and `main/` at the project root.
