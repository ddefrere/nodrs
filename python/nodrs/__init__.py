"""Python implementation of the LBTI nodrs nulling data reduction pipeline."""

from nodrs.config import read_config
from nodrs.instrument import get_cnf
from nodrs.paths import declare_path, repo_root
from nodrs.pipeline import PipelineOptions, run_lbti_drs

__all__ = [
    "PipelineOptions",
    "declare_path",
    "get_cnf",
    "read_config",
    "repo_root",
    "run_lbti_drs",
]

__version__ = "0.1.0"
