"""Filesystem layout helpers (IDL ``DECLARE_PATH``)."""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from nodrs.config import read_config


def repo_root() -> Path:
  """Return the repository root (parent of ``cfg/`` and ``python/``)."""
  env_root = os.environ.get("NODRS_ROOT")
  if env_root:
    return Path(env_root).resolve()

  here = Path(__file__).resolve()
  for parent in here.parents:
    if (parent / "cfg").is_dir() and (parent / "main").is_dir():
      return parent
  raise FileNotFoundError("Could not locate nodrs repository root; set NODRS_ROOT.")


def cfg_path(name: str) -> Path:
  return repo_root() / "cfg" / name


@dataclass(frozen=True, slots=True)
class PathConfig:
  sep: str
  root_data: Path
  data_path: Path | None
  bpm_path: Path
  dark_path: Path
  flat_path: Path
  input_path: Path
  pickles_path: Path
  l0fits_path: Path
  l1fits_path: Path
  l2fits_path: Path
  result_path: Path


def _resolve_disk_path(template: str, instrum: str, fallback: Path) -> Path:
  disk_path = template.replace("%instrum", instrum)
  candidate = Path(disk_path).expanduser()
  if candidate.is_dir():
    return candidate
  return fallback


def declare_path(instrum: str, path_file: str = "path.cfg") -> PathConfig:
  """
  Build path structure for a given instrument.

  Falls back to the repository root when configured data/result directories
  are missing, which keeps development and CI usable without LBT mounts.
  """
  root = repo_root()
  pth_cfg = read_config(cfg_path(path_file))
  sep = os.sep

  data_template = str(pth_cfg.get("data_path1", ""))
  data_path = _resolve_disk_path(data_template, instrum, root)
  if not data_path.is_dir() and pth_cfg.get("data_path2"):
    data_path = _resolve_disk_path(str(pth_cfg["data_path2"]), instrum, root)

  result_template = str(pth_cfg.get("result_path1", ""))
  result_path = Path(result_template).expanduser()
  if not result_path.is_dir() and pth_cfg.get("result_path2"):
    result_path = Path(str(pth_cfg["result_path2"])).expanduser()
  if not result_path.is_dir():
    result_path = root / "results"

  instrument_result = result_path / instrum
  input_path = root / "input"
  pickles_path = input_path / "pickles"

  return PathConfig(
    sep=sep,
    root_data=data_path,
    data_path=None,
    bpm_path=instrument_result / "bpm",
    dark_path=instrument_result / "dark",
    flat_path=instrument_result / "flat",
    input_path=input_path,
    pickles_path=pickles_path,
    l0fits_path=instrument_result / "l0_fits",
    l1fits_path=instrument_result / "l1_fits",
    l2fits_path=instrument_result / "l2_fits",
    result_path=instrument_result,
  )


def data_path_for_date(pth: PathConfig, date_yymmdd: str) -> Path:
  """``yymmdd`` date string to raw data directory."""
  return pth.root_data / date_yymmdd
