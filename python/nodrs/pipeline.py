"""High-level pipeline orchestration (IDL ``LBTI_DRS`` skeleton)."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from nodrs.config import read_config
from nodrs.constants import get_prm
from nodrs.instrument import get_cnf
from nodrs.paths import cfg_path, data_path_for_date, declare_path


@dataclass(slots=True)
class PipelineOptions:
  """User-facing options mirroring the main IDL keywords."""

  date: str
  cfg_file: str
  data_path: Path | None = None
  renew: bool = False
  skip_adi: bool | None = None
  skip_flx: bool | None = None
  skip_null: bool | None = None
  skip_red: bool | None = None
  verbose: int = 1
  plot: bool = False
  log_file: bool = False
  no_multi: bool = False
  no_save: bool = False


@dataclass(slots=True)
class PipelineContext:
  """Runtime state assembled before reduction steps run."""

  options: PipelineOptions
  prm: Any
  drs: dict[str, Any]
  cnf: Any
  pth: Any
  date_obs: str
  data_path: Path
  stages: list[str] = field(default_factory=list)


def _format_date_obs(date_yymmdd: str) -> str:
  if len(date_yymmdd) != 6 or not date_yymmdd.isdigit():
    raise ValueError('date must be six digits in "yymmdd" format')
  return f"20{date_yymmdd[0:2]}-{date_yymmdd[2:4]}-{date_yymmdd[4:6]}"


def _apply_skip_overrides(drs: dict[str, Any], options: PipelineOptions) -> dict[str, Any]:
  updated = dict(drs)
  for key, value in (
    ("skip_adi", options.skip_adi),
    ("skip_flx", options.skip_flx),
    ("skip_null", options.skip_null),
    ("skip_red", options.skip_red),
  ):
    if value is not None:
      updated[key] = int(value)
  return updated


def build_context(options: PipelineOptions) -> PipelineContext:
  """Load config, paths, and constants for a reduction run."""
  drs = read_config(cfg_path(options.cfg_file))
  instrum = "nomic" if drs.get("nomic", 0) else "lmircam"
  if drs.get("lmircam", 0):
    instrum = "lmircam"

  path_file = str(drs.get("path_file", "path.cfg"))
  pth = declare_path(instrum=instrum, path_file=path_file)
  drs = _apply_skip_overrides(drs, options)

  lambda_cen = drs.get("lambda_cen") or None
  bandwidth = drs.get("bandwidth") or None
  if lambda_cen == 0:
    lambda_cen = None
  if bandwidth == 0:
    bandwidth = None

  cnf = get_cnf(instrum, lambda_cen=lambda_cen, bandwidth=bandwidth)
  date_obs = _format_date_obs(options.date)
  data_path = options.data_path or data_path_for_date(pth, options.date)

  return PipelineContext(
    options=options,
    prm=get_prm(),
    drs=drs,
    cnf=cnf,
    pth=pth,
    date_obs=date_obs,
    data_path=data_path,
  )


def run_lbti_drs(options: PipelineOptions) -> PipelineContext:
  """
  Entry point for the Python nodrs pipeline.

  Phase 1 (current): configuration bootstrap and staged execution plan.
  Upcoming phases port IDL modules in this order for speed and validation:

  1. masterlog + FITS I/O (vectorized, memmap, optional parallel nod reads)
  2. L0 calibration (dark/flat/BPM) with NumPy broadcasting
  3. image reduction and background subtraction (nod-parallel workers)
  4. flux extraction (aperture photometry via NumPy/Numba)
  5. null computation (GRIP integration path for NSC)
  """
  ctx = build_context(options)

  if ctx.options.verbose > 0:
    print(
      f"nodrs-py {ctx.drs.get('dir_label', '')} | date={ctx.date_obs} | "
      f"instrument={ctx.cnf.instrum} | data={ctx.data_path}"
    )

  if ctx.drs.get("skip_red", 0):
    ctx.stages.append("restore_l0")
  else:
    ctx.stages.extend(["masterlog", "imgcal", "imgred", "imgbck"])

  if not ctx.drs.get("skip_flx", 0):
    ctx.stages.append("img2flx")

  if not ctx.drs.get("skip_null", 0):
    ctx.stages.append("flx2null")

  if not ctx.drs.get("skip_adi", 1):
    ctx.stages.append("adi")

  if ctx.options.verbose > 0:
    print("Planned stages:", ", ".join(ctx.stages))
    print("Note: stage implementations are being ported from IDL; only bootstrap is active.")

  return ctx
