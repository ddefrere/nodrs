"""Instrument configuration (IDL ``GET_CNF``)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np

H_PLANCK = 6.6262e-34


@dataclass(frozen=True, slots=True)
class InstrumentConfig:
  instrum: str
  tel_diam: float
  cen_obs: float
  base: float
  lambda_cen: float | Sequence[float]
  bandwidth: float | Sequence[float]
  n_chan: int
  jy2ph: float | Sequence[float]
  nomic: bool
  lmircam: bool
  pix_size: float
  qe: float
  ron: float
  well_det: float
  min_adu: Sequence[float]
  max_adu: Sequence[float]
  adu2e: Sequence[float]
  adu2ph: Sequence[int]
  x_chan: int
  y_chan: int
  psf_rad: float | Sequence[float]
  psf_mas: float | Sequence[float]
  psf_pix: float | Sequence[float]
  psf_fwhm: float | Sequence[float]


def get_cnf(
  instrum: str,
  *,
  lambda_cen: float | Sequence[float] | None = None,
  bandwidth: float | Sequence[float] | None = None,
) -> InstrumentConfig:
  """Return detector and wavelength parameters for NOMIC or LMIRCam."""
  instrum = instrum.lower()
  tel_diam = 8.25
  cen_obs = 0.1 * tel_diam
  base = 14.4

  if instrum != "lmircam":
    lam = 11.1e-6 if lambda_cen is None else lambda_cen
    bw = 2.6e-6 if bandwidth is None else bandwidth
    nomic = True
    lmircam = False
    pix_size = 17.85
    qe = 0.40
    ron = 450.0
    well_det = 1.1e7
    min_adu = (3290.35,)
    max_adu = (10500.0, 14600.0)
    adu2e = (67.0, 670.0, 145.0, 1500.0)
    x_chan = 512
    y_chan = 128
  else:
    lam = 3.5e-6 if lambda_cen is None else lambda_cen
    bw = 2.5e-6 if bandwidth is None else bandwidth
    nomic = False
    lmircam = True
    pix_size = 10.68
    qe = 0.0
    ron = 0.0
    well_det = 1.1e7
    min_adu = (0.0, 0.0)
    max_adu = (10000.0, 48000.0)
    adu2e = (154.0, 1500.0)
    x_chan = 64
    y_chan = 1024

  lam_arr = np.asarray(_as_array(lam), dtype=float)
  bw_arr = np.asarray(_as_array(bw), dtype=float)
  n_chan = len(lam_arr)
  jy2ph = 1e-26 / H_PLANCK * (bw_arr / lam_arr)
  adu2ph = tuple(int(value / qe) if qe else 0 for value in adu2e)

  psf_rad = 1.22 * lam_arr / tel_diam
  psf_mas = psf_rad * 206_264_806.246
  psf_pix = psf_mas / pix_size
  psf_fwhm = 1.028 / 1.22 * psf_pix

  def _scalar_or_list(arr: np.ndarray) -> float | list[float]:
    return float(arr.item()) if arr.size == 1 else arr.tolist()

  return InstrumentConfig(
    instrum=instrum,
    tel_diam=tel_diam,
    cen_obs=cen_obs,
    base=base,
    lambda_cen=lam,
    bandwidth=bw,
    n_chan=n_chan,
    jy2ph=_scalar_or_list(jy2ph),
    nomic=nomic,
    lmircam=lmircam,
    pix_size=pix_size,
    qe=qe,
    ron=ron,
    well_det=well_det,
    min_adu=min_adu,
    max_adu=max_adu,
    adu2e=adu2e,
    adu2ph=adu2ph,
    x_chan=x_chan,
    y_chan=y_chan,
    psf_rad=_scalar_or_list(psf_rad),
    psf_mas=_scalar_or_list(psf_mas),
    psf_pix=_scalar_or_list(psf_pix),
    psf_fwhm=_scalar_or_list(psf_fwhm),
  )


def _as_array(value: float | Sequence[float]) -> list[float]:
  if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
    return [float(v) for v in value]
  return [float(value)]
