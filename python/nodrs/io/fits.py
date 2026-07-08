"""FITS helpers for upcoming I/O port."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
from astropy.io import fits


def read_fits_cube(path: str | Path, memmap: bool = True) -> tuple[np.ndarray, fits.Header]:
  """
  Read a 2D or 3D image cube from FITS.

  Uses memory mapping by default so large LBTI cubes are not fully loaded
  until slices are accessed.
  """
  with fits.open(path, memmap=memmap) as hdul:
    data = np.asarray(hdul[0].data)
    header = hdul[0].header.copy()
  return data, header


def header_value(header: fits.Header, keyword: str, default: Any = None) -> Any:
  """Read a FITS keyword, returning ``default`` when absent."""
  try:
    return header[keyword]
  except KeyError:
    return default
