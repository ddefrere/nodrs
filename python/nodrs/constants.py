"""Physical and astronomical constants (IDL ``GET_PRM``)."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class PhysicalConstants:
  h: float = 6.6262e-34
  c: float = 299_792_458.0
  k: float = 1.3807e-23
  g: float = 6.6725985e-11
  sb: float = 5.6703e-8
  w2jy: float = 1e26
  pi: float = 3.141592653589793
  twopi: float = 6.283185307179586
  m2r: float = 4.848136811e-9
  r2m: float = 206_264_806.246
  m2d: float = 2.7777777777778e-7
  r2d: float = 57.2957795128
  d2r: float = 1.74532925199e-2
  sr2as2: float = 4.25451703e10
  s2day: float = 1.0 / 86400.0
  d2a: float = 0.88622692545
  au: float = 1.4959787e11
  pc: float = 3.0856776e16
  msun: float = 1.9884159e30
  tsun: float = 5777.0
  rsun: float = 6.96e8
  lsun: float = 3.9e26
  day: float = 86400.0
  year: float = 31_558_118.4
  mear: float = 5.9721864e24
  tear: float = 265.0
  rear: float = 6_378_136.6
  lear: float = 1.0
  eear: float = 0.017


def get_prm() -> PhysicalConstants:
  """Return the global physical constants used across the pipeline."""
  return PhysicalConstants()
