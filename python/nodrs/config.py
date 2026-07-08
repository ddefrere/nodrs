"""Configuration file parsing (IDL ``READ_CONFIG``)."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

_STRING_RE = re.compile(r"""^(['"])(.*)\1$""")


def read_config(cfg_file: str | Path) -> dict[str, Any]:
  """
  Parse a nodrs ``.cfg`` file into a dictionary.

  Mirrors IDL ``READ_CONFIG``:
  - ``;`` starts an inline comment
  - each non-comment line is ``FIELD <whitespace> VALUE``
  - quoted values are strings
  - unquoted comma-separated values become float scalars or arrays
  """
  path = Path(cfg_file)
  if not path.is_file():
    raise FileNotFoundError(f"Config file not found: {path}")

  result: dict[str, Any] = {}
  for raw_line in path.read_text(encoding="utf-8", errors="replace").splitlines():
    line = raw_line.split(";", 1)[0].strip()
    if not line:
      continue

    parts = line.split(None, 1)
    if len(parts) != 2:
      continue

    field, value = parts[0].strip(), parts[1].strip()
    result[field.lower()] = _parse_value(value)

  return result


def _parse_value(value: str) -> Any:
  string_match = _STRING_RE.match(value)
  if string_match:
    return string_match.group(2)

  if "," in value:
    return [float(item.strip()) for item in value.split(",") if item.strip()]

  try:
    if "." in value or "e" in value.lower():
      return float(value)
    return int(value)
  except ValueError:
    return value
