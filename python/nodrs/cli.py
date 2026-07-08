"""Command-line interface for nodrs-py."""

from __future__ import annotations

import argparse
from pathlib import Path

from nodrs.pipeline import PipelineOptions, run_lbti_drs


def main(argv: list[str] | None = None) -> int:
  parser = argparse.ArgumentParser(description="LBTI nodrs Python pipeline")
  parser.add_argument("date", help='UT date in yymmdd format, e.g. 130524')
  parser.add_argument("cfg_file", help='Config file name in cfg/, e.g. hosts.cfg')
  parser.add_argument("--data-path", type=Path, default=None, help="Override raw data directory")
  parser.add_argument("--renew", action="store_true", help="Force recomputation of products")
  parser.add_argument("--skip-red", action="store_true", help="Skip image reduction")
  parser.add_argument("--skip-flx", action="store_true", help="Skip flux computation")
  parser.add_argument("--skip-null", action="store_true", help="Skip null computation")
  parser.add_argument("--verbose", type=int, default=1, choices=[0, 1, 2, 3])
  args = parser.parse_args(argv)

  options = PipelineOptions(
    date=args.date,
    cfg_file=args.cfg_file,
    data_path=args.data_path,
    renew=args.renew,
    skip_red=True if args.skip_red else None,
    skip_flx=True if args.skip_flx else None,
    skip_null=True if args.skip_null else None,
    verbose=args.verbose,
  )
  run_lbti_drs(options)
  return 0


if __name__ == "__main__":
  raise SystemExit(main())
