from pathlib import Path

import pytest

from nodrs.config import read_config
from nodrs.instrument import get_cnf
from nodrs.paths import cfg_path, declare_path, repo_root
from nodrs.pipeline import PipelineOptions, build_context


def test_repo_root_points_at_cfg():
  root = repo_root()
  assert (root / "cfg" / "hosts.cfg").is_file()
  assert (root / "main" / "lbti_drs.pro").is_file()


def test_read_hosts_cfg():
  cfg = read_config(cfg_path("hosts.cfg"))
  assert cfg["nomic"] == 1
  assert cfg["skip_null"] == 0
  assert cfg["aper_rad"] == [4, 8, 13, 19, 26, 34, 43, 53]


def test_get_cnf_nomic_psf():
  cnf = get_cnf("nomic")
  assert cnf.nomic is True
  assert cnf.psf_fwhm == pytest.approx(1.028 / 1.22 * (1.22 * 11.1e-6 / 8.25 * 206_264_806.246 / 17.85))


def test_declare_path_uses_repo_fallback():
  pth = declare_path("nomic")
  assert pth.input_path == repo_root() / "input"
  assert pth.l1fits_path == pth.result_path / "l1_fits"


def test_build_context_hosts():
  ctx = build_context(PipelineOptions(date="130524", cfg_file="hosts.cfg"))
  assert ctx.date_obs == "2013-05-24"
  assert ctx.cnf.instrum == "nomic"
  assert isinstance(ctx.data_path, Path)
