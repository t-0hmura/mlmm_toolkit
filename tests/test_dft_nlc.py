from pathlib import Path

import pytest
import yaml
from click.testing import CliRunner

from _repo_files import require_repo_files
from mlmm.cli import cli


def test_dft_honors_explicit_nlc_disable(tmp_path, monkeypatch):
    pytest.importorskip("pyscf")
    from pyscf.dft import rks

    initialize = rks.RKS.__init__

    def init_with_small_grid(self, *args, **kwargs):
        initialize(self, *args, **kwargs)
        self.nlcgrids.level = 0

    monkeypatch.setattr(rks.RKS, "__init__", init_with_small_grid)
    require_repo_files("tests/smoke")
    fixtures = Path(__file__).parent / "smoke"

    def calculate(nlc, output):
        config = tmp_path / f"{output.name}.yaml"
        config.write_text(yaml.safe_dump({"dft": {"pyscf": {"mf": nlc}}}))
        result = CliRunner().invoke(cli, [
            "dft", "-i", str(fixtures / "r_complex_layered.pdb"),
            "--parm", str(fixtures / "p_complex.parm7"), "--model-indices", "16-19",
            "-q", "0", "-m", "1", "--engine", "cpu", "--dft-nprocs", "2",
            "--func-basis", "wb97m-v/sto-3g", "--grid-level", "0",
            "--no-embedcharge", "--no-convert-files", "--config", str(config), "-o", str(output),
        ])
        assert result.exit_code == 0, result.output + repr(result.exception)
        return yaml.safe_load((output / "result.yaml").read_text())["energy"]["hartree"]

    default = calculate({}, tmp_path / "default")
    enabled = calculate({"nlc": "vv10"}, tmp_path / "enabled")
    disabled = calculate({"nlc": 0}, tmp_path / "disabled")
    assert default == pytest.approx(enabled, abs=1e-10, rel=0.0)
    assert abs(default - disabled) > 1e-5
