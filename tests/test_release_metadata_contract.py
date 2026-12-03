"""Contract for release metadata, landing substitution, and licensing.

Positive: the real repository's landing headers render ``v{{ release }}`` and the
CFF/pyproject SPDX license identities agree on ``GPL-3.0-or-later``. Negative: a
hardcoded landing literal or a mismatched CFF license fails.

The ``cffconvert --validate`` leg runs when its console entry point is
available, matching the release workflow invocation.
"""

from __future__ import annotations

import shutil
import subprocess
import sys
import tomllib
from fnmatch import fnmatchcase
from pathlib import Path

import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = REPO_ROOT / ".github" / "scripts"
for _p in (str(REPO_ROOT), str(SCRIPTS)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from _repo_files import require_repo_files  # noqa: E402

require_repo_files(".github/scripts/check_release_versions.py")
import check_release_versions as crv  # noqa: E402


def test_release_checker_passes_on_real_repo(monkeypatch) -> None:
    monkeypatch.setattr(sys, "argv", ["check_release_versions.py"])
    assert crv.main() == 0


def test_real_landing_pages_use_substitution() -> None:
    assert crv._check_landing_pages() == []


def test_real_license_identities_agree_on_gpl3_or_later() -> None:
    assert crv._check_license() == []
    assert crv._cff_license() == "GPL-3.0-or-later"
    assert crv._pyproject_license() == "GPL-3.0-or-later"


def test_hardcoded_landing_literal_fails(tmp_path, monkeypatch) -> None:
    good = tmp_path / "index.md"
    good.write_text("# Docs\n\n*Version: v{{ release }}* — text\n", encoding="utf-8")
    monkeypatch.setattr(crv, "LANDING_PAGES", (good,))
    assert crv._check_landing_pages() == []

    bad = tmp_path / "bad.md"
    bad.write_text("# Docs\n\n*Version: v0.3.3* — text\n", encoding="utf-8")
    monkeypatch.setattr(crv, "LANDING_PAGES", (bad,))
    errors = crv._check_landing_pages()
    assert errors
    assert any("hardcode a version literal" in e for e in errors)


def test_mismatched_cff_license_fails(monkeypatch) -> None:
    monkeypatch.setattr(crv, "_cff_license", lambda: "GPL-3.0")
    errors = crv._check_license()
    assert errors
    assert any("!=" in e for e in errors)


def test_cffconvert_accepts_license_when_available() -> None:
    # Exercise the same console entry point used by the release workflow.
    executable = shutil.which("cffconvert")
    if executable is None:
        assert (
            crv._cff_license()
            == crv._pyproject_license()
            == "GPL-3.0-or-later"
        )
        return
    completed = subprocess.run(
        [executable, "--validate"],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr


def test_pyscf_lower_bound_has_a_cpu_test_job() -> None:
    workflow_path = ".github/workflows/pytest.yml"
    require_repo_files(workflow_path)
    workflow = yaml.load((REPO_ROOT / workflow_path).read_text(), Loader=yaml.BaseLoader)
    job = workflow["jobs"]["pyscf-minimum"]
    pin = job["env"]["PYSCF_VERSION"]
    project = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text())
    for extra in ("dft", "dft-cuda12"):
        pyscf = [req for req in project["project"]["optional-dependencies"][extra] if req.startswith("pyscf")]
        assert pyscf == [f"pyscf>={pin}"]

    assert "pull_request" in workflow["on"]
    assert job["env"]["CUDA_VISIBLE_DEVICES"] == ""
    scripts = "\n".join(step.get("run", "") for step in job["steps"])
    assert 'pyscf==${PYSCF_VERSION}' in scripts
    assert "python -m pytest tests/" in scripts


def test_docs_quality_builds_html_like_deploy() -> None:
    quality_path = ".github/workflows/docs_quality.yml"
    deploy_path = ".github/workflows/docs.yml"
    require_repo_files(quality_path, deploy_path)
    quality = yaml.load((REPO_ROOT / quality_path).read_text(), Loader=yaml.BaseLoader)
    deploy = yaml.load((REPO_ROOT / deploy_path).read_text(), Loader=yaml.BaseLoader)
    assert "pull_request" in quality["on"]
    deployment_scripts = [step.get("run", "") for step in deploy["jobs"]["build"]["steps"]]
    quality_scripts = [
        step.get("run", "")
        for job in quality["jobs"].values()
        for step in job["steps"]
    ]
    install = next(script for script in deployment_scripts if "docs/requirements_docs.txt" in script)
    build = next(script for script in deployment_scripts if "make html" in script)
    assert "-W" in build
    assert install in quality_scripts
    assert build in quality_scripts


def test_wheel_discovery_excludes_hessian_tests_and_keeps_native_sources() -> None:
    project = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text())
    setuptools = project["tool"]["setuptools"]
    discovery = setuptools["packages"]["find"]
    assert any(fnmatchcase("hessian_ff", pattern) for pattern in discovery["include"])
    for name in ("hessian_ff.tests", "hessian_ff.tests.subpackage"):
        assert any(fnmatchcase(name, pattern) for pattern in discovery.get("exclude", []))
    exclusions = setuptools["exclude-package-data"]["hessian_ff"]
    for path in ("tests/test_smoke.py", "tests/subpackage/test_example.py"):
        assert any(fnmatchcase(path, pattern) for pattern in exclusions)
    native_globs = setuptools["package-data"]["hessian_ff"]
    assert any(fnmatchcase("native/Makefile", pattern) for pattern in native_globs)
    sources = list((REPO_ROOT / "hessian_ff").glob("native/*.cpp"))
    assert sources
    assert all(
        any(fnmatchcase(f"native/{source.name}", pattern) for pattern in native_globs)
        for source in sources
    )
