"""One-pass writers give the same bytes as the per-value code they replace."""
from types import SimpleNamespace

import numpy as np
import pytest

from mlmm.core.utils import _iter_plain_xyz_atoms, convert_xyz_to_pdb, xyz_frames_as_read
from mlmm.io.structure_formats import (
    _pdb_coordinate_field,
    _pdb_coordinate_fields,
    render_pdb_coordinate_frames,
)
from mlmm.workflows import freq as freq_mod
from mlmm.workflows import tsopt as tsopt_mod
from mlmm.workflows._microiteration import micro_relaxation_uses_cuda
from pysisyphus.constants import ANG2BOHR, BOHR2ANG
from pysisyphus.xyzloader import make_trj_str, make_xyz_str


def _per_row_xyz_str(atoms, coords, comment=""):
    # make_xyz_str before the one-pass formatting.
    atoms = [a.capitalize() for a in atoms]
    line_fmt = "{:>3s} " + " ".join(["{: 03.8f}"] * 3)
    body = "\n".join([line_fmt.format(a, *xyz) for a, xyz in zip(atoms, coords)])
    return f"{len(atoms)}\n{comment}\n{body}"


def _edge_values():
    ties8 = [k * 1e-8 + 0.5e-8 for k in range(-300, 300)]
    near3 = [k * 1e-3 + 5e-4 + d for k in range(-300, 300) for d in (-5e-9, 0.0, 5e-9)]
    special = [0.0, -0.0, 5e-9, -5e-9, -4e-9, 4.999999995e-9, 1e-320, -1e-320,
               999.9994999, -999.9994999, 9999.9794, 123.4565, -123.4565]
    return np.array(ties8 + near3 + special)


def _coords(seed, n_random=600, scale=40.0):
    rng = np.random.default_rng(seed)
    values = np.concatenate(
        [rng.normal(0.0, scale, 3 * n_random), rng.uniform(-1e-6, 1e-6, 300), _edge_values()]
    )
    return values[: 3 * (len(values) // 3)].reshape(-1, 3)


def _atoms(n, seed=0):
    names = ["C", "h", "N", "O", "S", "CL", "fe", "Zn"]
    return list(np.random.default_rng(seed).choice(names, n))


@pytest.mark.parametrize(
    "convert",
    [
        lambda c: c,
        lambda c: np.clip(c, -1e30, 1e30).astype(np.float32),
        lambda c: np.rint(np.clip(np.nan_to_num(c), -1e6, 1e6)).astype(np.int64),
        lambda c: c.tolist(),
        lambda c: np.hstack([c, c[:, :1]]),  # rows of four values
    ],
    ids=["float64", "float32", "int64", "list", "four-columns"],
)
def test_make_xyz_str_matches_per_row_format(convert):
    coords = _coords(1)
    coords[:3] = [[np.nan, np.inf, -np.inf], [1e300, -1e300, 0.0], [-0.0, -0.0, -0.0]]
    atoms = _atoms(len(coords))
    data = convert(coords)
    assert make_xyz_str(atoms, data, "c") == _per_row_xyz_str(atoms, data, "c")


def test_make_xyz_str_matches_for_empty_and_trajectories():
    assert make_xyz_str([], np.zeros((0, 3))) == _per_row_xyz_str([], np.zeros((0, 3)))
    assert make_xyz_str([], []) == _per_row_xyz_str([], [])
    coords = _coords(2, n_random=50)
    atoms = _atoms(len(coords))
    frames = [coords, coords + 0.1]
    expected = "\n".join(_per_row_xyz_str(atoms, f, c) for f, c in zip(frames, ["a", "b"]))
    assert make_trj_str(atoms, frames, ["a", "b"]) == expected


def test_pdb_coordinate_fields_match_per_value_fields():
    coords = _coords(3, scale=150.0)
    expected = "".join(_pdb_coordinate_field(float(v)) for v in coords.flat)
    assert _pdb_coordinate_fields(coords) == expected
    too_wide = coords.copy()
    too_wide[5, 1] = -1000.0
    with pytest.raises(ValueError, match="fixed-column PDB range"):
        _pdb_coordinate_field(-1000.0)
    with pytest.raises(ValueError, match="fixed-column PDB range"):
        _pdb_coordinate_fields(too_wide)


def _reference_pdb(path, symbols, coords):
    lines = []
    for i, (sym, (x, y, z)) in enumerate(zip(symbols, coords), start=1):
        name = sym.upper()
        lines.append(
            f"ATOM  {i:5d} {name:<4s} RES A{i % 9999:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}          {name:>2s}\n"
        )
    path.write_text("HEADER    golden\n" + "".join(lines) + "TER\nEND\n", encoding="utf-8")


def _render_per_value(ref, frames):
    # render_pdb_coordinate_frames before the one-pass field formatting.
    lines = [
        line
        for line in ref.read_text(encoding="utf-8").splitlines(keepends=True)
        if not (line.startswith(("MODEL", "ENDMDL")) or line.strip() == "END")
    ]
    out = []
    for model, positions in enumerate(frames, start=1):
        if len(frames) > 1:
            out.append(f"MODEL     {model:>4d}\n")
        k = 0
        for line in lines:
            if not line.startswith(("ATOM  ", "HETATM")):
                out.append(line)
                continue
            x, y, z = positions[k]
            out.append(
                line[:30] + _pdb_coordinate_field(x) + _pdb_coordinate_field(y)
                + _pdb_coordinate_field(z) + line[54:]
            )
            k += 1
        if out and not out[-1].endswith("\n"):
            out.append("\n")
        if len(frames) > 1:
            out.append("ENDMDL\n")
    return "".join(out)


@pytest.mark.parametrize("n_frames", [1, 3])
def test_render_matches_per_value_rendering(tmp_path, n_frames):
    coords = _coords(4, n_random=80)
    symbols = [s.capitalize() for s in _atoms(len(coords), seed=4)]
    ref = tmp_path / "ref.pdb"
    _reference_pdb(ref, symbols, np.zeros_like(coords))
    frames = [coords + 0.01 * k for k in range(n_frames)]
    rendered = render_pdb_coordinate_frames(ref, [symbols] * n_frames, frames)
    assert rendered == _render_per_value(ref, frames)


def test_frames_as_read_equal_reading_the_written_file(tmp_path):
    coords = _coords(5, n_random=200)
    coords[:2] = [[-0.0, -4e-9, 4e-9], [-1e-9, 0.0, -0.0]]
    atoms = _atoms(len(coords), seed=5)
    frames = [coords, coords * 1.5, -coords]
    xyz = tmp_path / "t.xyz"
    xyz.write_text("\n".join(_per_row_xyz_str(atoms, f) for f in frames) + "\n")
    symbols, positions = xyz_frames_as_read(atoms, frames)
    read = list(_iter_plain_xyz_atoms(xyz))
    assert symbols == [f.get_chemical_symbols() for f in read]
    for mine, theirs in zip(positions, read):
        assert mine.tobytes() == np.asarray(theirs.get_positions(), dtype=float).tobytes()


def test_frames_as_read_declines_unusual_symbols():
    coords = np.zeros((2, 3))
    assert xyz_frames_as_read(["C", "Q"], [coords]) is None
    assert xyz_frames_as_read(["C", " H"], [coords]) is None
    assert xyz_frames_as_read(["C", "H"], [np.zeros((3, 3))]) is None


def _write_mode_per_line(geom, mode_vec, out_trj, amplitude_ang=0.8, n_frames=20, comment="mode"):
    # The mode trajectory writer before the one-pass formatting.
    ref_ang = geom.coords3d * BOHR2ANG
    mode = mode_vec.reshape(-1, 3).copy()
    mode /= np.linalg.norm(mode)
    with out_trj.open("w", encoding="utf-8") as f:
        for i in range(n_frames):
            phase = np.sin(2.0 * np.pi * i / n_frames)
            coords = ref_ang + phase * amplitude_ang * mode
            f.write(f"{len(geom.atoms)}\n{comment} frame={i+1}/{n_frames}\n")
            for sym, (x, y, z) in zip(geom.atoms, coords):
                f.write(f"{sym:2s} {x: .8f} {y: .8f} {z: .8f}\n")


@pytest.mark.parametrize(
    ("module", "amplitude", "comment"),
    [(freq_mod, 0.8, "mode"), (tsopt_mod, 0.25, "imag mode")],
    ids=["freq", "tsopt"],
)
def test_mode_files_match_writing_and_reading_back(tmp_path, monkeypatch, module, amplitude, comment):
    from pysisyphus.Geometry import Geometry

    monkeypatch.setattr(module, "is_convert_file_enabled", lambda: True)
    # Atoms that the mode leaves still sit within 5e-9 of PDB rounding ties.
    still = _edge_values()[600:1200].reshape(-1, 3)
    coords = np.vstack([still, _coords(6, n_random=100, scale=20.0)[:100]])
    symbols = [s.capitalize() for s in _atoms(len(coords), seed=6)]
    ref = tmp_path / "ref.pdb"
    _reference_pdb(ref, symbols, coords)
    geom = Geometry(symbols, coords.reshape(-1) * ANG2BOHR, coord_type="cart")
    mode = np.random.default_rng(6).normal(size=coords.size)
    mode[: still.size] = 0.0  # frozen atoms do not move
    out_trj, out_pdb = tmp_path / "mode_trj.xyz", tmp_path / "mode.pdb"
    module._write_mode_trj_and_pdb(geom, mode, out_trj, out_pdb, ref_pdb=ref)

    expected_trj = tmp_path / "expected_trj.xyz"
    _write_mode_per_line(geom, mode, expected_trj, amplitude_ang=amplitude, comment=comment)
    assert out_trj.read_bytes() == expected_trj.read_bytes()
    expected_pdb = tmp_path / "expected.pdb"
    convert_xyz_to_pdb(expected_trj, ref, expected_pdb)
    assert out_pdb.read_bytes() == expected_pdb.read_bytes()


def test_convert_with_frames_reports_empty_input(tmp_path):
    ref = tmp_path / "ref.pdb"
    _reference_pdb(ref, ["C"], np.zeros((1, 3)))
    with pytest.raises(ValueError, match="No frames found"):
        convert_xyz_to_pdb(tmp_path / "t.xyz", ref, tmp_path / "o.pdb", frames=([], []))


@pytest.mark.parametrize(
    ("device", "expected"), [("cpu", False), ("cuda", True), (None, True)]
)
def test_micro_cache_clearing_follows_the_mm_device(device, expected):
    backend = SimpleNamespace() if device is None else SimpleNamespace(device=device)
    mm_calc = SimpleNamespace(core=SimpleNamespace(calc_real_low=backend))
    assert micro_relaxation_uses_cuda(mm_calc) is expected
    assert micro_relaxation_uses_cuda(object()) is True
