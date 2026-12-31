"""Regression tests: every bond cut by ``extract`` ends in a kept atom with a link H."""

from __future__ import annotations

import sys

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="mlmm requires Python >= 3.12",
)

# NMET-ALA-ASP-PRO-LYS-GLY-PRO-SER-CYS-GLY-HYP-GLU-ALA-CLYS (ff14SB names), built
# with tleap and minimized in vacuum so that distance-inferred bonds match the topology.
# Columns: resseq, resname, atom, x, y, z.
_PEPTIDE = """\
1 MET N 4.092 4.217 -0.308
1 MET H1 3.649 3.308 -0.248
1 MET H2 4.372 4.382 -1.262
1 MET H3 3.451 4.937 -0.005
1 MET CA 5.278 4.214 0.552
1 MET HA 5.791 5.155 0.430
1 MET CB 4.917 4.084 2.034
1 MET HB2 3.967 3.563 2.155
1 MET HB3 5.688 3.506 2.542
1 MET CG 4.859 5.473 2.690
1 MET HG2 5.436 5.425 3.613
1 MET HG3 5.356 6.197 2.050
1 MET SD 3.228 6.142 3.086
1 MET CE 3.805 7.670 3.892
1 MET HE1 4.303 8.308 3.159
1 MET HE2 2.959 8.206 4.325
1 MET HE3 4.516 7.425 4.685
1 MET C 6.234 3.133 0.091
1 MET O 5.882 1.960 0.150
2 ALA N 7.369 3.554 -0.465
2 ALA H 7.507 4.567 -0.472
2 ALA CA 8.559 2.773 -0.821
2 ALA HA 8.794 2.083 -0.009
2 ALA CB 8.282 1.971 -2.101
2 ALA HB1 8.011 2.650 -2.911
2 ALA HB2 9.180 1.427 -2.388
2 ALA HB3 7.478 1.257 -1.935
2 ALA C 9.732 3.769 -0.973
2 ALA O 10.259 3.981 -2.061
3 ASP N 10.002 4.518 0.100
3 ASP H 9.556 4.250 0.968
3 ASP CA 10.391 5.936 0.021
3 ASP HA 10.148 6.285 -0.983
3 ASP CB 9.495 6.724 0.999
3 ASP HB2 9.895 6.617 2.008
3 ASP HB3 9.478 7.780 0.741
3 ASP CG 8.064 6.198 0.978
3 ASP OD1 7.350 6.420 -0.029
3 ASP OD2 7.720 5.382 1.858
3 ASP C 11.900 6.203 0.253
3 ASP O 12.626 5.304 0.686
4 PRO N 12.399 7.430 -0.025
4 PRO CD 11.670 8.566 -0.573
4 PRO HD2 11.182 9.104 0.242
4 PRO HD3 10.938 8.264 -1.323
4 PRO CG 12.722 9.467 -1.212
4 PRO HG2 12.403 10.509 -1.230
4 PRO HG3 12.950 9.110 -2.217
4 PRO CB 13.928 9.255 -0.303
4 PRO HB2 13.821 9.873 0.591
4 PRO HB3 14.863 9.482 -0.815
4 PRO CA 13.822 7.767 0.058
4 PRO HA 14.342 7.191 -0.708
4 PRO C 14.458 7.472 1.419
4 PRO O 13.962 7.883 2.470
5 LYS N 15.613 6.795 1.393
5 LYS H 15.967 6.505 0.492
5 LYS CA 16.357 6.351 2.575
5 LYS HA 16.187 7.065 3.383
5 LYS CB 15.803 4.978 3.001
5 LYS HB2 14.750 5.096 3.268
5 LYS HB3 15.864 4.288 2.156
5 LYS CG 16.556 4.373 4.193
5 LYS HG2 17.583 4.164 3.892
5 LYS HG3 16.562 5.087 5.018
5 LYS CD 15.928 3.059 4.660
5 LYS HD2 14.914 3.250 5.017
5 LYS HD3 15.893 2.362 3.820
5 LYS CE 16.794 2.483 5.787
5 LYS HE2 17.819 2.378 5.414
5 LYS HE3 16.817 3.205 6.610
5 LYS NZ 16.281 1.174 6.260
5 LYS HZ1 16.273 0.504 5.501
5 LYS HZ2 16.870 0.813 7.000
5 LYS HZ3 15.338 1.271 6.615
5 LYS C 17.860 6.305 2.284
5 LYS O 18.266 5.955 1.181
6 GLY N 18.669 6.609 3.297
6 GLY H 18.246 6.859 4.175
6 GLY CA 20.123 6.423 3.289
6 GLY HA2 20.441 5.945 2.361
6 GLY HA3 20.599 7.402 3.346
6 GLY C 20.618 5.565 4.465
6 GLY O 19.812 4.899 5.127
7 PRO N 21.936 5.574 4.740
7 PRO CD 22.987 6.113 3.889
7 PRO HD2 23.099 7.181 4.081
7 PRO HD3 22.787 5.936 2.832
7 PRO CG 24.253 5.373 4.311
7 PRO HG2 25.152 5.955 4.102
7 PRO HG3 24.296 4.402 3.816
7 PRO CB 24.036 5.183 5.811
7 PRO HB2 24.348 6.091 6.332
7 PRO HB3 24.587 4.322 6.193
7 PRO CA 22.519 4.992 5.950
7 PRO HA 22.289 3.926 5.971
7 PRO C 22.004 5.650 7.243
7 PRO O 21.470 6.756 7.223
8 SER N 22.210 4.980 8.377
8 SER H 22.696 4.094 8.339
8 SER CA 21.978 5.513 9.726
8 SER HA 22.298 6.556 9.755
8 SER CB 20.485 5.469 10.070
8 SER HB2 19.921 6.003 9.302
8 SER HB3 20.145 4.432 10.108
8 SER OG 20.260 6.090 11.320
8 SER HG 19.316 6.203 11.463
8 SER C 22.819 4.731 10.746
8 SER O 23.324 3.656 10.422
9 CYS N 23.002 5.270 11.952
9 CYS H 22.463 6.095 12.190
9 CYS CA 23.817 4.694 13.025
9 CYS HA 23.718 3.607 13.008
9 CYS CB 25.286 5.061 12.754
9 CYS HB2 25.536 4.807 11.722
9 CYS HB3 25.423 6.134 12.900
9 CYS SG 26.396 4.144 13.859
9 CYS HG 27.547 4.691 13.453
9 CYS C 23.326 5.201 14.398
9 CYS O 22.642 6.223 14.469
10 GLY N 23.674 4.509 15.482
10 GLY H 24.294 3.714 15.383
10 GLY CA 23.340 4.900 16.853
10 GLY HA2 23.587 5.952 16.983
10 GLY HA3 22.272 4.767 17.022
10 GLY C 24.112 4.075 17.895
10 GLY O 24.821 3.144 17.512
11 HYP N 24.008 4.409 19.193
11 HYP CD 23.314 5.562 19.750
11 HYP HD22 22.295 5.277 20.021
11 HYP HD23 23.299 6.410 19.064
11 HYP CG 24.098 5.930 21.009
11 HYP HG 23.459 6.410 21.751
11 HYP OD1 25.185 6.776 20.682
11 HYP HD1 24.923 7.696 20.784
11 HYP CB 24.597 4.574 21.512
11 HYP HB2 23.843 4.147 22.179
11 HYP HB3 25.549 4.664 22.037
11 HYP CA 24.736 3.707 20.252
11 HYP HA 25.789 3.649 19.973
11 HYP C 24.205 2.288 20.508
11 HYP O 23.047 1.990 20.228
12 GLU N 25.020 1.454 21.153
12 GLU H 25.935 1.784 21.421
12 GLU CA 24.621 0.171 21.750
12 GLU HA 23.530 0.107 21.766
12 GLU CB 25.158 -0.998 20.892
12 GLU HB2 24.865 -0.836 19.853
12 GLU HB3 26.247 -1.017 20.950
12 GLU CG 24.593 -2.354 21.341
12 GLU HG2 24.897 -2.550 22.367
12 GLU HG3 23.503 -2.302 21.324
12 GLU CD 25.065 -3.546 20.505
12 GLU OE1 24.227 -4.420 20.177
12 GLU OE2 26.290 -3.760 20.348
12 GLU C 25.114 0.123 23.211
12 GLU O 26.056 0.831 23.567
13 ALA N 24.491 -0.701 24.056
13 ALA H 23.761 -1.301 23.700
13 ALA CA 24.946 -1.003 25.413
13 ALA HA 25.987 -0.690 25.519
13 ALA CB 24.104 -0.213 26.420
13 ALA HB1 23.058 -0.509 26.334
13 ALA HB2 24.456 -0.422 27.430
13 ALA HB3 24.203 0.853 26.221
13 ALA C 24.894 -2.520 25.662
13 ALA O 24.054 -3.210 25.079
14 LYS N 25.809 -3.017 26.500
14 LYS H 26.403 -2.376 27.016
14 LYS CA 26.100 -4.427 26.796
14 LYS HA 25.180 -4.986 26.945
14 LYS CB 26.933 -5.033 25.647
14 LYS HB2 27.454 -4.235 25.114
14 LYS HB3 27.699 -5.693 26.061
14 LYS CG 26.076 -5.863 24.682
14 LYS HG2 26.146 -6.912 24.973
14 LYS HG3 25.030 -5.565 24.750
14 LYS CD 26.531 -5.692 23.230
14 LYS HD2 26.263 -4.684 22.905
14 LYS HD3 27.613 -5.819 23.154
14 LYS CE 25.830 -6.730 22.352
14 LYS HE2 26.295 -7.702 22.530
14 LYS HE3 24.780 -6.790 22.654
14 LYS NZ 25.906 -6.365 20.921
14 LYS HZ1 26.570 -5.605 20.757
14 LYS HZ2 26.047 -7.135 20.293
14 LYS HZ3 25.059 -5.860 20.641
14 LYS C 26.859 -4.525 28.120
14 LYS O 27.430 -3.484 28.517
14 LYS OXT 26.840 -5.636 28.687
"""

_RADII = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}
_CAP_BOND = 1.09


def _atom_line(record, serial, name, resname, resseq, xyz, element):
    x, y, z = xyz
    return (
        f"{record:<6}{serial:>5} {name:<4} {resname:>3} A{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{1.00:>6.2f}{0.00:>6.2f}"
        f"          {element:>2}\n"
    )


def _write_peptide(path):
    lines = []
    for serial, row in enumerate(_PEPTIDE.splitlines(), start=1):
        resseq, resname, name, x, y, z = row.split()
        xyz = (float(x), float(y), float(z))
        lines.append(_atom_line("ATOM", serial, name, resname, int(resseq), xyz, name[0]))
    lines.append("TER\n")
    lines.append(_atom_line("HETATM", len(lines), "C1", "LIG", 200, (40.0, 40.0, 40.0), "C"))
    path.write_text("".join(lines) + "END\n", encoding="utf-8")


def _read_model(path):
    """Return ({(resseq, atom): (element, xyz)} for the peptide, [link-H xyz])."""
    atoms, caps = {}, []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        resname = line[17:20].strip()
        if resname == "LKH":
            caps.append(xyz)
        elif resname != "LIG":
            atoms[(int(line[22:26]), line[12:16].strip())] = (line[76:78].strip(), xyz)
    return atoms, caps


def _boundary_defects(source, output, add_linkh=True):
    """List cut bonds that are not closed by a link H on a kept carbon."""
    ref, _ = _read_model(source)
    kept, caps = _read_model(output)
    defects = [f"{key} moved" for key, (_, xyz) in kept.items() if np.linalg.norm(xyz - ref[key][1]) > 1e-3]
    unused = list(range(len(caps)))
    keys = list(ref)
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            (elem_a, xyz_a), (elem_b, xyz_b) = ref[a], ref[b]
            if np.linalg.norm(xyz_a - xyz_b) > 1.15 * (_RADII[elem_a] + _RADII[elem_b]):
                continue
            if (a in kept) == (b in kept):
                continue
            inner, outer = (a, b) if a in kept else (b, a)
            if ref[inner][0] != "C" or ref[outer][0] == "H":
                defects.append(f"{inner}-{outer} cut without a link H")
                continue
            if not add_linkh:
                continue
            vec = ref[outer][1] - ref[inner][1]
            target = ref[inner][1] + _CAP_BOND * vec / np.linalg.norm(vec)
            match = [k for k in unused if np.linalg.norm(caps[k] - target) < 0.01]
            if match:
                unused.remove(match[0])
            else:
                defects.append(f"{inner}-{outer} has no link H")
    defects += [f"link H #{k + 1} closes no cut bond" for k in unused]
    return defects


CASES = {
    "default_contacts": dict(center="A:LYS:5,A:CYS:9", radius=2.6),
    "default_isolated_center": dict(center="A:LYS:5", radius=0.0),
    "exclude_isolated_center": dict(center="A:LYS:5", radius=2.6, exclude_backbone=True),
    "exclude_adjacent_centers": dict(center="A:SER:8,A:CYS:9", radius=2.6, exclude_backbone=True),
    "exclude_pro_neighbors": dict(
        center="A:LIG", selected_resn="A:PRO:4,A:PRO:7", radius=0.0, exclude_backbone=True
    ),
    "default_hyp_neighbor": dict(center="A:LIG", selected_resn="A:HYP:11", radius=0.0),
    "exclude_hyp_neighbor": dict(
        center="A:LIG", selected_resn="A:HYP:11", radius=0.0, exclude_backbone=True
    ),
    "default_terminal_centers": dict(center="A:MET:1,A:LYS:14", radius=0.0),
    "exclude_terminal_centers": dict(center="A:MET:1,A:LYS:14", radius=0.0, exclude_backbone=True),
}


def _extract(tmp_path, n_inputs=1, **options):
    from mlmm.workflows.extract import extract_api

    options.setdefault("add_linkh", True)

    sources = [tmp_path / f"state_{index}.pdb" for index in range(n_inputs)]
    outputs = [tmp_path / f"model_{index}.pdb" for index in range(n_inputs)]
    for source in sources:
        _write_peptide(source)
    result = extract_api(
        [str(path) for path in sources], output=[str(path) for path in outputs], **options
    )
    return sources[0], outputs, result


@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize("case", sorted(CASES))
def test_model_boundary_is_kept_or_capped(tmp_path, case, n_inputs):
    source, outputs, _ = _extract(tmp_path, n_inputs, **CASES[case])
    for output in outputs:
        assert _boundary_defects(source, output) == []


@pytest.mark.parametrize("case", sorted(CASES))
def test_model_reports_no_uncapped_boundary(tmp_path, capsys, case):
    _, _, result = _extract(tmp_path, **CASES[case])
    assert result["uncapped_boundaries"] == []
    assert "outside the carbon cut positions" not in capsys.readouterr().err


def test_pro_n_side_neighbors_keep_alpha_hydrogens(tmp_path):
    _, outputs, _ = _extract(tmp_path, **CASES["exclude_pro_neighbors"])
    atoms, _ = _read_model(outputs[0])
    names = {resseq: {name for (seq, name) in atoms if seq == resseq} for resseq in (3, 6)}
    assert {"CA", "HA", "C", "O"} <= names[3] and "N" not in names[3]
    assert {"CA", "HA2", "HA3", "C", "O"} <= names[6] and "N" not in names[6]


@pytest.mark.parametrize("case", ["default_isolated_center", "exclude_isolated_center"])
def test_isolated_center_keeps_side_chain_only(tmp_path, capsys, case):
    _, outputs, _ = _extract(tmp_path, **CASES[case])
    atoms, _ = _read_model(outputs[0])
    lys = {name for (seq, name) in atoms if seq == 5}
    assert {"CB", "NZ", "HZ1"} <= lys
    assert not lys & {"N", "H", "CA", "HA", "C", "O"}
    assert "A:LYS:5" in capsys.readouterr().out


def test_exclude_backbone_keeps_main_chain_between_adjacent_centers(tmp_path):
    _, outputs, _ = _extract(tmp_path, **CASES["exclude_adjacent_centers"])
    atoms, _ = _read_model(outputs[0])
    ser = {name for (seq, name) in atoms if seq == 8}
    cys = {name for (seq, name) in atoms if seq == 9}
    assert {"CA", "HA", "C", "O", "OG"} <= ser and "N" not in ser
    assert {"N", "H", "CA", "HA", "SG"} <= cys and "C" not in cys


@pytest.mark.parametrize("exclude_backbone", [False, True])
@pytest.mark.parametrize(
    ("center", "resseq", "terminal_atoms", "protein_charge"),
    [
        # NH3+ of Met1 counts +1.
        ("A:MET:1", 1, ("N", "H1", "H2", "H3", "CA"), 1),
        # Lys14 has its side chain (+1) and COO- (-1).
        ("A:LYS:14", 14, ("C", "O", "OXT", "CA"), 0),
    ],
)
def test_terminal_centers_keep_terminal_groups_and_charge(
    tmp_path, center, resseq, terminal_atoms, protein_charge, exclude_backbone
):
    _, outputs, result = _extract(
        tmp_path, center=center, radius=0.0, exclude_backbone=exclude_backbone
    )
    atoms, _ = _read_model(outputs[0])
    assert {(resseq, name) for name in terminal_atoms} <= set(atoms)
    assert result["charge_summary"]["protein_charge"] == protein_charge


def test_glycine_center_without_neighbors_is_reported(tmp_path, capsys):
    _, outputs, _ = _extract(tmp_path, center="A:GLY:6", radius=0.0, exclude_backbone=True)
    atoms, _ = _read_model(outputs[0])
    assert not [key for key in atoms if key[0] == 6]
    assert "A:GLY:6" in capsys.readouterr().err


def test_no_add_linkh_leaves_only_carbon_cuts(tmp_path, capsys):
    options = dict(CASES["exclude_adjacent_centers"], add_linkh=False)
    source, outputs, result = _extract(tmp_path, **options)
    assert _boundary_defects(source, outputs[0], add_linkh=False) == []
    assert _read_model(outputs[0])[1] == []
    assert result["uncapped_boundaries"] == []
    assert "outside the carbon cut positions" not in capsys.readouterr().err


# NPRO-ALA-CPRO (ff14SB), built and minimized like the peptide above. The N-terminal
# Pro NH2+ has H2 and H3 only. Columns: resseq, resname, atom, x, y, z.
_PRO_TERMINI = """\
1 PRO N 3.371 1.382 0.029
1 PRO H2 2.930 1.064 -0.832
1 PRO H3 2.676 1.414 0.763
1 PRO CD 4.529 0.532 0.389
1 PRO HD2 4.803 -0.084 -0.472
1 PRO HD3 4.306 -0.121 1.237
1 PRO CG 5.701 1.459 0.711
1 PRO HG2 6.666 0.979 0.527
1 PRO HG3 5.642 1.805 1.746
1 PRO CB 5.449 2.618 -0.252
1 PRO HB2 5.791 2.355 -1.258
1 PRO HB3 5.936 3.541 0.076
1 PRO CA 3.919 2.737 -0.220
1 PRO HA 3.643 3.391 0.609
1 PRO C 3.341 3.331 -1.504
1 PRO O 2.655 2.617 -2.231
2 ALA N 3.631 4.602 -1.750
2 ALA H 4.250 5.108 -1.126
2 ALA CA 3.240 5.404 -2.906
2 ALA HA 3.196 4.787 -3.804
2 ALA CB 1.847 5.983 -2.604
2 ALA HB1 1.903 6.646 -1.738
2 ALA HB2 1.481 6.564 -3.448
2 ALA HB3 1.138 5.179 -2.405
2 ALA C 4.319 6.501 -3.094
2 ALA O 5.263 6.525 -2.292
3 PRO N 4.220 7.369 -4.117
3 PRO CD 3.455 7.217 -5.341
3 PRO HD2 2.417 7.498 -5.166
3 PRO HD3 3.522 6.204 -5.736
3 PRO CG 4.085 8.213 -6.310
3 PRO HG2 3.392 8.507 -7.099
3 PRO HG3 4.999 7.791 -6.732
3 PRO CB 4.432 9.384 -5.391
3 PRO HB2 3.549 10.014 -5.262
3 PRO HB3 5.262 9.974 -5.780
3 PRO CA 4.794 8.715 -4.057
3 PRO HA 5.876 8.645 -3.961
3 PRO C 4.254 9.520 -2.861
3 PRO O 3.121 9.215 -2.418
3 PRO OXT 4.985 10.433 -2.426
"""

# PRO everywhere, NPRO/CPRO in PDB columns 18-21, NPRO/CPRO in columns 17-20
# (cpptraj), and NPRO/CPRO in mmCIF.
_PRO_LAYOUTS = ["pro", "named_18_21", "named_17_20", "named_cif"]

_PRO_TERMINI_CASES = {
    "center_n": dict(center="A:1", radius=0.0),
    "center_c": dict(center="A:3", radius=0.0),
    "neighbor": dict(center="A:2", radius=2.6),
    "forced_noncenter": dict(center="A:LIG", selected_resn="A:1,A:3", radius=0.0),
    "center_n_exclude": dict(center="A:1", radius=0.0, exclude_backbone=True),
    "neighbor_exclude": dict(center="A:2", radius=2.6, exclude_backbone=True),
}


def _write_pro_termini(path, layout, drop=()):
    from Bio.PDB import MMCIFIO, PDBParser

    lines = []
    for serial, row in enumerate(_PRO_TERMINI.splitlines(), start=1):
        resseq, resname, name, x, y, z = row.split()
        if (int(resseq), name) in drop:
            continue
        xyz = (float(x), float(y), float(z))
        line = _atom_line("ATOM", serial, name, resname, int(resseq), xyz, name[0])
        terminal = {"1": "NPRO", "3": "CPRO"}.get(resseq)
        if terminal and layout == "named_18_21":
            line = line[:17] + terminal + line[21:]
        elif terminal and layout == "named_17_20":
            line = line[:16] + terminal + line[20:]
        lines.append(line)
    lines.append("TER\n")
    lines.append(_atom_line("HETATM", len(lines), "C1", "LIG", 200, (40.0, 40.0, 40.0), "C"))
    pdb = path.with_suffix(".pdb")
    pdb.write_text("".join(lines) + "END\n", encoding="utf-8")
    if layout != "named_cif":
        return pdb
    structure = PDBParser(QUIET=True).get_structure("pep", str(pdb))
    residues = list(structure[0]["A"])
    residues[0].resname, residues[2].resname = "NPRO", "CPRO"
    io = MMCIFIO()
    io.set_structure(structure)
    io.save(str(path.with_suffix(".cif")))
    return path.with_suffix(".cif")


def _extract_pro_termini(tmp_path, layout, n_inputs, **options):
    from mlmm.workflows.extract import extract_api

    options.setdefault("add_linkh", True)

    sources = [_write_pro_termini(tmp_path / f"{layout}_{i}", layout) for i in range(n_inputs)]
    outputs = [tmp_path / f"{layout}_model_{i}.pdb" for i in range(n_inputs)]
    result = extract_api(
        [str(path) for path in sources], output=[str(path) for path in outputs], **options
    )
    atoms, caps = _read_model(outputs[0])
    return set(atoms), len(caps), result


@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize("layout", _PRO_LAYOUTS)
@pytest.mark.parametrize("case", sorted(_PRO_TERMINI_CASES))
def test_pro_termini_are_read_as_pro_and_charged_from_kept_atoms(
    tmp_path, case, layout, n_inputs
):
    options = _PRO_TERMINI_CASES[case]
    atoms, n_caps, result = _extract_pro_termini(tmp_path, layout, n_inputs, **options)
    expected = int({(1, "N"), (1, "H2"), (1, "H3")} <= atoms) - int((3, "OXT") in atoms)
    assert result["charge_summary"]["protein_charge"] == expected
    assert result["uncapped_boundaries"] == []
    # Terminal names give the same model as PRO.
    assert (atoms, n_caps) == _extract_pro_termini(tmp_path, "pro", 1, **options)[:2]


@pytest.mark.parametrize(
    ("drop", "charge"),
    [
        ((), 0),  # NH2+ (+1) and COO- (-1)
        (((3, "OXT"),), 1),  # NH2+ only
        (((1, "H2"), (1, "H3")), -1),  # COO- only
    ],
)
@pytest.mark.parametrize("layout", _PRO_LAYOUTS)
def test_full_structure_charge_counts_pro_termini(tmp_path, layout, drop, charge):
    from mlmm.core.utils import prepare_input_structure
    from mlmm.workflows.charge_prep import _derive_charge_from_ligand_charge

    prepared = prepare_input_structure(_write_pro_termini(tmp_path / layout, layout, drop))
    try:
        derived = _derive_charge_from_ligand_charge(
            prepared.source_path, "LIG:0", select_bfactor_layer=False, prefix="[test]"
        )
        assert derived == charge
    finally:
        prepared.cleanup()


def _write_numbered_peptide(path, *, altloc, two_chains=False):
    """
    The peptide numbered from 2, optionally with LYS 6 NZ in two alternate locations.
    With *two_chains*, a chain-B water and then a chain-A water, both next to
    LYS 6 NZ, follow the peptide, so that chain A appears twice in the file.
    """
    lines = []
    serial = 0
    nz = None
    for row in _PEPTIDE.splitlines():
        resseq, resname, name, x, y, z = row.split()
        xyz = (float(x), float(y), float(z))
        serial += 1
        line = _atom_line("ATOM", serial, name, resname, int(resseq) + 1, xyz, name[0])
        if int(resseq) == 5 and name == "NZ":
            nz = xyz
        if altloc and int(resseq) == 5 and name == "NZ":
            serial += 1
            other = _atom_line("ATOM", serial, name, resname, 6, (xyz[0] + 0.5, xyz[1], xyz[2]), "N")
            lines.append(line[:16] + "A" + line[17:54] + f"{0.60:>6.2f}" + line[60:])
            lines.append(other[:16] + "B" + other[17:54] + f"{0.40:>6.2f}" + other[60:])
            continue
        lines.append(line)
    lines.append("TER\n")
    if two_chains:
        water_b = _atom_line("HETATM", serial + 1, "O", "HOH", 401, (nz[0], nz[1] + 2.5, nz[2]), "O")
        lines.append(water_b[:21] + "B" + water_b[22:])
    lines.append(_atom_line("HETATM", serial + 2, "C1", "LIG", 200, (40.0, 40.0, 40.0), "C"))
    if two_chains:
        lines.append(_atom_line("HETATM", serial + 3, "O", "HOH", 301, (nz[0], nz[1] - 2.5, nz[2]), "O"))
    path.write_text("".join(lines) + "END\n", encoding="utf-8")


def _model_atoms(path):
    """Atom name, residue name, chain, residue number and coordinates of each written atom."""
    return [
        line[12:54]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.startswith(("ATOM", "HETATM"))
    ]


@pytest.mark.parametrize("layout", ["single", "per_file", "multi_model"])
def test_altloc_input_keeps_its_residue_numbers(tmp_path, layout):
    from mlmm.io.structure_formats import pdb_requires_normalization
    from mlmm.workflows.extract import extract_api

    n_inputs = 1 if layout == "single" else 2
    models = {}
    for altloc in (False, True):
        sources = [tmp_path / f"in_{altloc}_{index}.pdb" for index in range(n_inputs)]
        for source in sources:
            _write_numbered_peptide(source, altloc=altloc)
        n_outputs = 1 if layout == "multi_model" else n_inputs
        outputs = [tmp_path / f"out_{altloc}_{index}.pdb" for index in range(n_outputs)]
        extract_api(
            [str(path) for path in sources],
            output=[str(path) for path in outputs],
            center="A:LYS:6",
            radius=2.6,
        )
        models[altloc] = [_model_atoms(path) for path in outputs]
        for path in outputs:
            assert not path.with_suffix(".cif").exists()
            if layout != "multi_model":  # several MODELs are always bridged
                assert not pdb_requires_normalization(path)
    # Same residue numbers (from 2, LYS 6 kept) and coordinates with and without altloc.
    assert models[True] == models[False]
    assert any(" LYS A   6" in atom for atom in models[True][0])


def test_altloc_input_keeps_its_chains_in_blocks(tmp_path):
    from mlmm.workflows.extract import extract_api

    models = {}
    for altloc in (False, True):
        source = tmp_path / f"in_{altloc}.pdb"
        output = tmp_path / f"out_{altloc}.pdb"
        _write_numbered_peptide(source, altloc=altloc, two_chains=True)
        extract_api([str(source)], output=[str(output)], center="A:LYS:6", radius=2.6)
        models[altloc] = _model_atoms(output)
        assert not output.with_suffix(".cif").exists()
    # The same atoms in the same order as without altloc: chain A (with its water), then chain B.
    assert models[True] == models[False]
    chains = [atom[9] for atom in models[True] if atom[5:8] != "LKH"]
    assert chains == sorted(chains) and set(chains) == {"A", "B"}
    assert any("HOH A 301" in atom for atom in models[True])
    assert any("HOH B 401" in atom for atom in models[True])


def test_ml_region_from_altloc_input_reaches_the_calculator(tmp_path):
    """An ML region extracted from an altloc PDB keeps the input's IDs and resolves in both layers."""
    from mlmm.core.utils import _resolve_model_indices_for_layer_filter, prepare_input_structure
    from mlmm.io.pdb_indexing import resolve_mlmm_atoms
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "in.pdb"
    pocket = tmp_path / "pocket.pdb"
    _write_numbered_peptide(source, altloc=True, two_chains=True)
    prepared = prepare_input_structure(source)
    try:
        full = prepared.source_path
        assert prepared.structure_template is None
        extract_api([str(full)], output=[str(pocket)], center="A:LYS:6", radius=2.6)
        assert any(" LYS A   6" in atom for atom in _model_atoms(pocket))
        # The ML region lists the pocket atoms (matched by their input IDs) in full-system order.
        def atom_id(line):
            return line[12:16].strip(), line[17:27]

        kept = {
            atom_id(line)
            for line in pocket.read_text(encoding="utf-8").splitlines()
            if line.startswith(("ATOM", "HETATM")) and line[17:20] != "LKH"
        }
        lines = [
            line
            for line in full.read_text(encoding="utf-8").splitlines(keepends=True)
            if line.startswith(("ATOM", "HETATM")) and atom_id(line) in kept
        ]
        assert len(lines) == len(kept)
        model = tmp_path / "ml_region.pdb"
        model.write_text("".join(lines) + "END\n", encoding="utf-8")
        indices = _resolve_model_indices_for_layer_filter(full, model)
        resolved = resolve_mlmm_atoms(full, model, manual_links=[])
        # The layer filter and the calculator select the same atoms.
        assert len(indices) == len(lines)
        assert [index + 1 for index in indices] == list(resolved.model_indices)
    finally:
        prepared.cleanup()


def test_ml_region_from_cif_input_reaches_the_calculator(tmp_path):
    """An ML-region PDB with the mmCIF input's IDs resolves in the layer filter and the calculator."""
    from Bio.PDB import MMCIFIO, PDBParser
    from mlmm.core.utils import (
        _resolve_model_indices_for_layer_filter,
        prepare_input_structure,
        resolve_ml_layer_assignment,
    )
    from mlmm.io.pdb_indexing import resolve_mlmm_atoms

    pdb = tmp_path / "in.pdb"
    _write_numbered_peptide(pdb, altloc=False)
    source = tmp_path / "in.cif"
    io = MMCIFIO()
    io.set_structure(PDBParser(QUIET=True).get_structure("pep", str(pdb)))
    io.save(str(source))
    prepared = prepare_input_structure(source)
    try:
        full = prepared.source_path
        assert prepared.structure_template is not None
        # The internal PDB is renumbered from 1; the ML region keeps the input's numbers.
        assert not any(" LYS A   6" in atom for atom in _model_atoms(full))
        lines = [
            line
            for line in pdb.read_text(encoding="utf-8").splitlines(keepends=True)
            if line.startswith(("ATOM", "HETATM")) and line[17:26] in ("LYS A   6", "LIG A 200")
        ]
        model = tmp_path / "ml_region.pdb"
        model.write_text("".join(lines) + "END\n", encoding="utf-8")
        indices = _resolve_model_indices_for_layer_filter(full, model)
        calc_cfg = {}
        calc_model, _ = resolve_ml_layer_assignment(
            source_path=full,
            out_dir_path=tmp_path / "out",
            model_pdb=model,
            model_indices=None,
            detect_layer=False,
            hess_cutoff=None,
            movable_cutoff=None,
            calc_cfg=calc_cfg,
            protected_inputs=[],
        )
        assert calc_cfg["model_pdb"] == str(calc_model)
        resolved = resolve_mlmm_atoms(full, calc_model, manual_links=[])
        # The layer filter and the calculator select the same atoms.
        assert len(indices) == len(lines)
        assert [index + 1 for index in indices] == list(resolved.model_indices)
    finally:
        prepared.cleanup()


@pytest.mark.parametrize("labels", ["A_and_B", "A_only"])
def test_altloc_pdb_is_prepared_like_fix_altloc(tmp_path, labels):
    """Every command reads an altloc PDB as fix-altloc writes it: input IDs, blank altloc column."""
    from mlmm.core.utils import prepare_input_structure
    from mlmm.io.pdb_fix import clean_pdb_file

    source = tmp_path / "in.pdb"
    _write_numbered_peptide(source, altloc=True, two_chains=True)
    if labels == "A_only":
        lines = source.read_text(encoding="utf-8").splitlines(keepends=True)
        source.write_text(
            "".join(line for line in lines if not (line.startswith("ATOM") and line[16] == "B")),
            encoding="utf-8",
        )
    cleaned = tmp_path / "cleaned.pdb"
    clean_pdb_file(source, cleaned)
    prepared = prepare_input_structure(source)
    try:
        assert prepared.structure_template is None
        atoms = _model_atoms(prepared.geom_path)
        assert atoms == _model_atoms(cleaned)
        assert all(atom[4] == " " for atom in atoms)
        assert any(" LYS A   6" in atom for atom in atoms)
    finally:
        prepared.cleanup()
    assert not prepared.geom_path.exists()


def test_proline_after_proline_keeps_its_preceding_residue(tmp_path):
    """PRO 4 is selected; the added PRO 3 also brings ALA 2, so its ring N stays bonded."""
    from mlmm.workflows.extract import extract_api

    rows = []
    pos = {}
    for row in _PEPTIDE.splitlines():
        resseq, resname, name, x, y, z = row.split()
        resseq = int(resseq)
        if resseq == 3 and name in ("H", "OD1", "OD2"):
            continue
        if resseq == 3:
            resname = "PRO"
        xyz = (float(x), float(y), float(z))
        if resseq == 4 and name in ("CA", "CG"):
            pos[name] = xyz
        rows.append((resseq, resname, name, xyz))
    # Complete the pyrrolidine ring atoms (CD, HG2, HG3, HD2, HD3) for PRO 3 (C5H7NO).
    rows.extend([
        (3, "PRO", "CD", (8.65, 4.78, 0.45)),
        (3, "PRO", "HG2", (7.40, 6.45, 1.80)),
        (3, "PRO", "HG3", (7.60, 6.45, 0.05)),
        (3, "PRO", "HD2", (8.30, 4.10, 1.25)),
        (3, "PRO", "HD3", (8.55, 4.30, -0.50)),
    ])
    lines = [
        _atom_line("ATOM", serial, name, resname, resseq, xyz, name[0])
        for serial, (resseq, resname, name, xyz) in enumerate(rows, 1)
    ]
    ligand = tuple(pos["CG"][i] + 1.5 * (pos["CG"][i] - pos["CA"][i]) for i in range(3))
    lines.append(_atom_line("HETATM", len(rows) + 1, "C1", "LIG", 200, ligand, "C"))
    source = tmp_path / "pro_pro.pdb"
    output = tmp_path / "out.pdb"
    source.write_text("".join(lines) + "END\n", encoding="utf-8")
    extract_api([str(source)], output=[str(output)], center="A:LIG:200", radius=3.2)
    atoms = _model_atoms(output)
    assert any(" PRO A   3" in atom for atom in atoms)
    assert any(" C   ALA A   2" in atom for atom in atoms)


def test_multi_model_input_keeps_its_residue_numbers(tmp_path):
    from mlmm.workflows.extract import extract_api

    single = tmp_path / "single.pdb"
    _write_numbered_peptide(single, altloc=False)
    body = [line for line in single.read_text(encoding="utf-8").splitlines(True) if line != "END\n"]
    shifted = [
        line[:30] + f"{float(line[30:38]) + 5.0:8.3f}" + line[38:]
        if line.startswith(("ATOM", "HETATM"))
        else line
        for line in body
    ]
    ensemble = tmp_path / "ensemble.pdb"
    ensemble.write_text(
        "MODEL        1\n" + "".join(body) + "ENDMDL\n"
        "MODEL        2\n" + "".join(shifted) + "ENDMDL\nEND\n",
        encoding="utf-8",
    )
    models = {}
    for source in (single, ensemble):
        output = tmp_path / f"out_{source.stem}.pdb"
        extract_api([str(source)], output=[str(output)], center="A:LYS:6", radius=2.6)
        models[source.stem] = _model_atoms(output)
        assert not output.with_suffix(".cif").exists()
    # The first model is read with its own residue numbers (from 2, LYS 6 kept).
    assert models["ensemble"] == models["single"]
    assert any(" LYS A   6" in atom for atom in models["ensemble"])


def _audit_run(tmp_path, rows, *, n_inputs=1, center="LIG", **options):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "source.pdb"
    source.write_text(
        "".join(_atom_line(record, i, atom, residue, number, xyz, elem)
                for i, (record, atom, residue, number, xyz, elem) in enumerate(rows, 1)) + "END\n",
        encoding="utf-8",
    )
    output = tmp_path / "model.pdb"
    result = extract_api([str(source)] * n_inputs, center, [str(output)], add_linkh=True, **{"radius": 2.6, **options})
    return output, result


def _audit_peptide(rename=None, omit=()):
    rows = []
    for row in _PEPTIDE.splitlines():
        number, residue, atom, x, y, z = row.split()
        number = int(number)
        if (number, atom) not in omit:
            rows.append(("ATOM", atom, (rename or {}).get(number, residue), number,
                         np.array([float(x), float(y), float(z)]), atom[0]))
    return rows


@pytest.mark.parametrize(("residue", "atoms", "n_caps"), [
    ("AIB", [("N", (0, 0, 1.46)), ("CA", (0, 0, 0)), ("C", (-0.88, -0.88, -0.88)),
             ("CB1", (1.53, 0, 0)), ("CB2", (0, 1.53, 0))], 2),
    ("PCA", [("N", (0, 0, 0)), ("CD", (1.46, 0, 0))], 1),
    ("SAR", [("N", (0, 0, 0)), ("CN", (1.46, 0, 0))], 1),
    ("NME", [("N", (0, 0, 0)), ("CH3", (1.47, 0, 0))], 1),
])
def test_audit_carbon_caps_with_nonstandard_atom_names(tmp_path, residue, atoms, n_caps):
    rows = [("ATOM", atom, residue, 1, xyz, atom[0]) for atom, xyz in atoms]
    rows.append(("HETATM", "C1", "LIG", 200, (3.7, 0.8, 0), "C"))
    output, result = _audit_run(
        tmp_path, rows, selected_resn=f"A:{residue}:1", ligand_charge=f"{residue}:0"
    )
    assert result["uncapped_boundaries"] == []
    model, caps = _read_model(output)
    assert result["n_link_hydrogens"] == n_caps
    np.testing.assert_allclose(
        sorted(min(np.linalg.norm(cap - xyz) for _, xyz in model.values()) for cap in caps),
        [1.09] * n_caps, atol=0.001,
    )
    # Caps on CB1 and CB2 of AIB along the bonds to a removed CA would be 0.6 A apart.
    assert all(np.linalg.norm(a - b) > 1.5 for i, a in enumerate(caps) for b in caps[:i])


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_audit_residue_without_written_atoms_adds_no_charge(tmp_path, n_inputs):
    """GLU 50 has no side-chain atoms in the file, so truncation removes all of it."""
    rows = [("HETATM", "C1", "LIG", 1, (0, 0, 0), "C")]
    rows += [("ATOM", atom, "GLU", 50, (x, 0, 0), atom[0])
             for atom, x in (("N", 10.0), ("CA", 11.46), ("C", 12.92), ("O", 14.12))]
    output, result = _audit_run(tmp_path, rows, n_inputs=n_inputs, radius=0.0, selected_resn="A:GLU:50")
    atoms, _ = _read_model(output)
    assert atoms == {}
    assert result["charge_summary"]["total_charge"] == 0


@pytest.mark.parametrize("first_h", ["H1", "H"])
def test_audit_n_terminal_ammonium_names_of_amber_and_openmm(tmp_path, first_h):
    rows = [
        (record, first_h if (number, atom) == (1, "H1") else atom, residue, number, xyz, elem)
        for record, atom, residue, number, xyz, elem in _audit_peptide() if number <= 2
    ]
    output, result = _audit_run(tmp_path, rows, center="A:MET:1", radius=2.6)
    atoms, _ = _read_model(output)
    assert {(1, first_h), (1, "H2"), (1, "H3")} <= atoms.keys()
    assert result["charge_summary"]["total_charge"] == 1


def test_audit_d_proline_keeps_ring_and_previous_peptide_bond(tmp_path):
    rows = _audit_peptide({4: "DPR"})
    rows.append(("HETATM", "C1", "LIG", 200, (11.341, 11.601, -2.806), "C"))
    output, result = _audit_run(tmp_path, rows)
    atoms, _ = _read_model(output)
    assert {(3, "C"), *((4, name) for name in ("N", "CA", "CB", "CG", "CD"))} <= atoms.keys()
    assert result["uncapped_boundaries"] == []


@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize("force", [False, True])
def test_audit_ace_retains_methyl_and_carbonyl(tmp_path, n_inputs, force):
    rows = [
        ("ATOM", "CH3", "ACE", 1, (0, 0, 0), "C"),
        ("ATOM", "HH31", "ACE", 1, (-0.36, 0.89, 0.51), "H"),
        ("ATOM", "HH32", "ACE", 1, (-0.36, -0.89, 0.51), "H"),
        ("ATOM", "HH33", "ACE", 1, (-0.36, 0.0, -1.03), "H"),
        ("ATOM", "C", "ACE", 1, (1.51, 0, 0), "C"),
        ("ATOM", "O", "ACE", 1, (2.11, 1.05, 0), "O"),
        ("ATOM", "N", "PRO", 2, (2.17, -1.17, 0), "N"),
        ("HETATM", "C1", "LIG", 200, (-2.4, 0, 0), "C"),
    ]
    options = {"radius": 0.0, "selected_resn": "A:ACE:1", "exclude_backbone": True} if force else {}
    output, result = _audit_run(tmp_path, rows, n_inputs=n_inputs, **options)
    atoms, _ = _read_model(output)
    assert {(1, "CH3"), (1, "C"), (1, "O")} <= atoms.keys()
    assert result["uncapped_boundaries"] == []
    assert result["n_link_hydrogens"] == 1


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_audit_emptied_forced_glycine_is_named(tmp_path, capsys, n_inputs):
    _extract(tmp_path, n_inputs, center="LIG", selected_resn="A:GLY:6", radius=0)
    assert "--selected-resn residue(s) A:GLY:6 keep no atoms" in capsys.readouterr().err


@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize(("source_suffix", "suffix"),
                         [(".cif", ".pdb"), (".cif", ".cif"), (".pdb", ".cif")])
def test_audit_emptied_glycine_mmcif(tmp_path, capsys, n_inputs, source_suffix, suffix):
    from Bio.PDB import MMCIFIO, PDBParser
    from mlmm.workflows.extract import extract_api

    pdb = tmp_path / "peptide.pdb"
    _write_peptide(pdb)
    source = pdb
    if source_suffix == ".cif":
        source = pdb.with_suffix(".cif")
        io = MMCIFIO()
        io.set_structure(PDBParser(QUIET=True).get_structure("peptide", pdb))
        io.save(str(source))
    output = tmp_path / f"model{suffix}"
    result = extract_api([str(source)] * n_inputs, "A:GLY:6", [str(output)], radius=0)
    assert all(count["kept_atoms"] == 0 for count in result["counts"])
    assert result["outputs"] == [str(output)]
    if suffix == ".cif":
        assert output.read_text(encoding="utf-8") == "data_mlmm\n#\n"
    else:
        assert not output.with_suffix(".cif").exists()
    assert "keep no atoms" in capsys.readouterr().err


@pytest.mark.parametrize("elements", [("D", "O"), ("O", "D")])
def test_audit_het2het_excludes_deuterium_on_either_side(tmp_path, elements):
    rows = [
        ("HETATM", elements[0], "LIG", 200, (0, 0, 0), elements[0]),
        ("HETATM", elements[1], "EXT", 201, (3, 0, 0), elements[1]),
    ]
    _, result = _audit_run(tmp_path, rows, radius=2, radius_het2het=3.2)
    assert result["counts"][0]["kept_atoms"] == 1


def test_audit_exclude_backbone_counts_proline_ring_contact(tmp_path):
    rows = _audit_peptide()
    pro = {atom: xyz for _, atom, _, number, xyz, _ in rows if number == 4}
    direction = pro["HA"] - pro["CA"]
    xyz = pro["CA"] + 2.9 * direction / np.linalg.norm(direction)
    rows.append(("HETATM", "C1", "LIG", 200, xyz, "C"))
    output, _ = _audit_run(tmp_path, rows, exclude_backbone=True)
    atoms, _ = _read_model(output)
    assert {(4, name) for name in ("N", "CA", "CB", "CG", "CD")} <= atoms.keys()


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_audit_zero_radius_skips_expansion_and_preserves_namespace(tmp_path, n_inputs):
    from argparse import Namespace
    from mlmm.workflows.extract import extract

    source = tmp_path / "overlap.pdb"
    source.write_text(
        _atom_line("HETATM", 1, "C1", "ONE", 1, (0, 0, 0), "C")
        + _atom_line("HETATM", 2, "C2", "TWO", 2, (0, 0, 0), "C") + "END\n",
        encoding="utf-8",
    )
    args = Namespace(complex_pdb=[str(source)] * n_inputs, substrate_pdb="A:ONE:1",
                     output_pdb=[str(tmp_path / "model.pdb")], radius=0.0, radius_het2het=0.0,
                     include_h2o=True, exclude_backbone=False, add_linkh=True,
                     selected_resn="", modified_residue="", ligand_charge=None, verbose=False)
    result = extract(args, api=True)
    assert (args.radius, args.radius_het2het) == (0.0, 0.0)
    assert all(count["kept_atoms"] == 1 for count in result["counts"])


def test_audit_cross_residue_caps_use_same_targets_in_each_model(tmp_path):
    from mlmm.workflows.extract import extract_api

    sources, outputs = [], []
    for i, xyz in enumerate(((1.53, 0, 0), (0, 1.8, 0))):
        source = tmp_path / f"state_{i}.pdb"
        source.write_text(
            _atom_line("HETATM", 1, "C1", "ONE", 1, (0, 0, 0), "C")
            + _atom_line("HETATM", 2, "C2", "TWO", 2, xyz, "C") + "END\n",
            encoding="utf-8",
        )
        sources.append(source)
        outputs.append(tmp_path / f"model_{i}.pdb")
    result = extract_api(list(map(str, sources)), "A:ONE:1", list(map(str, outputs)), radius=0, add_linkh=True)
    assert result["uncapped_boundaries"] == []
    assert result["n_link_hydrogens"] == 1
    for output, expected in zip(outputs, ((1.09, 0, 0), (0, 1.09, 0))):
        np.testing.assert_allclose(_read_model(output)[1][0], expected)


@pytest.mark.parametrize("n_inputs", [1, 2])
@pytest.mark.parametrize("center_xyz", [(11.341, 11.601, -2.806), (11.290, 4.396, -4.188)],
                         ids=["proline-neighbor", "backbone-neighbor"])
def test_audit_disulfide_partner_of_added_neighbor_is_kept(tmp_path, n_inputs, center_xyz):
    rows = _audit_peptide({3: "CYX"}, omit={(3, "OD1"), (3, "OD2")})
    rows = [r if (r[3], r[1]) != (3, "CG") else ("ATOM", "SG", "CYX", 3, (7.787, 6.096, 0.974), "S")
            for r in rows]
    rows.extend([
        ("ATOM", "CB", "CYX", 20, (4.438, 5.647, -0.145), "C"),
        ("ATOM", "HB2", "CYX", 20, (4.000, 6.600, -0.400), "H"),
        ("ATOM", "HB3", "CYX", 20, (3.700, 4.900, -0.400), "H"),
        ("ATOM", "SG", "CYX", 20, (5.872, 5.392, 0.946), "S"),
        ("HETATM", "C1", "LIG", 200, center_xyz, "C"),
    ])
    output, result = _audit_run(tmp_path, rows, n_inputs=n_inputs)
    atoms, _ = _read_model(output)
    assert {(3, "SG"), (20, "SG")} <= atoms.keys()
    assert not any(cut["kept"].endswith(":SG") and cut["removed"].endswith(":SG")
                   for cut in result["uncapped_boundaries"])


@pytest.mark.parametrize(("center", "sequence", "renames", "charge"), [
    ("A:1", 1, {"H2": "HN1", "H3": "HN2"}, 1),
    ("A:3", 3, {"O": "OT1", "OXT": "OT2"}, -1),
])
def test_charmm_proline_terminal_names_keep_atoms_and_charge(tmp_path, center, sequence, renames, charge):
    from mlmm.workflows.extract import extract_api

    source = _write_pro_termini(tmp_path / "charmm", "standard")
    lines = []
    for line in source.read_text().splitlines(keepends=True):
        if line.startswith("ATOM") and int(line[22:26]) == sequence:
            name = line[12:16].strip()
            if name in renames:
                line = line[:12] + f"{renames[name]:>4}" + line[16:]
        lines.append(line)
    source.write_text("".join(lines))
    output = tmp_path / "model.pdb"
    result = extract_api([str(source)], center, [str(output)], radius=0.0)
    assert result["charge_summary"]["protein_charge"] == charge
    atoms, _ = _read_model(output)
    assert {(sequence, name) for name in renames.values()} <= set(atoms)


def test_charmm_primary_ammonium_counts_and_uses_author_number(tmp_path):
    from mlmm.workflows.extract import extract_api

    source = tmp_path / "complex.pdb"
    lines = []
    ala_atoms = (
        ("N", "N"), ("HT1", "H"), ("HT2", "H"), ("HT3", "H"),
        ("CA", "C"), ("HA", "H"), ("C", "C"), ("O", "O"),
        ("CB", "C"), ("HB1", "H"), ("HB2", "H"), ("HB3", "H"),
    )
    for serial, (name, elem) in enumerate(ala_atoms, 1):
        lines.append(_atom_line("ATOM", serial, name, "ALA", 42, (float(serial), 0.0, 0.0), elem))
    text = "".join(lines)
    source.write_text(text[:6] + "A0000" + text[11:] + "END\n")
    output = tmp_path / "model.pdb"
    summary = extract_api([str(source)], "A:42", [str(output)], radius=0.0)["charge_summary"]
    assert summary["protein_charge"] == 1.0
    assert summary["terminal_corrections"] == [("ALA", 42, 1)]


@pytest.mark.parametrize("layout", ["pdb", "cif"])
def test_extract_nhyp_is_an_amino_acid_with_n_terminal_charge(tmp_path, layout):
    from Bio.PDB import MMCIFIO, PDBParser
    from mlmm.workflows.extract import extract_api

    source = _write_pro_termini(tmp_path / "peptide", "standard")
    # Hydroxyproline (NHYP) adds a side-chain hydroxyl oxygen (OD1) compared to NPRO (C5H9NO -> C5H9NO2).
    if layout == "cif":
        from Bio.PDB.Atom import Atom as _BioAtom

        structure = PDBParser(QUIET=True).get_structure("peptide", source)
        res1 = structure[0]["A"][1]
        res1.resname = "NHYP"
        cg_coord = res1["CG"].get_coord()
        res1.add(_BioAtom("OD1", cg_coord + np.array([1.4, 0.0, 0.0]), 0.0, 1.0, " ", " OD1", 999, "O"))
        writer = MMCIFIO()
        writer.set_structure(structure)
        source = source.with_suffix(".cif")
        writer.save(str(source))
    else:
        lines = []
        od1_inserted = False
        for line in source.read_text().splitlines(keepends=True):
            if line.startswith("ATOM") and int(line[22:26]) == 1:
                line = line[:17] + "NHYP" + line[21:]
                lines.append(line)
                if not od1_inserted and line[12:16].strip() == "CG":
                    cx, cy, cz = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    od1_line = _atom_line("ATOM", 999, "OD1", "HYP", 1, (cx + 1.4, cy, cz), "O")
                    lines.append(od1_line[:17] + "NHYP" + od1_line[21:])
                    od1_inserted = True
            else:
                lines.append(line)
        source.write_text("".join(lines))
    summary = extract_api([str(source)], "A:1", [str(tmp_path / "model.pdb")],
                          radius=0.0)["charge_summary"]
    assert summary["protein_charge"] == 1.0
    assert summary["unknown_residue_charges"] == {}


@pytest.mark.parametrize("n_inputs", [1, 2])
def test_extract_pdb_preserves_four_column_terminal_name(tmp_path, n_inputs):
    from mlmm.workflows.extract import extract_api

    source = _write_pro_termini(tmp_path / "peptide", "named_18_21")
    outputs = [tmp_path / f"model{index}.pdb" for index in range(n_inputs)]
    extract_api([str(source)] * n_inputs, "A:1", [str(path) for path in outputs], radius=0.0)
    for output in outputs:
        assert {line[17:21] for line in output.read_text().splitlines()
                if line.startswith("ATOM") and int(line[22:26]) == 1} == {"NPRO"}


def test_extract_generic_terminal_names_match_pdb_and_cif(tmp_path):
    from Bio.PDB import MMCIFIO, PDBParser
    from mlmm.workflows.extract import extract_api

    source = _write_pro_termini(tmp_path / "peptide", "standard")
    structure = PDBParser(QUIET=True).get_structure("peptide", source)
    structure[0]["A"][3].resname = "CTER"
    writer = MMCIFIO()
    writer.set_structure(structure)
    cif = source.with_suffix(".cif")
    writer.save(str(cif))
    lines = [line[:17] + "CTER" + line[21:]
             if line.startswith("ATOM") and int(line[22:26]) == 3 else line
             for line in source.read_text().splitlines(keepends=True)]
    source.write_text("".join(lines))
    for path in (source, cif):
        summary = extract_api([str(path)], "A:2", [str(tmp_path / "model.pdb")])["charge_summary"]
        assert summary["total_charge"] == 0.0
        assert summary["unknown_residue_charges"] == {}
