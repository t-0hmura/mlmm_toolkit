import numpy as np

from pysisyphus.calculators.Dimer import Dimer


class Quadratic:
    def get_forces(self, atoms, coords):
        x, y = coords[:2]
        forces = np.zeros_like(coords)
        forces[:2] = (0.05 * x, -0.05 * y)
        return {"energy": 0.025 * (y * y - x * x), "forces": forces}


def rotate(tmp_path, frozen_count):
    direction = np.zeros(3 * (1 + frozen_count))
    direction[:2] = (0.5, np.sqrt(0.75))
    dimer = Dimer(
        calculator=Quadratic(), frozen_atoms=list(range(1, frozen_count + 1)),
        rigid_basis=np.empty((direction.size, 0)), write_orientations=False,
        out_dir=tmp_path,
    )
    dimer.atoms = ("H",) * (1 + frozen_count)
    dimer.coords0 = np.zeros_like(direction)
    dimer.N = direction
    dimer.do_dimer_rotations()
    return dimer.N[:3]


def test_frozen_padding_does_not_mask_rotation(tmp_path):
    unfrozen = rotate(tmp_path, 0)
    print("Unfrozen orientation:", [x.hex() for x in unfrozen])
    assert abs(unfrozen[0]) > 0.99
    padded = rotate(tmp_path, 1000)
    np.testing.assert_allclose(padded, unfrozen, atol=1.0e-12)
