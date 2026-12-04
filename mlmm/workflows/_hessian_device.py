"""Placement of evaluated Hessians, independent of the calculator device."""

import click
import torch


def resolve_hessian_device(requested: str, cuda_available: bool) -> tuple[str, str]:
    """Return the device and reason for the IRC Hessian device policy."""
    req = (requested or "auto").strip().lower()
    if req == "cpu":
        return "cpu", "explicit_cpu"
    if req == "cuda":
        if not cuda_available:
            raise ValueError(
                "--hess-device cuda was requested but no CUDA device is available; "
                "an explicit CUDA request is never silently moved to CPU. "
                "Use --hess-device cpu (or auto) instead."
            )
        return "cuda", "explicit_cuda"
    if req == "auto":
        if cuda_available:
            return "cuda", "auto_gpu_first"
        return "cpu", "auto_no_cuda"
    raise ValueError(f"Unknown --hess-device value {requested!r}.")


def explicit_hessian_device(requested: str | None) -> torch.device | None:
    """Resolve an override, leaving each workflow's auto path in place."""
    requested = (requested or "auto").strip().lower()
    if requested == "auto":
        return None
    try:
        device, _ = resolve_hessian_device(
            requested, requested == "cuda" and torch.cuda.is_available()
        )
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    return torch.device(device)


def place_hessian(hessian, device: torch.device):
    """Move a tensor without casting it. NumPy Hessians already live on CPU."""
    if isinstance(hessian, torch.Tensor):
        return hessian.detach().to(device=device)
    if device.type == "cpu":
        return hessian
    return torch.as_tensor(hessian, device=device)


class HessianDeviceCalculator:
    """Place the result after the calculator evaluates the full potential."""

    def __init__(self, calculator, device: torch.device):
        self._calculator = calculator
        self._device = device

    def get_hessian(self, atoms, coords):
        results = self._calculator.get_hessian(atoms, coords)
        return {**results, "hessian": place_hessian(results["hessian"], self._device)}

    def __getattr__(self, name):
        return getattr(object.__getattribute__(self, "_calculator"), name)

    @property
    def freeze_atoms(self):
        return self._calculator.freeze_atoms

    @freeze_atoms.setter
    def freeze_atoms(self, atoms):
        self._calculator.freeze_atoms = atoms
