# [1] https://doi.org/10.1007/s002140050387
#     Bofill, 1998


import numpy as np

from pysisyphus._array import get_xp
from pysisyphus.tsoptimizers.TSHessianOptimizer import TSHessianOptimizer

import torch

class RSIRFOptimizer(TSHessianOptimizer):
    def optimize(self):
        _, gradient, H, eigvals, eigvecs, _ = self.housekeeping()
        del H
        self.update_ts_mode(eigvals, eigvecs)

        self.log(f"Reflecting the image gradient and Hessian for root(s) {self.roots}.")
        # Housekeeping already diagonalized H in the active basis and removed
        # small eigenvalues. Reflection changes only the selected eigenvalues.
        if gradient.shape[0] != eigvecs.shape[0]:
            gradient = self.active_from_full(gradient)
        trans_vectors = eigvecs[:, self.roots]
        grad_star = gradient - 2 * (trans_vectors @ (trans_vectors.T @ gradient))
        eigvals_ = eigvals.clone() if isinstance(eigvals, torch.Tensor) else eigvals.copy()
        eigvals_[self.roots] *= -1
        order = get_xp(eigvals_).argsort(eigvals_)
        eigvals_, eigvecs_ = eigvals_[order], eigvecs[:, order]
        del eigvecs, eigvals, trans_vectors

        # Retain physical complementary curvature even after a previous PHVA
        # certificate; reflect only pure unconstrained translation artifacts.
        if self._physical_ts_mode is not None:
            residual_negative = (
                (eigvals_ < -self.small_eigval_thresh)
                & self._translation_mode_mask(eigvecs_)
            )
            if isinstance(eigvals_, torch.Tensor):
                residual_count = int(residual_negative.sum().item())
                if residual_count:
                    eigvals_ = torch.where(
                        residual_negative, -eigvals_, eigvals_
                    )
            else:
                residual_count = int(np.count_nonzero(residual_negative))
                if residual_count:
                    eigvals_ = np.where(residual_negative, -eigvals_, eigvals_)
            if residual_count:
                self.log(
                    "Stabilized "
                    f"{residual_count} negative translational image-Hessian root(s)."
                )
        step = self.get_rs_step(eigvals_, eigvecs_, grad_star, name="RS-I-RFO")
        del eigvecs_

        gradient, step = self.validate_terminal_step_basis(gradient, step)
        step = self.apply_saddle_recovery_step(step)
        self.predicted_energy_changes.append(
            self.rfo_model(gradient, self.cur_H, step)
        )

        step = self.full_from_active(step)
        if isinstance(step, torch.Tensor):
            step = step.cpu().numpy()
        return step
