import numpy as np


# [1]  https://doi.org/10.1063/1.1809574


def lanczos(coords, grad_getter, dx=5e-3, dl=1e-2, guess=None, max_cycles=25,
            reortho=True, logger=None, *, base_gradient=None):
    """Lanczos method to determine smallest eigenvalue & -vector.

    If supplied, base_gradient must be the gradient at coords in the same
    coordinate system used by grad_getter.
    See [1] for description of algorithm.
    """

    def log(msg):
        if logger is not None:
            logger.debug(msg)

    log("Lanczos Algorithm")
    r_prev = guess
    if r_prev is None:
        r_prev = np.random.rand(coords.size)
    beta_prev = np.linalg.norm(r_prev)
    if (beta_prev == 0.0) or not np.isfinite(beta_prev):
        raise ValueError(
            "Lanczos requires an initial guess with a finite, nonzero norm, "
            f"but got {beta_prev}!"
        )
    q_prev = np.zeros_like(r_prev)

    alphas = list()
    betas = list()
    w_mins = list()
    Q = np.zeros((coords.size, max_cycles))
    qs = list()
    # Gradient at current coordinates; does not change.
    grad_l = grad_getter(coords) if base_gradient is None else base_gradient
    for i in range(max_cycles):
        # Normalize q
        q = r_prev / beta_prev
        Q[:,i] = q
        qs.append(q.copy())
        # Approximate action of Hessian on q (u = Hq) by finite differences.
        #
        # Gradient at perturbed coordinates
        grad_k = grad_getter(coords + dx*q)
        u = (grad_k - grad_l) / dx
        # Residue
        r = u - beta_prev*q_prev
        alpha = q.dot(r)
        r -= alpha*q
        # Reorthogonalization of r against the present Lanczos vectors in Q
        if reortho:
            r -= Q.dot(Q.T.dot(r))
        beta = np.linalg.norm(r)

        alphas.append(alpha)
        betas.append(beta)
        size = len(alphas)
        # Construct tri-diagonal matrix T
        T = np.zeros((size, size))
        diag_inds = np.diag_indices(size)
        T[diag_inds] = alphas
        if len(alphas) > 1:
            for j, b in enumerate(betas[:-1], 1):
                k = j-1
                T[j,k] = b
                T[k,j] = b

        # Values for next cycle
        beta_prev = beta
        q_prev = q
        r_prev = r
        # Diagonalize T
        w, v = np.linalg.eigh(T)
        w_min = w[0]
        log(f"Cycle {i: >3d}: w_min={w_min: .6f}")

        # Exact breakdown of the Lanczos recursion: the residual vanished, so the
        # Krylov space is already invariant and the current Ritz pair is its
        # solution. Continuing would normalize by beta == 0 in the next cycle.
        breakdown_thresh = 1e-12 * max(np.linalg.norm(u), 1.0)
        if beta <= breakdown_thresh:
            log("Lanczos residual broke down. Returning the current Ritz pair.")
            w_mins.append(w_min)
            break

        # Check eigenvalue convergence
        if (i > 0) and (abs((w_min - w_mins[-1])/w_mins[-1]) < dl):
            log("Converged")
            break

        w_mins.append(w_min)
    v_min = v[:,0]

    # Form eigenvector from linear combination of Lanczos vectors
    eigenvector = (v_min[:,None] * qs).sum(axis=0)
    eigenvector /= np.linalg.norm(eigenvector)
    return w_min, eigenvector


def geom_lanczos(geom, *args, base_gradient=None, **kwargs):
    """Wraps Lanczos algorithm for use with Geometry objects."""
    coords = geom.coords.copy()

    def grad_getter(coords):
        results = geom.get_energy_and_forces_at(coords)
        return -results["forces"]

    # The Geometry cache stores Cartesian forces. Match the coordinates and
    # force projection used by get_energy_and_forces_at before reusing them.
    cached_forces = getattr(geom, "_forces", None)
    if (
        base_gradient is None
        and cached_forces is not None
        and np.array_equal(geom.get_temporary_coords(coords), geom.cart_coords)
    ):
        forces = cached_forces.copy()
        geom.zero_frozen_forces(forces)
        if geom.coord_type != "cart":
            forces = geom.internal.transform_forces(forces)
        base_gradient = -forces

    return lanczos(coords, grad_getter, *args, base_gradient=base_gradient, **kwargs)
