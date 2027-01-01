"""Optional CUDA GPU-accelerated batched Weighted Bethe-Hessian spectral rank solver.

Standalone batched spectral module inspired by CARINA's weighted Bethe-Hessian spectral rank:
    H_ii(beta) = 1 + sum_{j != i} theta_ij^2 / (1 - theta_ij^2)
    H_ij(beta) = -theta_ij / (1 - theta_ij^2),   theta_ij = tanh(beta * J_ij)
with inverse temperature beta_c calibrated by bisection on (1 / n) sum_{i != j} theta_ij^2 = 1.

Filters out ferromagnetic (all-same-sign) mean modes by requiring each phase-splitting
eigenvector below the bulk edge to split nodes into two nontrivial groups (>= 2 nodes per
sign) whose nonzero cross-cut couplings average below -0.25 (by default) of the mean absolute
nonzero coupling. Modes that only cut a haplotype along its length (spatial harmonics of banded
overlap graphs) add none: the pieces that the signs of all modes leave are joined again wherever
they attract each other, and no more haplotypes are counted than there are groups of which every
two repel each other. Both rules depend on ratios of couplings only, so K_loc(c * J) = K_loc(J)
for every c > 0. Returns K_loc = 1 on haploid all-agreeing matrices and K_loc in {2..6} on
diploid/polyploid coupling matrices.

Note: This module is a standalone batched CPU/CUDA solver for downstream or custom
spectral-phasing workflows; `carina_core` executes its built-in OpenMP C++ eigensolver.
"""

from __future__ import annotations

import numpy as np


def _calibrate_beta_cpu(J: np.ndarray, n_bisect: int = 36) -> float:
    """Bisection solving (1 / n) * sum_{i != j} tanh(beta * J_ij)^2 = 1, in units of the largest |J_ij|."""
    n = J.shape[0]
    if n < 2:
        return 1.0
    abs_J = np.abs(J)
    np.fill_diagonal(abs_J, 0.0)
    max_j = float(abs_J.max())
    if not max_j > 0.0:
        return 1.0
    abs_J /= max_j
    lo = 0.0
    hi = 6.0
    for _ in range(12):
        th = np.tanh(hi * abs_J)
        if float((th * th).sum()) / n >= 1.0 or hi >= 1e4:
            break
        hi *= 2.0
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        th = np.tanh(mid * abs_J)
        val = float((th * th).sum()) / n
        if val < 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) / max_j


def _validate_coupling_matrix(J: np.ndarray) -> np.ndarray:
    J_arr = np.asarray(J, dtype=np.float64)
    if J_arr.ndim != 2 or J_arr.shape[0] != J_arr.shape[1]:
        raise ValueError(f"Expected 2D square coupling matrix J of shape (N, N), got {J_arr.shape}")
    if not np.all(np.isfinite(J_arr)):
        raise ValueError("Coupling matrix J must contain only finite values (no NaN or Inf)")
    if not np.allclose(J_arr, J_arr.T, rtol=1e-9, atol=1e-12):
        raise ValueError("Coupling matrix J must be symmetric")
    return J_arr.copy()


def _validate_beta(beta: float | None) -> float | None:
    if beta is None:
        return None
    b = float(beta)
    if not np.isfinite(b) or b < 0.0:
        raise ValueError(f"beta must be a finite non-negative float, got {beta!r}")
    return b


def build_bethe_hessian_cpu(J: np.ndarray, beta: float | None = None) -> tuple[np.ndarray, float]:
    """Construct the weighted Bethe-Hessian matrix on CPU (float64)."""
    J = _validate_coupling_matrix(J)
    beta = _validate_beta(beta)
    np.fill_diagonal(J, 0.0)
    if beta is None:
        beta = _calibrate_beta_cpu(J)
    th = np.tanh(beta * J)
    np.fill_diagonal(th, 0.0)
    th = np.clip(th, -0.96, 0.96)
    denom = 1.0 - th * th
    H = -(th / denom)
    diag = 1.0 + ((th * th) / denom).sum(axis=1)
    np.fill_diagonal(H, diag)
    return H, float(beta)


def _largest_clique(adjacent: np.ndarray) -> int:
    """Size of the largest set of vertices of which every two are adjacent."""

    def grow(size: int, open_: list[int]) -> int:
        best = size
        for i, v in enumerate(open_):
            if size + len(open_) - i <= best:
                break
            best = max(best, grow(size + 1, [w for w in open_[i + 1 :] if adjacent[v, w]]))
        return best

    return grow(0, list(range(adjacent.shape[0])))


def _count_repelling_groups(J: np.ndarray, sides: list[np.ndarray], scale: float, cross_cut_thr: float) -> int:
    """How many groups of nodes repel each other, once the pieces that attract each other are joined.

    The pieces are the nodes on the same side of every cut. Two pieces of one haplotype, side by side along
    it, attract each other; pieces of it that are far apart share no coupling and are joined through the others.
    """
    _, piece = np.unique(np.stack(sides, axis=1), axis=0, return_inverse=True)
    member = np.eye(int(piece.max()) + 1, dtype=np.float64)[piece.reshape(-1)]
    total = member.T @ J @ member
    edges = member.T @ (J != 0.0).astype(np.float64) @ member
    size = member.sum(axis=0)
    while total.shape[0] > 1:
        between = total.copy()
        np.fill_diagonal(between, -np.inf)
        a, b = sorted(np.unravel_index(int(np.argmax(between)), between.shape))
        if not between[a, b] > 0.0:
            break
        for m in (total, edges):
            m[a] += m[b]
            m[:, a] += m[:, b]
        size[a] += size[b]
        keep = np.arange(total.shape[0]) != b
        total, edges, size = total[np.ix_(keep, keep)], edges[np.ix_(keep, keep)], size[keep]
    large = size >= 2
    total, edges = total[np.ix_(large, large)], edges[np.ix_(large, large)]
    np.fill_diagonal(edges, 0.0)
    return _largest_clique((edges > 0.0) & (total < cross_cut_thr * scale * edges))


def _count_phase_modes_cpu(
    J: np.ndarray,
    evals: np.ndarray,
    evecs: np.ndarray,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
) -> int:
    """Count negative eigenvalues whose eigenvectors represent genuine anti-correlated phase splits."""
    n = J.shape[0]
    J = J.copy()
    np.fill_diagonal(J, 0.0)
    nonzero = J != 0.0
    if not nonzero.any():
        return 1
    scale = float(np.abs(J[nonzero]).mean())
    sides = []
    for m in range(min(n, 8)):
        if evals[m] >= bulk_margin:
            break
        v = evecs[:, m]
        pos = v >= 0.0
        neg = ~pos
        n_pos = int(pos.sum())
        n_neg = int(neg.sum())
        if n_pos < 2 or n_neg < 2:
            continue  # ferromagnetic mean mode (all-same-sign) -> NOT a phase split!
        cross = J[np.ix_(pos, neg)]
        cross = cross[cross != 0.0]
        if cross.size > 0 and float(cross.mean()) < cross_cut_thr * scale:
            sides.append(pos)
    if not sides:
        return 1
    return max(1, min(6, 1 + len(sides), _count_repelling_groups(J, sides, scale, cross_cut_thr)))


def bethe_hessian_spectral_rank(
    J: np.ndarray,
    beta: float | None = None,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
) -> tuple[int, np.ndarray, float]:
    """Compute local allelic rank K_loc in {1..6} on CPU, filtering ferromagnetic mean modes."""
    J_arr = _validate_coupling_matrix(J)
    beta = _validate_beta(beta)
    np.fill_diagonal(J_arr, 0.0)
    H, beta_used = build_bethe_hessian_cpu(J_arr, beta=beta)
    evals, evecs = np.linalg.eigh(H)
    k_loc = _count_phase_modes_cpu(J_arr, evals, evecs, bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr)
    return k_loc, evals, beta_used


def bethe_hessian_spectral_rank_batch(
    J_batch: np.ndarray,
    betas: np.ndarray | None = None,
    bulk_margin: float = -0.05,
    cross_cut_thr: float = -0.25,
    device: str = "auto",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batched Weighted Bethe-Hessian eigensolver (CPU or CUDA GPU) with exact parity."""
    J_arr = np.asarray(J_batch, dtype=np.float64)
    if J_arr.ndim != 3 or J_arr.shape[1] != J_arr.shape[2]:
        raise ValueError(f"Expected J_batch shape (B, N, N), got {J_arr.shape}")
    if not np.all(np.isfinite(J_arr)):
        raise ValueError("Coupling matrices in J_batch must contain only finite values (no NaN or Inf)")
    if not np.allclose(J_arr, np.swapaxes(J_arr, 1, 2), rtol=1e-9, atol=1e-12):
        raise ValueError("Coupling matrices in J_batch must be symmetric")
    B, N, _ = J_arr.shape
    if betas is not None:
        b_arr = np.asarray(betas, dtype=np.float64)
        if b_arr.shape != (B,) or not np.all(np.isfinite(b_arr)) or np.any(b_arr < 0.0):
            raise ValueError(f"betas must be a finite non-negative 1D array of length {B}")

    use_cuda = False
    torch = None
    if device in ("auto", "cuda"):
        try:
            import torch as _torch

            if _torch.cuda.is_available():
                torch = _torch
                use_cuda = True
            elif device == "cuda":
                raise RuntimeError("CUDA requested but torch.cuda.is_available() is False.")
        except ImportError:
            if device == "cuda":
                raise RuntimeError("CUDA requested but PyTorch is not installed.")

    if not use_cuda:
        k_locs = np.empty(B, dtype=np.int64)
        evals = np.empty((B, N), dtype=np.float64)
        betas_used = np.empty(B, dtype=np.float64)
        for b in range(B):
            bv = None if betas is None else float(betas[b])
            kl, ev, bu = bethe_hessian_spectral_rank(
                J_arr[b], beta=bv, bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr
            )
            k_locs[b] = kl
            evals[b] = ev
            betas_used[b] = bu
        return k_locs, evals, betas_used

    assert torch is not None
    dev = torch.device("cuda")
    Jt = torch.as_tensor(J_arr, dtype=torch.float64, device=dev)
    eye_mask = torch.eye(N, dtype=torch.bool, device=dev).unsqueeze(0)
    Jt = Jt.masked_fill(eye_mask, 0.0)

    if betas is None:
        abs_J = Jt.abs()
        max_j_raw = abs_J.amax(dim=(1, 2))
        is_zero = max_j_raw == 0.0
        max_j = torch.where(is_zero, torch.ones_like(max_j_raw), max_j_raw)
        abs_J = abs_J / max_j.view(B, 1, 1)
        lo = torch.zeros(B, dtype=torch.float64, device=dev)
        hi = torch.full_like(lo, 6.0)
        for _ in range(12):
            th = torch.tanh(hi.view(B, 1, 1) * abs_J)
            val = (th * th).sum(dim=(1, 2)) / float(N)
            hi = torch.where((val < 1.0) & (hi < 1e4), hi * 2.0, hi)
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            th = torch.tanh(mid.view(B, 1, 1) * abs_J)
            val = (th * th).sum(dim=(1, 2)) / float(N)
            lo = torch.where(val < 1.0, mid, lo)
            hi = torch.where(val >= 1.0, mid, hi)
        beta_t = torch.where(is_zero, torch.ones_like(lo), 0.5 * (lo + hi) / max_j)
    else:
        beta_t = torch.as_tensor(betas, dtype=torch.float64, device=dev)

    th = torch.tanh(beta_t.view(B, 1, 1) * Jt).masked_fill(eye_mask, 0.0).clamp(-0.96, 0.96)
    denom = 1.0 - th * th
    H = -(th / denom)
    diag = 1.0 + ((th * th) / denom).sum(dim=2)
    idx = torch.arange(N, device=dev)
    H[:, idx, idx] = diag

    evals_t, evecs_t = torch.linalg.eigh(H)
    torch.cuda.synchronize()
    evals_np = evals_t.cpu().numpy().astype(np.float64)
    evecs_np = evecs_t.cpu().numpy().astype(np.float64)
    betas_np = beta_t.cpu().numpy().astype(np.float64)

    k_locs = np.empty(B, dtype=np.int64)
    for b in range(B):
        k_locs[b] = _count_phase_modes_cpu(
            J_arr[b], evals_np[b], evecs_np[b], bulk_margin=bulk_margin, cross_cut_thr=cross_cut_thr
        )
    return k_locs, evals_np, betas_np
