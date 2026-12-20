"""Compiled block integration of TVEIT2025 (optional; numba).

The same algorithm as ``tveit2025._block_life_python``, operation for operation and in the same
order, compiled with numba when it is installed (extra ``fast``). The sums over windows are
sequential loops, as Python's ``sum`` is, so that the arithmetic matches the pure-Python loop.
Without numba, ``BLOCK_LIFE`` is None and the pure-Python loop is used.

Termination codes: 0 explicit failure, 1 shakedown, 2 cyclic steady state, 3 extrapolation after
max_blocks.
"""

from __future__ import annotations

import math

import numpy as np

TERMINATIONS = ("explicit_failure", "shakedown", "cyclic_steady_state", "max_block_extrapolation")

try:  # optional extra "fast"
    from numba import njit
except ImportError:  # pragma: no cover - exercised when numba is absent
    njit = None


def _effective_stress(hxx, hyy, hzz, hxy, hyz, hzx, lam, sqrt3):
    tr3 = (hxx + hyy + hzz) / 3.0
    sxx = hxx - tr3
    syy = hyy - tr3
    szz = hzz - tr3
    sxy = hxy
    syz = hyz
    szx = hzx
    J2 = 0.5 * (sxx * sxx + syy * syy + szz * szz) + (sxy * sxy + syz * syz + szx * szx)
    if J2 < 1e-20:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    J3 = (
        sxx * (syy * szz - syz * syz)
        - sxy * (sxy * szz - syz * szx)
        + szx * (sxy * syz - syy * szx)
    )
    J2_3 = J2 * J2 * J2
    sigma_e = math.sqrt(3.0 * J2) - lam * (1.0 - 6.75 * J3 * J3 / J2_3)
    a = sqrt3 / (2.0 * math.sqrt(J2)) - lam * 20.25 * J3 * J3 / (J2_3 * J2)
    b = lam * 13.5 * J3 / J2_3
    c = (2.0 / 3.0) * J2
    qxx = sxx * sxx + sxy * sxy + szx * szx
    qyy = sxy * sxy + syy * syy + syz * syz
    qzz = szx * szx + syz * syz + szz * szz
    qxy = sxx * sxy + sxy * syy + szx * syz
    qyz = sxy * szx + syy * syz + syz * szz
    qzx = sxx * szx + sxy * syz + szx * szz
    return (
        sigma_e,
        a * sxx + b * (qxx - c),
        a * syy + b * (qyy - c),
        a * szz + b * (qzz - c),
        a * sxy + b * qxy,
        a * syz + b * qyz,
        a * szx + b * qzx,
    )


def _window_sum(values, start, stop):
    total = 0.0
    for k in range(start, stop):
        total += values[k]
    return total


def _block_life(
    dev, I1, w, f_m1, A, C, K, L, lam, min_blocks, max_blocks, tol_alpha, tol_damage, window, sqrt3
):
    """(Nf, termination code, blocks): see ``tveit2025._block_life_python``."""
    n = I1.size
    alpha = np.zeros(6)
    D = 0.0
    block_damage = np.zeros(max_blocks)
    block_movement = np.zeros(max_blocks)
    block_beta = np.zeros(max_blocks)
    alpha_end = np.zeros((max_blocks + 1, 6))
    for block in range(1, max_blocks + 1):
        D_start = D
        movement = 0.0
        beta_peak = -np.inf
        for i in range(n):
            hxx = dev[0, i] - alpha[0]
            hyy = dev[1, i] - alpha[1]
            hzz = dev[2, i] - alpha[2]
            hxy = dev[3, i] - alpha[3]
            hyz = dev[4, i] - alpha[4]
            hzx = dev[5, i] - alpha[5]
            sigma_e, gxx, gyy, gzz, gxy, gyz, gzx = _effective_stress(
                hxx, hyy, hzz, hxy, hyz, hzx, lam, sqrt3
            )
            beta = (sigma_e + A * I1[i] - f_m1) / f_m1
            D_previous = D
            if i > 0 and beta > beta_peak:
                beta_peak = beta
            if i > 0 and beta >= 0 and sigma_e > 1e-14:
                dI1 = I1[i] - I1[i - 1]
                dxx = dev[0, i] - dev[0, i - 1]
                dyy = dev[1, i] - dev[1, i - 1]
                dzz = dev[2, i] - dev[2, i - 1]
                dxy = dev[3, i] - dev[3, i - 1]
                dyz = dev[4, i] - dev[4, i - 1]
                dzx = dev[5, i] - dev[5, i - 1]
                G_s = gxx * hxx + gyy * hyy + gzz * hzz + 2.0 * (gxy * hxy + gyz * hyz + gzx * hzx)
                G_ds = gxx * dxx + gyy * dyy + gzz * dzz + 2.0 * (gxy * dxy + gyz * dyz + gzx * dzx)
                denominator = f_m1 + C * G_s
                if abs(denominator) > 1e-14:
                    d_beta = (G_ds + A * dI1) / denominator
                    if d_beta > 0:
                        step = d_beta * C
                        alpha[0] += step * hxx
                        alpha[1] += step * hyy
                        alpha[2] += step * hzz
                        alpha[3] += step * hxy
                        alpha[4] += step * hyz
                        alpha[5] += step * hzx
                        movement += step * math.sqrt(
                            w[0] * hxx * hxx
                            + w[1] * hyy * hyy
                            + w[2] * hzz * hzz
                            + w[3] * hxy * hxy
                            + w[4] * hyz * hyz
                            + w[5] * hzx * hzx
                        )
                        D = D + d_beta * K * math.exp(L * beta)
            if D_previous < 1 and D >= 1:
                part = (1 - D_previous) / (D - D_previous) if D > D_previous else 1.0
                return (block - 1) + (i - 1 + part) / (n - 1), 0, block
        damage = D - D_start
        block_damage[block - 1] = damage
        block_movement[block - 1] = movement
        block_beta[block - 1] = beta_peak
        for k in range(6):
            alpha_end[block, k] = alpha[k]
        if block >= 2 and damage <= 0.0:
            return np.inf, 1, block
        if block >= max(min_blocks, 2 * window):
            drift_sq = 0.0
            for k in range(6):
                drift_sq += w[k] * (alpha_end[block, k] - alpha_end[block - window, k]) ** 2
            drift = math.sqrt(drift_sq)
            moved = _window_sum(block_movement, block - window, block)
            last = _window_sum(block_damage, block - window, block) / window
            before = _window_sum(block_damage, block - 2 * window, block - window) / window
            if drift <= tol_alpha * moved and abs(last - before) <= tol_damage * last:
                slope = (
                    _window_sum(block_beta, block - window, block)
                    - _window_sum(block_beta, block - 2 * window, block - window)
                ) / (window * window)
                remaining = (1 - D) / last
                if not (
                    slope < 0.0
                    and block_beta[block - 1] / -slope < min(remaining, max_blocks - block)
                ):
                    return block + remaining, 2, block
    count = min(window, max_blocks)
    last = _window_sum(block_damage, max_blocks - count, max_blocks) / count
    if last <= 0.0:
        return np.inf, 3, max_blocks
    return max_blocks + max(0.0, (1 - D) / last), 3, max_blocks


if njit is not None:
    _effective_stress = njit(cache=True)(_effective_stress)
    _window_sum = njit(cache=True)(_window_sum)
    BLOCK_LIFE = njit(cache=True)(_block_life)
else:
    BLOCK_LIFE = None
