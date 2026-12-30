#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
run_vcdm_m2_mnu_test_en.py (v1.2.0-en)
================================================================================
Targeted free neutrino mass sum (Sum m_nu >= 0, three degenerate massive species)
robustness check for VCDM-M2 (Delta k = 0) against flat LCDM (Delta k = 0) and
CPL w0waCDM (Delta k = +2) using Cobaya + CAMB.

Capabilities:
  --selftest    : Standalone parameter validation, NumPy 2.x / CAMB API audit,
                  Fermi-Dirac neutrino asymptotics, VCDM-M2 ODE benchmark, and
                  live CAMB/Cobaya integration test across mnu = 0, 0.06, 0.25 eV.
  --check       : Single-point likelihood evaluation on the selected CMB + SN suite.
  --profile     : Profile likelihood scan chi2(Sum m_nu) via Py-BOBYQA with warm
                  starts and JSON checkpointing.
  --mcmc        : Full Bayesian MCMC with free Sum m_nu in [0.0, 0.60] eV.
  --report-only : Rebuild the ASCII summary report and 4-panel PNG dashboard from
                  saved checkpoints and chains.

USAGE:
  python run_vcdm_m2_mnu_test_en.py --selftest
  python run_vcdm_m2_mnu_test_en.py --cmb camspec --sn none --profile --packages ./packages
  python run_vcdm_m2_mnu_test_en.py --cmb pactspt --sn desdovekie --mcmc --packages ./packages
  python run_vcdm_m2_mnu_test_en.py --cmb pactspt --sn desdovekie --report-only

Compatibility: Windows / Linux / macOS, Python 3.10--3.14, NumPy 1.x/2.x
(zero deprecated APIs), CAMB 2.0.5+, Cobaya 3.6.2+.
================================================================================
"""

from __future__ import annotations

import argparse
import copy
import gc
import json
import math
import os
import sys
import time
import warnings
from typing import Any, Dict, List, Optional, Sequence, Tuple


def _early_set_threads() -> None:
    """Apply --threads N to BLAS/OpenMP environment variables before importing NumPy."""
    argv = sys.argv[1:]
    n_thr: Optional[int] = None
    for idx, arg in enumerate(argv):
        if arg == "--threads" and idx + 1 < len(argv):
            try:
                n_thr = int(argv[idx + 1])
            except ValueError:
                pass
        elif arg.startswith("--threads="):
            try:
                n_thr = int(arg.split("=", 1)[1])
            except ValueError:
                pass
    if n_thr is not None and n_thr > 0:
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
            os.environ[var] = str(n_thr)


_early_set_threads()

import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq


# =============================================================================
# 1. CONSTANTS & NUMPY 2.x SAFE HELPERS
# =============================================================================
SCRIPT_VERSION = "v1.2.0-en"

K_BOLTZ_EV_PER_K = 8.617333262e-5
T_CMB_DEFAULT = 2.7255
N_EFF_DEFAULT = 3.044
OMEGA_GAMMA_H2_REF = 2.47298e-5  # Photon Omega_gamma * h^2 at T_CMB = 2.7255 K

# 32-node Gauss-Laguerre quadrature for exact Fermi-Dirac integrals
_LAG_Q, _LAG_W = np.polynomial.laguerre.laggauss(32)
_LAG_Q = np.asarray(_LAG_Q, dtype=np.float64)
_LAG_W = np.asarray(_LAG_W, dtype=np.float64)
_LAG_DEN = 1.0 + np.exp(-_LAG_Q)
_FD_NORM_ZERO = 7.0 * (math.pi ** 4) / 120.0

DEFAULT_MNU_GRID = [0.00, 0.03, 0.06, 0.09, 0.12, 0.16, 0.22]
NH_MIN_EV = 0.059
IH_MIN_EV = 0.100
CHI2_95_2SIDED = 3.841458820694124
CHI2_95_1SIDED = 2.705543454095404

_HILLIPOP_PATCHED = False


def trapezoid_integral(y: Sequence[float], x: Sequence[float]) -> float:
    """Cross-version trapezoidal integrator (NumPy 1.x and 2.x safe)."""
    y_arr = np.asarray(y, dtype=np.float64)
    x_arr = np.asarray(x, dtype=np.float64)
    if y_arr.ndim != 1 or x_arr.ndim != 1 or y_arr.size != x_arr.size:
        raise ValueError("trapezoid_integral requires 1D arrays of equal length.")
    if y_arr.size < 2:
        raise ValueError("trapezoid_integral requires at least 2 points.")
    if not (np.all(np.isfinite(y_arr)) and np.all(np.isfinite(x_arr))):
        raise ValueError("trapezoid_integral inputs must be finite.")
    fn = getattr(np, "trapezoid", None)
    if fn is not None:
        return float(fn(y_arr, x_arr))
    return float(0.5 * np.sum((y_arr[:-1] + y_arr[1:]) * np.diff(x_arr)))


def _validate_float(
    val: Any,
    name: str,
    min_val: Optional[float] = None,
    max_val: Optional[float] = None,
    strict_min: bool = False,
    strict_max: bool = False,
) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.number)):
        raise TypeError(f"Parameter '{name}' must be a real number, got {type(val).__name__}.")
    fval = float(val)
    if not math.isfinite(fval):
        raise ValueError(f"Parameter '{name}' must be finite, got {fval}.")
    if min_val is not None:
        if (strict_min and fval <= min_val) or ((not strict_min) and fval < min_val):
            op = ">" if strict_min else ">="
            raise ValueError(f"Parameter '{name}' must satisfy {name} {op} {min_val}, got {fval}.")
    if max_val is not None:
        if (strict_max and fval >= max_val) or ((not strict_max) and fval > max_val):
            op = "<" if strict_max else "<="
            raise ValueError(f"Parameter '{name}' must satisfy {name} {op} {max_val}, got {fval}.")
    return fval


def _validate_int(val: Any, name: str, min_val: int = 1) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"Parameter '{name}' must be an integer, got {type(val).__name__}.")
    ival = int(val)
    if ival < min_val:
        raise ValueError(f"Parameter '{name}' must be >= {min_val}, got {ival}.")
    return ival


# =============================================================================
# 2. EXACT FERMI-DIRAC NEUTRINOS (mnu >= 0) & EXACT VCDM-M2 ODE SOLVER
# =============================================================================
def exact_nu_rho_and_3p(
    a_arr: Sequence[float],
    mnu: float,
    nnu: float = N_EFF_DEFAULT,
    t_cmb: float = T_CMB_DEFAULT,
    num_massive: int = 3,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Compute exact physical energy density and 3*pressure (both normalized as Omega * h^2)
    for degenerate massive neutrinos (standard DESI DR2 / CAMB share_delta_neff=True).
    Smooth and exact from mnu = 0.0 eV to arbitrary mnu > 0 without approximations.
    Does not mutate input arrays.
    """
    mnu_f = _validate_float(mnu, "mnu", min_val=0.0, max_val=20.0)
    nnu_f = _validate_float(nnu, "nnu", min_val=0.0, max_val=20.0, strict_min=True)
    tcmb_f = _validate_float(t_cmb, "t_cmb", min_val=0.1, max_val=100.0)
    n_mass = _validate_int(num_massive, "num_massive", min_val=1)

    a = np.array(a_arr, dtype=np.float64, copy=True)
    if a.ndim != 1 or a.size == 0:
        raise ValueError("a_arr must be a non-empty 1D array.")
    if not np.all(np.isfinite(a)) or np.any(a <= 0.0):
        raise ValueError("All scale factors a_arr must be finite and strictly positive.")

    om_g_h2 = OMEGA_GAMMA_H2_REF * ((tcmb_f / T_CMB_DEFAULT) ** 4)
    om_nu_massless_tot_h2 = om_g_h2 * (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)) * nnu_f

    inv_a4 = 1.0 / (a ** 4)
    if mnu_f == 0.0:
        rho_h2 = om_nu_massless_tot_h2 * inv_a4
        p3_h2 = rho_h2.copy()
        return rho_h2, p3_h2

    m_i = mnu_f / float(n_mass)
    t_nu_eff = tcmb_f * ((4.0 / 11.0) ** (1.0 / 3.0)) * ((nnu_f / float(n_mass)) ** 0.25)
    y0 = m_i / (K_BOLTZ_EV_PER_K * t_nu_eff)

    y = a * y0
    q2 = _LAG_Q[None, :] ** 2
    y2 = y[:, None] ** 2
    root = np.sqrt(q2 + y2)
    w_eff = (_LAG_W / _LAG_DEN)[None, :]

    i_rho = np.sum(w_eff * q2 * root, axis=1)
    i_3p = np.sum(w_eff * (q2 * q2) / root, axis=1)

    rho_h2 = om_nu_massless_tot_h2 * inv_a4 * (i_rho / _FD_NORM_ZERO)
    p3_h2 = om_nu_massless_tot_h2 * inv_a4 * (i_3p / _FD_NORM_ZERO)
    return rho_h2, p3_h2


def solve_vcdm_m2_ode(
    H0: float,
    ombh2: float,
    omch2: float,
    mnu: float,
    nnu: float = N_EFF_DEFAULT,
    t_cmb: float = T_CMB_DEFAULT,
    n_grid: int = 640,
    a_min: float = 1.0e-5,
) -> Dict[str, Any]:
    """
    Solve the exact 0-parameter VCDM-M2 background equation:
        E^2(N) = F(N) + alpha_tilde * (-E'(N) / E^2(N))
    subject to exact spatial flatness u(0) = 1.0, with exact Fermi-Dirac massive neutrinos.
    """
    H0_f = _validate_float(H0, "H0", min_val=20.0, max_val=150.0)
    omb_f = _validate_float(ombh2, "ombh2", min_val=1e-4, max_val=0.2)
    omc_f = _validate_float(omch2, "omch2", min_val=1e-4, max_val=1.0)
    mnu_f = _validate_float(mnu, "mnu", min_val=0.0, max_val=10.0)
    nnu_f = _validate_float(nnu, "nnu", min_val=0.1, max_val=20.0)
    tcmb_f = _validate_float(t_cmb, "t_cmb", min_val=0.1, max_val=100.0)
    ng = _validate_int(n_grid, "n_grid", min_val=100)
    amin_f = _validate_float(a_min, "a_min", min_val=1e-7, max_val=1e-3)

    h_lit = H0_f / 100.0
    h2 = h_lit * h_lit

    N_arr = np.linspace(math.log(amin_f), 0.0, ng, dtype=np.float64)
    a_arr = np.exp(N_arr)
    a_arr[-1] = 1.0
    step_h = float(N_arr[1] - N_arr[0])

    om_cb0 = (omb_f + omc_f) / h2
    om_g0 = (OMEGA_GAMMA_H2_REF * ((tcmb_f / T_CMB_DEFAULT) ** 4)) / h2
    nu_rho_h2, nu_3p_h2 = exact_nu_rho_and_3p(a_arr, mnu_f, nnu=nnu_f, t_cmb=tcmb_f, num_massive=3)
    om_nu = nu_rho_h2 / h2
    p3_nu = nu_3p_h2 / h2

    inv_a3 = np.exp(-3.0 * N_arr)
    inv_a4 = np.exp(-4.0 * N_arr)

    F_arr = om_cb0 * inv_a3 + om_g0 * inv_a4 + om_nu
    Fp_arr = -3.0 * om_cb0 * inv_a3 - 4.0 * om_g0 * inv_a4 - (3.0 * om_nu + p3_nu)

    F0 = float(F_arr[-1])
    if F0 >= 0.995 or F0 <= 0.005:
        raise ValueError(f"Unphysical matter+radiation density at z=0: F(0)={F0:.5f}.")
    om_de0 = 1.0 - F0

    inv_h = 1.0 / step_h
    inv_2h = 0.5 / step_h
    c_bdf2 = 1.5 / step_h

    def integrate_q(alpha_tilde: float) -> np.ndarray:
        q = np.empty(ng, dtype=np.float64)
        coef = 2.0 / alpha_tilde
        q[0] = 0.5 * alpha_tilde * (-float(Fp_arr[0])) / (float(F_arr[0]) ** 1.5)

        F1 = float(F_arr[1])
        Fp1 = float(Fp_arr[1])
        qk = 0.5 * alpha_tilde * (-Fp1) / (F1 ** 1.5)
        rhs1 = -q[0] * inv_h + Fp1
        for _ in range(12):
            s = math.sqrt(F1 + qk)
            g = inv_h * qk + rhs1 + coef * (s * (F1 + qk)) * qk
            gp = inv_h + coef * s * (F1 + 2.5 * qk)
            dq = g / gp
            qn = qk - dq
            if qn <= 0.0:
                qn = 0.5 * qk
            qk = qn
            if abs(dq) <= 1e-13 * max(qk, 1e-30):
                break
        q[1] = qk

        for k in range(2, ng):
            Fk = float(F_arr[k])
            Fpk = float(Fp_arr[k])
            rhs = (-4.0 * q[k - 1] + q[k - 2]) * inv_2h + Fpk
            if q[k - 1] < 1e-4 * Fk:
                qk = 0.5 * alpha_tilde * (-Fpk) / (Fk ** 1.5)
            else:
                qk = q[k - 1]
            for _ in range(12):
                s = math.sqrt(Fk + qk)
                g = c_bdf2 * qk + rhs + coef * (s * (Fk + qk)) * qk
                gp = c_bdf2 + coef * s * (Fk + 2.5 * qk)
                dq = g / gp
                qn = qk - dq
                if qn <= 0.0:
                    qn = 0.5 * qk
                qk = qn
                if abs(dq) <= 1e-13 * max(qk, 1e-30):
                    break
            q[k] = qk
        return q

    def shoot_res(alpha_tilde: float) -> float:
        return float(integrate_q(alpha_tilde)[-1]) - om_de0

    a_lo, a_hi = 0.05, 8.0
    f_lo = shoot_res(a_lo)
    while f_lo > 0.0 and a_lo > 1e-5:
        a_lo *= 0.25
        f_lo = shoot_res(a_lo)
    f_hi = shoot_res(a_hi)
    while f_hi < 0.0 and a_hi < 1e4:
        a_hi *= 2.5
        f_hi = shoot_res(a_hi)
    if f_lo * f_hi > 0.0:
        raise RuntimeError(f"VCDM-M2 shooting bracket failed: f({a_lo})={f_lo}, f({a_hi})={f_hi}")

    alpha_tilde = float(brentq(shoot_res, a_lo, a_hi, xtol=1e-12, rtol=1e-12, maxiter=80))
    q_arr = integrate_q(alpha_tilde)
    s0 = om_de0 / alpha_tilde

    lnq = np.log(q_arr)
    dlnq = np.empty(ng, dtype=np.float64)
    dlnq[2:-2] = (-lnq[4:] + 8.0 * lnq[3:-1] - 8.0 * lnq[1:-3] + lnq[:-4]) / (12.0 * step_h)
    dlnq[0] = (-3.0 * lnq[0] + 4.0 * lnq[1] - lnq[2]) / (2.0 * step_h)
    dlnq[1] = (lnq[2] - lnq[0]) / (2.0 * step_h)
    dlnq[-2] = (lnq[-1] - lnq[-3]) / (2.0 * step_h)
    dlnq[-1] = (-2.0 * s0 - float(Fp_arr[-1])) / om_de0

    w_arr = -1.0 - dlnq / 3.0
    w0 = float(w_arr[-1])

    z_cross = float("nan")
    wp1 = w_arr + 1.0
    idx_cross = np.where((wp1[:-1] < 0.0) & (wp1[1:] >= 0.0))[0]
    if idx_cross.size > 0:
        ic = int(idx_cross[-1])
        frac = -float(wp1[ic]) / float(wp1[ic + 1] - wp1[ic])
        N_cross = float(N_arr[ic] + frac * step_h)
        z_cross = math.exp(-N_cross) - 1.0

    E_arr = np.sqrt(F_arr + q_arr)
    return {
        "a": a_arr,
        "N": N_arr,
        "w": w_arr,
        "E": E_arr,
        "q": q_arr,
        "F": F_arr,
        "alpha_tilde": alpha_tilde,
        "s0": s0,
        "w0": w0,
        "z_cross": z_cross,
        "om_de0": om_de0,
        "om_nu0": float(om_nu[-1]),
    }


# =============================================================================
# 3. LIKELIHOOD COMPATIBILITY PATCHES (HiLLiPoP, ACT DR6, SPT-3G D1 / candl)
# =============================================================================
def patch_hillipop_memory() -> None:
    """In-place symmetrization patch for HiLLiPoP 29758x29758 invcov (saves ~13.2 GB RAM)."""
    global _HILLIPOP_PATCHED
    if _HILLIPOP_PATCHED:
        return
    try:
        from planck_2020_hillipop import hillipop as hmod
        if hasattr(hmod, "Hillipop"):
            def _fast_inplace_invcov(self: Any, filename: str) -> np.ndarray:
                from astropy.io import fits
                with fits.open(filename) as hdul:
                    mat = np.asarray(hdul[0].data, dtype=np.float64)
                n = mat.shape[0]
                iu = np.triu_indices(n, k=1)
                mat[(iu[1], iu[0])] = mat[iu]
                return mat

            hmod.Hillipop._read_invcovmatrix = _fast_inplace_invcov
            _HILLIPOP_PATCHED = True
            print("  [RAM-PATCH] HiLLiPoP _read_invcovmatrix switched to in-place symmetrization.", flush=True)
    except Exception:
        pass


def has_act_dr6_lensing_data() -> bool:
    """Check whether ACT DR6 lensing v1.2 data is unpacked inside act_dr6_lenslike/data/v1.2."""
    try:
        import act_dr6_lenslike
        v12_dir = os.path.join(os.path.dirname(act_dr6_lenslike.__file__), "data", "v1.2")
        return os.path.isdir(v12_dir) and len(os.listdir(v12_dir)) > 0
    except Exception:
        return False


class _JnpCompatProxy:
    """Compatibility proxy for candl 2.2.0 with JAX 0.5+/0.6+ (Python 3.14)."""
    def __init__(self, orig_jnp: Any) -> None:
        self._orig = orig_jnp

    def _to_arr(self, a: Any) -> Any:
        if isinstance(a, (list, tuple)):
            return self._orig.asarray(a)
        return a

    def atleast_1d(self, *arys: Any) -> Any:
        return self._orig.atleast_1d(*(self._to_arr(a) for a in arys))

    def atleast_2d(self, *arys: Any) -> Any:
        return self._orig.atleast_2d(*(self._to_arr(a) for a in arys))

    def atleast_3d(self, *arys: Any) -> Any:
        return self._orig.atleast_3d(*(self._to_arr(a) for a in arys))

    def dot(self, a: Any, b: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.dot(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def matmul(self, x1: Any, x2: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.matmul(self._to_arr(x1), self._to_arr(x2), *args, **kwargs)

    def inner(self, a: Any, b: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.inner(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def outer(self, a: Any, b: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.outer(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def sum(self, a: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.sum(self._to_arr(a), *args, **kwargs)

    def mean(self, a: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.mean(self._to_arr(a), *args, **kwargs)

    def sqrt(self, x: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.sqrt(self._to_arr(x), *args, **kwargs)

    def abs(self, x: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.abs(self._to_arr(x), *args, **kwargs)

    def exp(self, x: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.exp(self._to_arr(x), *args, **kwargs)

    def log(self, x: Any, *args: Any, **kwargs: Any) -> Any:
        return self._orig.log(self._to_arr(x), *args, **kwargs)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._orig, name)


def _patch_candl_jax_compat() -> int:
    """Attach _JnpCompatProxy to loaded candl.* modules without mutating global jax.numpy."""
    patched = 0
    for m_name, m_obj in list(sys.modules.items()):
        if m_obj is None:
            continue
        if m_name == "candl" or m_name.startswith("candl."):
            cur_jnp = getattr(m_obj, "jnp", None)
            if cur_jnp is not None and not isinstance(cur_jnp, _JnpCompatProxy):
                mod_nm = getattr(cur_jnp, "__name__", "")
                if mod_nm.startswith("jax"):
                    setattr(m_obj, "jnp", _JnpCompatProxy(cur_jnp))
                    patched += 1
    return patched


def _filter_candl_priors_no_tau(priors_list: Any) -> Tuple[List[Any], List[str]]:
    """Remove internal candl Gaussian prior on tau to prevent double-counting with LoLLiPoP."""
    tau_names = {"tau", "tau_reio", "optical_depth"}
    kept, dropped = [], []
    for pr in (priors_list or []):
        p_names = list(getattr(pr, "par_names", []) or [])
        if any(str(p).lower() in tau_names for p in p_names):
            dropped.extend(p_names)
        else:
            kept.append(pr)
    return kept, dropped


def build_spt_d1_lite_cobaya_entry() -> Tuple[str, Dict[str, Any], Dict[str, Any]]:
    """
    Cobaya 3.6.2 wrapper for SPT-3G D1 TnE_lite (consistent with run_vcdm_m2_full_benchmark_en.py):
    registers required calibration parameters (Tcal, Ecal), uses FIRASmuK2 units, drops tau prior.
    """
    import candl
    import spt_candl_data
    from cobaya.likelihood import Likelihood

    n_patched = _patch_candl_jax_compat()
    if n_patched > 0:
        print(f"  [JAX-PATCH] Activated _JnpCompatProxy for {n_patched} candl.* modules.", flush=True)

    def _init_candl_like(quiet: bool = False) -> Tuple[Any, List[str]]:
        try:
            lk = candl.Like(spt_candl_data.SPT3G_D1_TnE_lite, feedback=not quiet)
        except TypeError:
            lk = candl.Like(spt_candl_data.SPT3G_D1_TnE_lite)
        kept, dropped = _filter_candl_priors_no_tau(getattr(lk, "priors", []))
        lk.priors = kept
        return lk, dropped

    probe, dropped_tau = _init_candl_like(quiet=True)
    if dropped_tau:
        print(f"  [SPT-3G D1] Dropped internal candl prior on {dropped_tau} (using Planck LoLLiPoP).", flush=True)

    ells_probe = getattr(probe, "ells", None)
    if ells_probe is not None and len(ells_probe) >= 2:
        ell_min_req = int(ells_probe[0])
        ell_max_req = int(ells_probe[-1])
    else:
        ell_min_req = int(getattr(probe, "ell_min", 2))
        ell_max_req = int(getattr(probe, "ell_max", 4000))

    nuis_names = list(getattr(probe, "required_nuisance_parameters", []))
    candl_priors: Dict[str, Any] = {}
    for pr in getattr(probe, "priors", []):
        p_names = list(getattr(pr, "par_names", []) or [])
        for pn in p_names:
            if pn not in nuis_names:
                nuis_names.append(pn)
            if len(p_names) == 1:
                candl_priors[pn] = pr

    extra_params: Dict[str, Any] = {}
    for pn in nuis_names:
        pr = candl_priors.get(pn, None)
        if pr is not None and hasattr(pr, "central_value") and hasattr(pr, "prior_std"):
            cv = float(np.atleast_1d(pr.central_value)[0])
            sd = float(np.atleast_1d(pr.prior_std)[0])
            extra_params[pn] = {
                "prior": {"min": cv - 5.0 * sd, "max": cv + 5.0 * sd},
                "ref": {"dist": "norm", "loc": cv, "scale": 0.5 * sd},
                "proposal": 0.5 * sd,
            }
        else:
            extra_params[pn] = {
                "prior": {"min": 0.8, "max": 1.2},
                "ref": {"dist": "norm", "loc": 1.0, "scale": 0.005},
                "proposal": 0.004,
            }

    class SPT3GD1LiteCobaya(Likelihood):
        def initialize(self) -> None:
            _patch_candl_jax_compat()
            self._like, _ = _init_candl_like(quiet=True)
            ells_attr = getattr(self._like, "ells", None)
            if ells_attr is not None and len(ells_attr) >= 2:
                self._ell_min = int(ells_attr[0])
                self._ell_max = int(ells_attr[-1])
            else:
                self._ell_min = int(getattr(self._like, "ell_min", ell_min_req))
                self._ell_max = int(getattr(self._like, "ell_max", ell_max_req))
            self._nuis = list(nuis_names)

        def get_requirements(self) -> Dict[str, Any]:
            req: Dict[str, Any] = {"Cl": {"tt": self._ell_max, "te": self._ell_max, "ee": self._ell_max}}
            for pn in self._nuis:
                req[pn] = None
            return req

        def logp(self, **params_values: Any) -> float:
            cls = self.provider.get_Cl(ell_factor=True, units="FIRASmuK2")
            l0, l1 = self._ell_min, self._ell_max
            ell = np.arange(l0, l1 + 1, dtype=float)
            dl_dict = {
                "TT": np.asarray(cls["tt"][l0 : l1 + 1], dtype=float),
                "TE": np.asarray(cls["te"][l0 : l1 + 1], dtype=float),
                "EE": np.asarray(cls["ee"][l0 : l1 + 1], dtype=float),
                "ell": ell,
            }
            pars: Dict[str, Any] = {"Dl": dl_dict}
            for pn in self._nuis:
                pars[pn] = float(params_values[pn])
            val = float(self._like.log_like(pars))
            return val if math.isfinite(val) else -np.inf

    return "spt3g_d1_tne_lite", {"external": SPT3GD1LiteCobaya}, extra_params


# =============================================================================
# 4. COBAYA CAMB SUBCLASS FOR VCDM-M2 WITH ARBITRARY FREE mnu
# =============================================================================
def build_vcdm_m2_camb_class() -> Any:
    """Build Cobaya CAMB subclass injecting exact VCDM-M2 w(a) for current (H0, ombh2, omch2, mnu)."""
    from cobaya.theories.camb import CAMB as CobayaCAMB

    class VCDMM2CAMB(CobayaCAMB):
        def set(self, params_values_dict: Dict[str, Any], state: Dict[str, Any]) -> Any:
            params = super().set(params_values_dict, state)
            if params is None:
                return None
            try:
                if "mnu" in params_values_dict:
                    mnu_val = float(params_values_dict["mnu"])
                elif hasattr(self, "extra_args") and "mnu" in self.extra_args:
                    mnu_val = float(self.extra_args["mnu"])
                else:
                    mnu_val = float(params.omnuh2) * 93.048
                if mnu_val < 0.0:
                    return None
                nnu_val = float(self.extra_args.get("nnu", N_EFF_DEFAULT))
                tcmb_val = float(self.extra_args.get("TCMB", T_CMB_DEFAULT))
                sol = solve_vcdm_m2_ode(
                    H0=float(params.H0),
                    ombh2=float(params.ombh2),
                    omch2=float(params.omch2),
                    mnu=mnu_val,
                    nnu=nnu_val,
                    t_cmb=tcmb_val,
                    n_grid=640,
                    a_min=1.0e-5,
                )
                params.set_dark_energy_w_a(sol["a"], sol["w"], dark_energy_model="ppf")
            except Exception:
                return None
            return params

    return VCDMM2CAMB


# =============================================================================
# 5. COBAYA INFO BUILDER (ALL CMB + SN DATASETS, PROFILE OR MCMC)
# =============================================================================
def build_likelihoods_and_extras(
    cmb_mode: str,
    sn_mode: str,
    packages_path: str,
) -> Tuple[Dict[str, Any], Dict[str, Any], bool]:
    likes: Dict[str, Any] = {
        "planck_2018_lowl.TT": None,
        "planck_2020_lollipop.lowlE": None,
        "bao.desi_dr2": None,
    }
    extra_like_params: Dict[str, Any] = {}
    use_act_lens = False

    if cmb_mode == "camspec":
        likes["planck_NPIPE_highl_CamSpec.TTTEEE"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode == "plik_lite":
        likes["planck_2018_highl_plik.TTTEEE_lite_native"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode == "hillipop":
        patch_hillipop_memory()
        likes["planck_2020_hillipop.TTTEEE"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode in ("pact", "pactspt"):
        likes["act_dr6_cmbonly.PlanckActCut"] = None
        likes["act_dr6_cmbonly"] = None
        extra_like_params["A_act"] = {
            "prior": {"dist": "norm", "loc": 1.0, "scale": 0.003},
            "ref": {"dist": "norm", "loc": 1.0, "scale": 0.003},
            "proposal": 0.002,
            "latex": r"A_{\rm ACT}",
        }
        extra_like_params["P_act"] = {
            "prior": {"min": 0.9, "max": 1.1},
            "ref": {"dist": "norm", "loc": 1.0, "scale": 0.01},
            "proposal": 0.005,
            "latex": r"p_{\rm ACT}",
        }
        if has_act_dr6_lensing_data():
            likes["act_dr6_lenslike.ACTDR6LensLike"] = {
                "lens_only": False,
                "stop_at_error": True,
                "lmax": 4000,
                "variant": "actplanck_baseline",
            }
            use_act_lens = True
        else:
            print("  [INFO] ACT DR6 Lensing v1.2 not found -> using PR4 Lensing.", flush=True)
            likes["planckpr4lensing.PlanckPR4Lensing"] = None
        if cmb_mode == "pactspt":
            spt_k, spt_cfg, spt_pars = build_spt_d1_lite_cobaya_entry()
            likes[spt_k] = spt_cfg
            extra_like_params.update(spt_pars)
    else:
        raise ValueError(f"Unknown --cmb mode: {cmb_mode}")

    if sn_mode == "none":
        pass
    elif sn_mode == "pantheonplus":
        likes["sn.pantheonplus"] = None
    elif sn_mode == "desy5":
        likes["sn.desy5"] = None
    elif sn_mode == "desdovekie":
        likes["sn.desdovekie"] = None
    elif sn_mode == "union3":
        likes["sn.union3"] = None
    else:
        raise ValueError(f"Unknown --sn mode: {sn_mode}")

    return likes, extra_like_params, use_act_lens


def build_cobaya_info(
    mode: str,
    cmb_mode: str,
    sn_mode: str,
    packages_path: str,
    fixed_mnu: Optional[float] = None,
    warm_start: Optional[Dict[str, float]] = None,
) -> Dict[str, Any]:
    if mode not in ("lcdm", "vcdm_m2", "cpl"):
        raise ValueError(f"Unsupported model: {mode}")

    likes, extra_like_params, use_act_lens = build_likelihoods_and_extras(cmb_mode, sn_mode, packages_path)

    extra_args: Dict[str, Any] = {
        "num_massive_neutrinos": 3,
        "neutrino_hierarchy": "degenerate",
        "nnu": N_EFF_DEFAULT,
        "TCMB": T_CMB_DEFAULT,
        "dark_energy_model": "ppf",
        "halofit_version": "mead2020",
        "bbn_predictor": "PArthENoPE_880.2_standard.dat",
        "lens_potential_accuracy": 4 if use_act_lens else (2 if cmb_mode in ("pact", "pactspt") else 1),
    }
    if cmb_mode in ("pact", "pactspt"):
        extra_args["lAccuracyBoost"] = 1.2

    ref_center = {
        "logA": 3.046,
        "ns": 0.966,
        "H0": 67.35 if mode != "lcdm" else 68.05,
        "ombh2": 0.02235,
        "omch2": 0.1190 if mode != "lcdm" else 0.1182,
        "tau": 0.056,
        "w": -0.78,
        "wa": -0.65,
    }
    if warm_start:
        for k, v in warm_start.items():
            if k in ref_center and math.isfinite(float(v)):
                ref_center[k] = float(v)

    ref_scale = {
        "logA": 0.008 if warm_start else 0.015,
        "ns": 0.003 if warm_start else 0.005,
        "H0": 0.25 if warm_start else 0.55,
        "ombh2": 0.00010 if warm_start else 0.00018,
        "omch2": 0.0006 if warm_start else 0.0012,
        "tau": 0.004 if warm_start else 0.007,
        "w": 0.04 if warm_start else 0.08,
        "wa": 0.12 if warm_start else 0.25,
    }

    params: Dict[str, Any] = {
        "logA": {
            "prior": {"min": 2.6, "max": 3.5},
            "ref": {"dist": "norm", "loc": ref_center["logA"], "scale": ref_scale["logA"]},
            "proposal": 0.010,
            "drop": True,
            "latex": r"\ln(10^{10} A_\mathrm{s})",
        },
        "As": {"value": "lambda logA: 1e-10*np.exp(logA)", "latex": r"A_\mathrm{s}"},
        "ns": {
            "prior": {"min": 0.88, "max": 1.05},
            "ref": {"dist": "norm", "loc": ref_center["ns"], "scale": ref_scale["ns"]},
            "proposal": 0.004,
            "latex": r"n_\mathrm{s}",
        },
        "H0": {
            "prior": {"min": 50.0, "max": 85.0},
            "ref": {"dist": "norm", "loc": ref_center["H0"], "scale": ref_scale["H0"]},
            "proposal": 0.40,
            "latex": r"H_0",
        },
        "ombh2": {
            "prior": {"min": 0.018, "max": 0.027},
            "ref": {"dist": "norm", "loc": ref_center["ombh2"], "scale": ref_scale["ombh2"]},
            "proposal": 0.00012,
            "latex": r"\Omega_\mathrm{b} h^2",
        },
        "omch2": {
            "prior": {"min": 0.08, "max": 0.16},
            "ref": {"dist": "norm", "loc": ref_center["omch2"], "scale": ref_scale["omch2"]},
            "proposal": 0.0010,
            "latex": r"\Omega_\mathrm{c} h^2",
        },
        "tau": {
            "prior": {"min": 0.01, "max": 0.14},
            "ref": {"dist": "norm", "loc": ref_center["tau"], "scale": ref_scale["tau"]},
            "proposal": 0.005,
            "latex": r"\tau_\mathrm{reio}",
        },
        "omegam": {"latex": r"\Omega_\mathrm{m}"},
        "sigma8": {"latex": r"\sigma_8"},
        "S8": {
            "derived": "lambda sigma8, omegam: sigma8*np.sqrt(omegam/0.3)",
            "latex": r"S_8",
        },
    }

    for pname, pspec in extra_like_params.items():
        if pname not in params:
            params[pname] = dict(pspec)

    if fixed_mnu is not None:
        mnu_val = _validate_float(fixed_mnu, "fixed_mnu", min_val=0.0, max_val=2.0)
        params["mnu"] = mnu_val
    else:
        params["mnu"] = {
            "prior": {"min": 0.0, "max": 0.60},
            "ref": {"dist": "norm", "loc": 0.06, "scale": 0.02},
            "proposal": 0.025,
            "latex": r"\sum m_\nu",
        }

    if mode == "cpl":
        params["w"] = {
            "prior": {"min": -2.0, "max": -0.2},
            "ref": {"dist": "norm", "loc": ref_center["w"], "scale": ref_scale["w"]},
            "proposal": 0.06,
            "latex": r"w_0",
        }
        params["wa"] = {
            "prior": {"min": -3.0, "max": 1.5},
            "ref": {"dist": "norm", "loc": ref_center["wa"], "scale": ref_scale["wa"]},
            "proposal": 0.18,
            "latex": r"w_a",
        }
    elif mode == "lcdm":
        extra_args["w"] = -1.0
        extra_args["wa"] = 0.0

    if mode == "vcdm_m2":
        theory_cfg: Dict[str, Any] = {
            "camb": {"external": build_vcdm_m2_camb_class(), "extra_args": extra_args}
        }
    else:
        theory_cfg = {"camb": {"extra_args": extra_args}}

    return {
        "packages_path": os.path.abspath(packages_path),
        "theory": theory_cfg,
        "likelihood": likes,
        "params": params,
    }


# =============================================================================
# 6. RUNNERS: SELFTEST, CHECK, PROFILE SCAN, MCMC
# =============================================================================
def _extract_scalar(pt: Any, key: str, default: float = float("nan")) -> float:
    try:
        val = pt[key]
        if hasattr(val, "iloc"):
            return float(val.iloc[0])
        if isinstance(val, (np.ndarray, list, tuple)):
            return float(val[0])
        return float(val)
    except Exception:
        return default


def _reference_point_dict(model: Any) -> Dict[str, float]:
    ref_val = model.prior.reference(max_tries=40, warn_if_no_ref=False)
    if isinstance(ref_val, dict):
        return {k: float(v) for k, v in ref_val.items()}
    p_names = getattr(model.prior, "params", None)
    if p_names is None:
        p_names = list(model.parameterization.sampled_params().keys())
    else:
        p_names = list(p_names)
    arr = np.asarray(ref_val, dtype=float).ravel()
    return {k: float(v) for k, v in zip(p_names, arr)}


def _fix_nominal_nuisances_for_check(pt_dict: Dict[str, float]) -> Dict[str, float]:
    out = dict(pt_dict)
    cal_exact = {"A_planck", "A_act", "P_act", "calTE", "calEE", "A_pol"}
    for k in list(out.keys()):
        kl = k.lower()
        if k in cal_exact or kl.startswith(("cal", "tcal", "ecal", "a_act", "p_act", "a_planck")):
            out[k] = 1.0
    return out


def run_selftest() -> None:
    print(f"=== SELFTEST run_vcdm_m2_mnu_test_en.py ({SCRIPT_VERSION}) ===", flush=True)

    # 1. Negative validation tests
    neg_ok = 0
    neg_cases = [
        lambda: exact_nu_rho_and_3p([1.0], -0.01),
        lambda: exact_nu_rho_and_3p([0.0, 1.0], 0.06),
        lambda: exact_nu_rho_and_3p([1.0], True),
        lambda: solve_vcdm_m2_ode(67.3, 0.0224, 0.119, -0.05),
        lambda: solve_vcdm_m2_ode(float("nan"), 0.0224, 0.119, 0.06),
        lambda: trapezoid_integral([1.0, 2.0], [0.0]),
    ]
    for fn in neg_cases:
        try:
            fn()
        except (TypeError, ValueError):
            neg_ok += 1
    assert neg_ok == len(neg_cases), f"Negative validation failed: {neg_ok}/{len(neg_cases)}"
    print(f"[PASS] 1/6 Negative parameter validation ({neg_ok}/{len(neg_cases)} caught).", flush=True)

    # 2. NumPy 2.x & CAMB 2.0.5 API audit
    with open(__file__, "r", encoding="utf-8") as fh:
        src = fh.read()
    banned_tokens = [
        "np." + "trapz(",
        "integrate." + "trapz(",
        "np." + "in1d(",
        "np." + "row_stack(",
        "np." + "product(",
        'extra_args["lens_' + 'margin"]',
    ]
    found_banned = [tok for tok in banned_tokens if tok in src]
    assert not found_banned, f"Banned tokens found in script: {found_banned}"
    xg = np.linspace(0.0, math.pi, 1001)
    assert abs(trapezoid_integral(np.sin(xg), xg) - 2.0) < 1e-5
    print("[PASS] 2/6 NumPy 2.x & CAMB 2.0.5 API audit clean (0 banned APIs).", flush=True)

    # 3. Fermi-Dirac asymptotic limits (mnu = 0 & 0.30 eV at a=1e-5, 1e-2, 1.0)
    a_test = np.array([1e-5, 1e-2, 1.0], dtype=np.float64)
    a_copy = a_test.copy()
    r0, p30 = exact_nu_rho_and_3p(a_test, 0.0)
    assert np.array_equal(a_test, a_copy), "Input array mutated!"
    assert np.max(np.abs(p30 / r0 - 1.0)) < 1e-12
    r_m, p3_m = exact_nu_rho_and_3p(a_test, 0.30)
    assert abs(p3_m[0] / r_m[0] - 1.0) < 1e-4, "Early-time massive nu not relativistic"
    assert p3_m[-1] / r_m[-1] < 1e-4, "Late-time massive nu not non-relativistic"
    assert abs(r_m[-1] / (0.30 / 93.048) - 1.0) < 2e-3
    print("[PASS] 3/6 Exact Fermi-Dirac limits (mnu=0.0 & 0.30 eV) verified.", flush=True)

    # 4. VCDM-M2 ODE benchmark
    sol06 = solve_vcdm_m2_ode(67.34, 0.0224, 0.1190, 0.06)
    assert abs(sol06["s0"] - 0.598) < 0.005
    assert abs(sol06["w0"] - (-0.876)) < 0.005
    assert abs(sol06["z_cross"] - 0.551) < 0.015
    print(
        f"[PASS] 4/6 VCDM-M2 ODE benchmark (mnu=0.06 eV): s0={sol06['s0']:.5f}, "
        f"w0={sol06['w0']:.4f}, z_cross={sol06['z_cross']:.3f}",
        flush=True,
    )

    # 5. P-ACT-SPT / candl / JAX proxy & DES-Dovekie config checks
    class _MockPr:
        def __init__(self, names: List[str]) -> None:
            self.par_names = names

    kept, drop = _filter_candl_priors_no_tau([_MockPr(["tau"]), _MockPr(["Tcal", "Ecal"])])
    assert len(kept) == 1 and drop == ["tau"]
    info_pact = build_cobaya_info("lcdm", "pact", "desdovekie", "./packages", fixed_mnu=0.06)
    assert info_pact["likelihood"]["sn.desdovekie"] is None
    assert info_pact["params"]["A_act"]["prior"] == {"dist": "norm", "loc": 1.0, "scale": 0.003}
    assert info_pact["params"]["P_act"]["ref"]["scale"] == 0.01
    print("[PASS] 5/6 P-ACT / DES-Dovekie / candl tau-filter config verified.", flush=True)

    # 6. Live CAMB + Cobaya VCDMM2CAMB integration across mnu = 0.0, 0.06, 0.25 eV
    import camb
    from cobaya.model import get_model

    max_err_camb = 0.0
    for m_chk in (0.0, 0.06, 0.25):
        sol = solve_vcdm_m2_ode(67.34, 0.0224, 0.1190, m_chk)
        pars = camb.set_params(
            H0=67.34, ombh2=0.0224, omch2=0.1190, mnu=m_chk,
            num_massive_neutrinos=3, neutrino_hierarchy="degenerate",
            nnu=N_EFF_DEFAULT, TCMB=T_CMB_DEFAULT,
        )
        pars.set_dark_energy_w_a(sol["a"], sol["w"], dark_energy_model="ppf")
        bg = camb.get_background(pars)
        z_chk = np.array([0.0, 0.5, 1.0, 2.0, 10.0])
        h_camb = bg.hubble_parameter(z_chk) / 67.34
        h_ode = np.interp(np.log(1.0 / (1.0 + z_chk)), sol["N"], sol["E"])
        rel_err = float(np.max(np.abs(h_camb - h_ode) / h_camb))
        max_err_camb = max(max_err_camb, rel_err)
        assert rel_err < 5e-4, f"CAMB vs ODE mismatch at mnu={m_chk}: {rel_err:.3e}"

    dummy_like = {"zero": {"external": lambda _self=None: 0.0, "requires": {"Hubble": {"z": [0.5]}}}}
    info_m2 = {
        "theory": {
            "camb": {
                "external": build_vcdm_m2_camb_class(),
                "extra_args": {
                    "num_massive_neutrinos": 3, "neutrino_hierarchy": "degenerate",
                    "nnu": N_EFF_DEFAULT, "TCMB": T_CMB_DEFAULT, "dark_energy_model": "ppf",
                },
            }
        },
        "likelihood": dummy_like,
        "params": {
            "H0": 67.34, "ombh2": 0.0224, "omch2": 0.1190,
            "mnu": {"prior": {"min": 0.0, "max": 0.6}},
            "tau": 0.056, "As": 2.1e-9, "ns": 0.966,
        },
    }
    info_lcdm = copy.deepcopy(info_m2)
    info_lcdm["theory"]["camb"].pop("external")
    info_lcdm["theory"]["camb"]["extra_args"]["w"] = -1.0
    info_lcdm["theory"]["camb"]["extra_args"]["wa"] = 0.0

    mod_m2 = get_model(info_m2)
    mod_lc = get_model(info_lcdm)
    mod_m2.logposterior({"mnu": 0.06})
    mod_lc.logposterior({"mnu": 0.06})
    H_m2_05 = float(mod_m2.provider.get_Hubble(0.5)[0])
    H_lc_05 = float(mod_lc.provider.get_Hubble(0.5)[0])
    assert abs(H_m2_05 - H_lc_05) > 0.5
    mod_m2.logposterior({"mnu": 0.0})
    assert math.isfinite(float(mod_m2.provider.get_Hubble(0.5)[0]))
    print(
        f"[PASS] 6/6 Live CAMB 2.0.5 + Cobaya VCDMM2CAMB verified across mnu=[0, 0.06, 0.25] eV "
        f"(max |dE/E|={max_err_camb:.2e}; H(0.5) M2={H_m2_05:.2f} vs LCDM={H_lc_05:.2f}).",
        flush=True,
    )
    print("=== ALL 6/6 SELFTEST CHECKS PASSED ===", flush=True)


def run_check(models: List[str], cmb_mode: str, sn_mode: str, packages_path: str) -> None:
    from cobaya.model import get_model

    print(f"=== 1-POINT COBAYA CHECK [{SCRIPT_VERSION}] ({cmb_mode} + {sn_mode}, mnu=0.06 eV) ===", flush=True)
    base_pt = {"logA": 3.045, "ns": 0.966, "H0": 67.5, "ombh2": 0.02228, "omch2": 0.1185, "tau": 0.058}
    for mode in models:
        t0 = time.perf_counter()
        info = build_cobaya_info(mode, cmb_mode, sn_mode, packages_path, fixed_mnu=0.06)
        model = get_model(info)
        pt = _fix_nominal_nuisances_for_check(_reference_point_dict(model))
        for k, v in base_pt.items():
            if k in pt:
                pt[k] = v
        if mode == "cpl":
            pt["w"] = -0.78
            pt["wa"] = -0.65
        loglikes, _ = model.loglikes(pt, return_derived=True)
        dt = time.perf_counter() - t0
        chi2_dict = {name: -2.0 * float(ll) for name, ll in zip(model.likelihood, loglikes)}
        tot_chi2 = sum(chi2_dict.values())
        breakdown = ", ".join(f"{k}={v:.2f}" for k, v in chi2_dict.items())
        print(f"[{mode:7s}] ({dt:5.1f} s) | TOT chi2 = {tot_chi2:10.2f} | {breakdown}", flush=True)
        del model
        gc.collect()


def _profile_checkpoint_path(out_dir: str, cmb_mode: str, sn_mode: str) -> str:
    return os.path.join(out_dir, f"profile_{cmb_mode}_{sn_mode}.json")


def _load_profile_db(path: str) -> Dict[str, Any]:
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    return {"meta": {}, "results": {}}


def _save_profile_db(path: str, db: Dict[str, Any]) -> None:
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(db, fh, indent=2)
    os.replace(tmp, path)


def _ordered_grid_from_anchor(grid: List[float], anchor: float = 0.06) -> List[float]:
    g_sorted = sorted(set(round(float(x), 5) for x in grid))
    idx_anc = min(range(len(g_sorted)), key=lambda i: abs(g_sorted[i] - anchor))
    order = [g_sorted[idx_anc]]
    for i in range(idx_anc - 1, -1, -1):
        order.append(g_sorted[i])
    for i in range(idx_anc + 1, len(g_sorted)):
        order.append(g_sorted[i])
    return order


def run_profile_scan(
    models: List[str],
    cmb_mode: str,
    sn_mode: str,
    packages_path: str,
    out_dir: str,
    mnu_grid: List[float],
    best_of: int,
    max_evals: int,
    reset: bool,
) -> Dict[str, Any]:
    from cobaya.run import run as cobaya_run

    os.makedirs(out_dir, exist_ok=True)
    min_dir = os.path.join(out_dir, "min_chains")
    os.makedirs(min_dir, exist_ok=True)

    ckpt_path = _profile_checkpoint_path(out_dir, cmb_mode, sn_mode)
    db = {"meta": {}, "results": {}} if reset else _load_profile_db(ckpt_path)
    db["meta"] = {
        "cmb": cmb_mode,
        "sn": sn_mode,
        "grid": sorted(set(round(float(x), 5) for x in mnu_grid)),
        "updated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
    }

    ordered_mnu = _ordered_grid_from_anchor(mnu_grid, anchor=0.06)
    print(
        f"=== PROFILE SCAN [{SCRIPT_VERSION}] ({cmb_mode} + {sn_mode}) | models={models} | grid={ordered_mnu} ===",
        flush=True,
    )

    for mode in models:
        mode_res = db["results"].setdefault(mode, {})
        for mnu_val in ordered_mnu:
            mkey = f"{mnu_val:.4f}"
            if (not reset) and (mkey in mode_res) and mode_res[mkey].get("ok", False):
                prev = mode_res[mkey]
                print(
                    f"[SKIP {mode:7s} mnu={mnu_val:.3f}] cached chi2={prev['chi2']:.3f}, "
                    f"H0={prev['H0']:.2f}, Om={prev['omegam']:.4f}, S8={prev['S8']:.4f}",
                    flush=True,
                )
                continue

            warm: Optional[Dict[str, float]] = None
            if mode_res:
                done_pts = [
                    (abs(float(k) - mnu_val), v)
                    for k, v in mode_res.items()
                    if v.get("ok", False)
                ]
                if done_pts:
                    done_pts.sort(key=lambda pair: pair[0])
                    warm = done_pts[0][1].get("params_cosmo", None)

            t0 = time.perf_counter()
            info = build_cobaya_info(
                mode=mode,
                cmb_mode=cmb_mode,
                sn_mode=sn_mode,
                packages_path=packages_path,
                fixed_mnu=mnu_val,
                warm_start=warm,
            )
            ev_budget = int(max_evals * 1.5) if mode == "cpl" else int(max_evals)
            if cmb_mode == "hillipop":
                ev_budget = int(ev_budget * 1.5)

            # Keep best_of restarts for CPL (avoids local bumps) and for anchor point; 1 for warm lcdm/vcdm_m2
            n_restarts = int(best_of) if (mode == "cpl" or warm is None) else 1

            tag = f"min_{cmb_mode}_{sn_mode}_{mode}_m{int(round(mnu_val * 1000)):03d}"
            info["output"] = os.path.join(min_dir, tag)
            info["force"] = True
            info["sampler"] = {
                "minimize": {
                    "method": "bobyqa",
                    "ignore_prior": False,
                    "best_of": n_restarts,
                    "max_evals": ev_budget,
                    "override_bobyqa": {"rhoend": 0.01},
                }
            }

            print(
                f"\n--- Running profile point: {mode.upper()} | mnu={mnu_val:.3f} eV "
                f"(best_of={n_restarts}, max_evals={ev_budget}, warm={'YES' if warm else 'NO'}) ---",
                flush=True,
            )
            try:
                _, sampler = cobaya_run(info)
                prod = sampler.products()
                pt = prod["minimum"]
                chi2_tot = _extract_scalar(pt, "chi2")
                mlp = _extract_scalar(pt, "minuslogpost")
                H0_v = _extract_scalar(pt, "H0")
                om_v = _extract_scalar(pt, "omegam")
                s8_v = _extract_scalar(pt, "sigma8")
                S8_v = _extract_scalar(pt, "S8")
                if not math.isfinite(S8_v) and math.isfinite(s8_v) and math.isfinite(om_v):
                    S8_v = s8_v * math.sqrt(om_v / 0.3)

                cosmo_keys = ["logA", "ns", "H0", "ombh2", "omch2", "tau"]
                if mode == "cpl":
                    cosmo_keys += ["w", "wa"]
                params_cosmo = {k: _extract_scalar(pt, k) for k in cosmo_keys}

                channels: Dict[str, float] = {}
                for col in list(pt.data.columns) if hasattr(pt, "data") else []:
                    if str(col).startswith("chi2__") and str(col) not in ("chi2__BAO", "chi2__CMB", "chi2__SN"):
                        channels[str(col)[6:]] = _extract_scalar(pt, str(col))

                dt_min = (time.perf_counter() - t0) / 60.0
                entry = {
                    "ok": bool(math.isfinite(chi2_tot)),
                    "mnu": float(mnu_val),
                    "chi2": chi2_tot,
                    "minuslogpost": mlp,
                    "two_minuslogpost": 2.0 * mlp,
                    "H0": H0_v,
                    "omegam": om_v,
                    "sigma8": s8_v,
                    "S8": S8_v,
                    "params_cosmo": params_cosmo,
                    "channels": channels,
                    "runtime_min": dt_min,
                }
                mode_res[mkey] = entry
                _save_profile_db(ckpt_path, db)
                print(
                    f"[DONE {mode:7s} mnu={mnu_val:.3f}] ({dt_min:.1f} min) | "
                    f"chi2={chi2_tot:.3f} | 2*(-lnP)={2.0 * mlp:.3f} | "
                    f"H0={H0_v:.2f}, Om={om_v:.4f}, S8={S8_v:.4f}",
                    flush=True,
                )
            except KeyboardInterrupt:
                print("\n[PAUSED] Interrupted by user. All completed points are safely saved.", flush=True)
                _save_profile_db(ckpt_path, db)
                raise
            except Exception as exc:
                print(f"[ERROR {mode:7s} mnu={mnu_val:.3f}] {exc}", flush=True)
                mode_res[mkey] = {"ok": False, "mnu": float(mnu_val), "error": str(exc)}
                _save_profile_db(ckpt_path, db)
            finally:
                gc.collect()

    return db


def run_mcmc_scan(
    models: List[str],
    cmb_mode: str,
    sn_mode: str,
    packages_path: str,
    out_dir: str,
    r_stop: float,
    max_samples: int,
    reset: bool,
) -> None:
    from cobaya.run import run as cobaya_run

    chain_dir = os.path.join(out_dir, "mcmc_chains")
    os.makedirs(chain_dir, exist_ok=True)
    print(
        f"=== FREE-MNU MCMC [{SCRIPT_VERSION}] ({cmb_mode} + {sn_mode}) | models={models} | R-1<={r_stop} ===",
        flush=True,
    )
    for mode in models:
        prefix = os.path.join(chain_dir, f"mcmc_{cmb_mode}_{sn_mode}_{mode}_mnu")
        info = build_cobaya_info(
            mode=mode,
            cmb_mode=cmb_mode,
            sn_mode=sn_mode,
            packages_path=packages_path,
            fixed_mnu=None,
        )
        info["output"] = prefix
        info["resume"] = not reset
        info["force"] = reset
        info["sampler"] = {
            "mcmc": {
                "drag": True,
                "proposal_scale": 1.9,
                "Rminus1_stop": float(r_stop),
                "Rminus1_cl_stop": max(0.15, float(r_stop) * 4.0),
                "max_samples": int(max_samples),
                "burn_in": 0,
                "max_tries": 4000,
                "learn_proposal": True,
                "learn_proposal_Rminus1_max": 30.0,
            }
        }
        print(f"\n--- Running MCMC: {mode.upper()} (free mnu in [0, 0.6] eV) -> {prefix} ---", flush=True)
        try:
            cobaya_run(info)
        finally:
            gc.collect()


# =============================================================================
# 7. ANALYSIS, REPORT & 4-PANEL PLOT (PURE ASCII, 0 WARNINGS)
# =============================================================================
def analyze_profile_curve(pts: List[Dict[str, Any]]) -> Dict[str, Any]:
    pts_s = sorted(pts, key=lambda d: d["mnu"])
    m = np.array([d["mnu"] for d in pts_s], dtype=np.float64)
    c = np.array([d["chi2"] for d in pts_s], dtype=np.float64)

    m_dense = np.linspace(float(m[0]), float(m[-1]), 2000)
    if m.size >= 4:
        interp = PchipInterpolator(m, c)
        c_dense = interp(m_dense)
    else:
        c_dense = np.interp(m_dense, m, c)

    i_min = int(np.argmin(c_dense))
    m_best = float(m_dense[i_min])
    c_min = float(c_dense[i_min])
    dc_dense = c_dense - c_min

    def find_upper(thresh: float) -> Tuple[float, bool]:
        right = np.where((m_dense >= m_best) & (dc_dense >= thresh))[0]
        if right.size > 0:
            return float(m_dense[int(right[0])]), False
        if m.size >= 3:
            p2 = np.polyfit(m[-3:], c[-3:] - c_min, 2)
            a2, b2, c2 = float(p2[0]), float(p2[1]), float(p2[2]) - thresh
            if a2 > 1e-6:
                disc = b2 * b2 - 4.0 * a2 * c2
                if disc >= 0.0:
                    return float((-b2 + math.sqrt(disc)) / (2.0 * a2)), True
        return float("nan"), True

    ul95_2s, extrap_2s = find_upper(CHI2_95_2SIDED)
    ul95_1s, extrap_1s = find_upper(CHI2_95_1SIDED)

    k_fit = min(5, m.size)
    m_unconst = float("nan")
    sigma_unconst = float("nan")
    if k_fit >= 3:
        p2 = np.polyfit(m[:k_fit], c[:k_fit], 2)
        if p2[0] > 1e-6:
            m_unconst = float(-p2[1] / (2.0 * p2[0]))
            sigma_unconst = float(1.0 / math.sqrt(p2[0]))

    return {
        "m": m,
        "chi2": c,
        "m_dense": m_dense,
        "chi2_dense": c_dense,
        "dchi2_dense": dc_dense,
        "m_best_phys": m_best,
        "chi2_min_phys": c_min,
        "m_unconst": m_unconst,
        "sigma_unconst": sigma_unconst,
        "ul95_2sided": ul95_2s,
        "ul95_2sided_extrap": extrap_2s,
        "ul95_1sided": ul95_1s,
        "ul95_1sided_extrap": extrap_1s,
        "pts": pts_s,
    }


def load_mcmc_summary(out_dir: str, cmb_mode: str, sn_mode: str, mode: str) -> Optional[Dict[str, Any]]:
    chain_file = os.path.join(out_dir, "mcmc_chains", f"mcmc_{cmb_mode}_{sn_mode}_{mode}_mnu.1.txt")
    if not os.path.exists(chain_file):
        return None
    with open(chain_file, "r", encoding="utf-8") as fh:
        header = fh.readline().lstrip("#").strip().split()
    data = np.atleast_2d(np.loadtxt(chain_file))
    if data.shape[0] < 500 or "mnu" not in header:
        return None
    burn = data[int(0.30 * data.shape[0]) :]
    w = burn[:, header.index("weight")]
    w_sum = float(np.sum(w))
    if w_sum <= 0.0:
        return None

    def w_stats(col: str) -> Tuple[float, float]:
        if col not in header:
            return float("nan"), float("nan")
        arr = burn[:, header.index(col)]
        mu = float(np.average(arr, weights=w))
        sd = math.sqrt(max(float(np.average((arr - mu) ** 2, weights=w)), 0.0))
        return mu, sd

    mnu_arr = burn[:, header.index("mnu")]
    order = np.argsort(mnu_arr)
    m_s = mnu_arr[order]
    cdf = np.cumsum(w[order]) / w_sum
    ul68 = float(np.interp(0.68, cdf, m_s))
    ul95 = float(np.interp(0.95, cdf, m_s))
    p_nh = float(np.sum(w[mnu_arr >= NH_MIN_EV]) / w_sum)
    p_ih = float(np.sum(w[mnu_arr >= IH_MIN_EV]) / w_sum)

    # 4-split R-1 on mnu
    chunks = np.array_split(burn, 4)
    im = header.index("mnu")
    iw = header.index("weight")
    c_means = [float(np.average(ch[:, im], weights=ch[:, iw])) for ch in chunks]
    c_vars = [float(np.average((ch[:, im] - mu) ** 2, weights=ch[:, iw])) for ch, mu in zip(chunks, c_means)]
    r1_mnu = float(np.var(c_means, ddof=1) / max(float(np.mean(c_vars)), 1e-30))

    c_arr = burn[:, header.index("chi2")]
    c_min = float(np.min(c_arr))
    c_mean = float(np.average(c_arr, weights=w))
    p_d = 0.5 * float(np.average((c_arr - c_mean) ** 2, weights=w))
    dic = c_mean + p_d

    return {
        "n_rows": int(data.shape[0]),
        "r1_mnu": r1_mnu,
        "mnu_mean": w_stats("mnu")[0],
        "mnu_std": w_stats("mnu")[1],
        "ul68": ul68,
        "ul95": ul95,
        "p_nh": p_nh,
        "p_ih": p_ih,
        "H0": w_stats("H0"),
        "omegam": w_stats("omegam"),
        "S8": w_stats("S8"),
        "chi2_min": c_min,
        "chi2_mean": c_mean,
        "pD": p_d,
        "DIC": dic,
        "mnu_samples": mnu_arr,
        "weights": w,
    }


def build_report_and_plot(
    models: List[str],
    cmb_mode: str,
    sn_mode: str,
    out_dir: str,
) -> None:
    ckpt_path = _profile_checkpoint_path(out_dir, cmb_mode, sn_mode)
    db = _load_profile_db(ckpt_path)
    res_map = db.get("results", {})

    lines: List[str] = []

    def log(s: str = "") -> None:
        print(s, flush=True)
        lines.append(s)

    log("=" * 96)
    log(f"FREE NEUTRINO MASS CHECK (Sum m_nu): VCDM-M2 vs LCDM vs CPL | {cmb_mode} + {sn_mode}")
    log("=" * 96)

    prof_stats: Dict[str, Dict[str, Any]] = {}
    for mode in models:
        entries = [v for v in res_map.get(mode, {}).values() if v.get("ok", False)]
        if len(entries) >= 2:
            prof_stats[mode] = analyze_profile_curve(entries)

    if prof_stats:
        log("\n--- 1. PROFILE LIKELIHOOD SUMMARY (chi2(Sum m_nu)) ---")
        log(
            f"{'Model':8s} | {'dk':>2s} | {'chi2_min':>10s} | {'dchi2 vs LC':>11s} | "
            f"{'m_best(phys)':>12s} | {'m_vertex':>10s} | {'95% (2s)':>10s} | {'95% (1s)':>10s}"
        )
        log("-" * 96)
        c_lc_min = prof_stats["lcdm"]["chi2_min_phys"] if "lcdm" in prof_stats else float("nan")
        for mode in models:
            if mode not in prof_stats:
                continue
            st = prof_stats[mode]
            dk = 2 if mode == "cpl" else 0
            dc_lc = st["chi2_min_phys"] - c_lc_min if math.isfinite(c_lc_min) else float("nan")
            u2 = f"{st['ul95_2sided']:.3f}{'*' if st['ul95_2sided_extrap'] else ''}"
            u1 = f"{st['ul95_1sided']:.3f}{'*' if st['ul95_1sided_extrap'] else ''}"
            mv = f"{st['m_unconst']:+.3f}" if math.isfinite(st["m_unconst"]) else "n/a"
            log(
                f"{mode:8s} | {dk:2d} | {st['chi2_min_phys']:10.3f} | {dc_lc:+11.3f} | "
                f"{st['m_best_phys']:12.4f} | {mv:>10s} | {u2:>10s} | {u1:>10s}"
            )
        log("(* = quadratic extrapolation above highest grid point; 2s: dchi2=3.841, 1s: dchi2=2.706)")

        log("\n--- 2. POINT-BY-POINT PROFILE TABLE ---")
        for mode in models:
            if mode not in prof_stats:
                continue
            st = prof_stats[mode]
            log(f"\n[{mode.upper()}]")
            log("  mnu (eV) |     chi2     | dchi2(self) |   H0   |  Omega_m |   S8   |  sigma8")
            for d in st["pts"]:
                dc_s = d["chi2"] - st["chi2_min_phys"]
                log(
                    f"   {d['mnu']:6.3f}  | {d['chi2']:12.3f} |   {dc_s:+8.3f}  | "
                    f"{d['H0']:6.2f} |  {d['omegam']:.4f}  | {d['S8']:.4f} |  {d['sigma8']:.4f}"
                )

        if "vcdm_m2" in prof_stats and "lcdm" in prof_stats:
            st_m2 = prof_stats["vcdm_m2"]
            st_lc = prof_stats["lcdm"]
            dc_m2_lc = st_m2["chi2_min_phys"] - st_lc["chi2_min_phys"]
            log("\n--- 3. PRE-REGISTERED FALSIFICATION VERDICT (PROFILE) ---")
            if st_m2["m_best_phys"] > 0.005 and st_m2["ul95_2sided"] >= 0.090 and dc_m2_lc <= -7.0:
                verdict = "STRONG PASS (physical minimum mnu > 0, NH open, dchi2 <= -7 maintained)"
            elif st_m2["ul95_2sided"] >= 0.075 and dc_m2_lc <= -4.0:
                verdict = "PARTIAL / NEUTRAL (NH tension eased, but minimum near boundary or modest shift)"
            else:
                verdict = "HONEST FAIL (neutrino bound remains tightly pinned < 0.065-0.075 eV or dchi2 eroded)"
            log(f"  Verdict: {verdict}")
            log(
                f"  Numbers: m_best(M2)={st_m2['m_best_phys']:.4f} eV (vertex {st_m2['m_unconst']:+.4f}), "
                f"95% CL(2s)={st_m2['ul95_2sided']:.3f} eV vs LCDM {st_lc['ul95_2sided']:.3f} eV; "
                f"dchi2(M2 - LCDM) = {dc_m2_lc:+.3f}"
            )
    else:
        log("\n[INFO] Need at least 2 converged profile points per model to build profile tables/plots.")

    mcmc_stats: Dict[str, Dict[str, Any]] = {}
    for mode in models:
        ms = load_mcmc_summary(out_dir, cmb_mode, sn_mode, mode)
        if ms is not None:
            mcmc_stats[mode] = ms

    if mcmc_stats:
        log("\n--- 4. BAYESIAN MCMC SUMMARY (FREE mnu in [0, 0.6] eV, N >= 500) ---")
        dic_lc = mcmc_stats["lcdm"]["DIC"] if "lcdm" in mcmc_stats else float("nan")
        log(
            f"{'Model':8s} | {'N':>6s} | {'R1_mnu':>6s} | {'95% CL':>7s} | {'P(>NH)':>7s} | "
            f"{'H0':>12s} | {'S8':>13s} | {'chi2_min':>10s} | {'dDIC':>7s}"
        )
        log("-" * 96)
        for mode in models:
            if mode not in mcmc_stats:
                continue
            ms = mcmc_stats[mode]
            ddic = ms["DIC"] - dic_lc if math.isfinite(dic_lc) else float("nan")
            log(
                f"{mode:8s} | {ms['n_rows']:6d} | {ms['r1_mnu']:6.4f} | {ms['ul95']:7.3f} | "
                f"{100.0 * ms['p_nh']:6.1f}% | {ms['H0'][0]:5.2f}+/-{ms['H0'][1]:4.2f} | "
                f"{ms['S8'][0]:.4f}+/-{ms['S8'][1]:.4f} | {ms['chi2_min']:10.3f} | {ddic:+7.2f}"
            )

    os.makedirs(out_dir, exist_ok=True)
    rep_path = os.path.join(out_dir, f"mnu_report_{cmb_mode}_{sn_mode}.txt")
    with open(rep_path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print(f"\n[OK] Report saved: {rep_path}", flush=True)

    if not prof_stats and not mcmc_stats:
        return
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        colors = {"lcdm": "#1f77b4", "vcdm_m2": "#d62728", "cpl": "#2ca02c"}
        labels = {"lcdm": "LCDM (dk=0)", "vcdm_m2": "VCDM-M2 (dk=0)", "cpl": "CPL w0waCDM (dk=+2)"}

        with warnings.catch_warnings(record=True) as w_rec:
            warnings.simplefilter("always")
            fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.2), dpi=200)

            ax = axes[0, 0]
            for mode in models:
                if mode not in prof_stats:
                    continue
                st = prof_stats[mode]
                ax.plot(st["m_dense"], st["dchi2_dense"], color=colors[mode], lw=2.2, label=labels[mode])
                ax.plot(st["m"], st["chi2"] - st["chi2_min_phys"], "o", color=colors[mode], ms=5.5)
            ax.axhline(CHI2_95_2SIDED, color="black", ls="--", lw=1.2, label="95% CL (dchi2 = 3.84)")
            ax.axvline(NH_MIN_EV, color="#7f7f7f", ls=":", lw=1.5, label="NH min (0.059 eV)")
            ax.axvline(IH_MIN_EV, color="#9467bd", ls="-.", lw=1.3, label="IH min (0.100 eV)")
            ax.set_title("1. Profile Likelihood dchi2(Sum m_nu) [Relative to Self Min]")
            ax.set_xlabel("Sum m_nu (eV)")
            ax.set_ylabel("chi2(m) - chi2_min")
            ax.set_ylim(-0.3, 12.0)
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="upper left")

            ax = axes[0, 1]
            c_ref = None
            if "lcdm" in prof_stats:
                c_ref = prof_stats["lcdm"]["chi2_min_phys"]
            elif prof_stats:
                c_ref = next(iter(prof_stats.values()))["chi2_min_phys"]
            for mode in models:
                if mode not in prof_stats:
                    continue
                st = prof_stats[mode]
                ax.plot(st["m_dense"], st["chi2_dense"] - c_ref, color=colors[mode], lw=2.2, label=labels[mode])
                ax.plot(st["m"], st["chi2"] - c_ref, "o", color=colors[mode], ms=5.5)
            ax.axhline(0.0, color="#1f77b4", ls=":", lw=1.0)
            ax.axvline(NH_MIN_EV, color="#7f7f7f", ls=":", lw=1.4)
            ax.axvline(IH_MIN_EV, color="#9467bd", ls="-.", lw=1.2)
            ax.set_title("2. Absolute chi2(Sum m_nu) - chi2_min(LCDM)")
            ax.set_xlabel("Sum m_nu (eV)")
            ax.set_ylabel("Delta chi2 vs best LCDM")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="upper left")

            ax = axes[1, 0]
            for mode in models:
                if mode not in prof_stats:
                    continue
                pts = prof_stats[mode]["pts"]
                ax.plot(
                    [d["mnu"] for d in pts],
                    [d["S8"] for d in pts],
                    "o-",
                    color=colors[mode],
                    lw=2.0,
                    label=labels[mode],
                )
            ax.axhspan(0.789 - 0.012, 0.789 + 0.012, color="#ff7f0e", alpha=0.14, label="DES Y6 (0.789 +/- 0.012)")
            ax.axhspan(0.815 - 0.021, 0.815 + 0.016, color="#8c564b", alpha=0.14, label="KiDS-Legacy (0.815 +0.016/-0.021)")
            ax.axvline(NH_MIN_EV, color="#7f7f7f", ls=":", lw=1.4)
            ax.set_title("3. Structure Amplitude S8(Sum m_nu)")
            ax.set_xlabel("Sum m_nu (eV)")
            ax.set_ylabel("S8 = sigma8 * sqrt(Omega_m / 0.3)")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="lower left")

            ax = axes[1, 1]
            if mcmc_stats:
                bins = np.linspace(0.0, 0.30, 36)
                for mode in models:
                    if mode not in mcmc_stats:
                        continue
                    ms = mcmc_stats[mode]
                    hist, edges = np.histogram(ms["mnu_samples"], bins=bins, weights=ms["weights"], density=True)
                    centers = 0.5 * (edges[:-1] + edges[1:])
                    ax.plot(
                        centers,
                        hist,
                        color=colors[mode],
                        lw=2.2,
                        label=f"{labels[mode]} (95%<{ms['ul95']:.3f})",
                    )
                ax.axvline(NH_MIN_EV, color="#7f7f7f", ls=":", lw=1.4, label="NH min (0.059 eV)")
                ax.axvline(IH_MIN_EV, color="#9467bd", ls="-.", lw=1.2, label="IH min (0.100 eV)")
                ax.set_title("4. Bayesian 1D Posterior P(Sum m_nu | Data)")
                ax.set_xlabel("Sum m_nu (eV)")
                ax.set_ylabel("Posterior density")
            else:
                for mode in models:
                    if mode not in prof_stats:
                        continue
                    pts = prof_stats[mode]["pts"]
                    ax.plot(
                        [d["mnu"] for d in pts],
                        [d["H0"] for d in pts],
                        "o-",
                        color=colors[mode],
                        lw=2.0,
                        label=labels[mode],
                    )
                ax.axvline(NH_MIN_EV, color="#7f7f7f", ls=":", lw=1.4, label="NH min (0.059 eV)")
                ax.set_title("4. Hubble Parameter H0(Sum m_nu)")
                ax.set_xlabel("Sum m_nu (eV)")
                ax.set_ylabel("H0 (km/s/Mpc)")
            ax.grid(True, alpha=0.3)
            ax.legend(fontsize=8, loc="best")

            fig.suptitle(
                f"Free Neutrino Mass Sum Check: VCDM-M2 vs LCDM vs CPL ({cmb_mode} + DESI DR2 + {sn_mode})",
                fontsize=12.5,
                fontweight="bold",
            )
            plt.tight_layout(rect=[0.0, 0.0, 1.0, 0.96])
            png_path = os.path.join(out_dir, f"mnu_dashboard_{cmb_mode}_{sn_mode}.png")
            fig.savefig(png_path, dpi=200)
            plt.close(fig)

        print(f"[OK] Plot saved: {png_path} (warnings = {len(w_rec)})", flush=True)
        for wr in w_rec:
            print(f"  [WARN] {wr.message}", flush=True)
    except ImportError:
        print("[INFO] matplotlib not installed; skipped PNG generation.", flush=True)


# =============================================================================
# 8. CLI ENTRYPOINT
# =============================================================================
def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Free neutrino mass robustness check (VCDM-M2 vs LCDM vs CPL)."
    )
    ap.add_argument("--cmb", default="camspec", choices=["camspec", "plik_lite", "pact", "pactspt", "hillipop"])
    ap.add_argument("--sn", default="none", choices=["none", "pantheonplus", "desdovekie", "desy5", "union3"])
    ap.add_argument("--models", default="lcdm,vcdm_m2,cpl", help="Comma-separated models: lcdm,vcdm_m2,cpl")
    ap.add_argument("--packages", default="./packages", help="Path to Cobaya packages directory")
    ap.add_argument("--out-dir", default="mnu_results", help="Directory for checkpoints, chains, and reports")
    ap.add_argument("--mnu-grid", default="0.00,0.03,0.06,0.09,0.12,0.16,0.22", help="Comma-separated mnu grid (eV)")
    ap.add_argument("--threads", type=int, default=None, help="Optional OMP/BLAS thread limit")
    ap.add_argument("--best-of", type=int, default=2, help="Py-BOBYQA restarts for anchor & CPL points")
    ap.add_argument("--max-evals", type=int, default=3500, help="Py-BOBYQA max_evals for lcdm/vcdm_m2 (1.5x for cpl)")
    ap.add_argument("--r-stop", type=float, default=0.04, help="Gelman-Rubin R-1 target for --mcmc")
    ap.add_argument("--max-samples", type=int, default=12000, help="Max accepted samples for --mcmc")
    ap.add_argument("--selftest", action="store_true", help="Run standalone validation & CAMB/Cobaya integration test")
    ap.add_argument("--check", action="store_true", help="Evaluate 1 test point on selected real likelihoods")
    ap.add_argument("--profile", action="store_true", help="Run fast profile likelihood scan chi2(Sum m_nu)")
    ap.add_argument("--mcmc", action="store_true", help="Run full Bayesian MCMC with free mnu in [0, 0.6] eV")
    ap.add_argument("--report-only", action="store_true", help="Rebuild report & plot from saved files")
    ap.add_argument("--reset", action="store_true", help="Ignore existing checkpoints/chains and restart")
    return ap.parse_args()


def main() -> None:
    print(f"[run_vcdm_m2_mnu_test_en {SCRIPT_VERSION}] running: {os.path.basename(__file__)}", flush=True)
    args = parse_args()
    models = [m.strip().lower() for m in args.models.split(",") if m.strip()]
    mnu_grid = [float(x.strip()) for x in args.mnu_grid.split(",") if x.strip()]

    if args.selftest:
        run_selftest()
        return

    if not (args.check or args.profile or args.mcmc or args.report_only):
        print("Specify at least one action: --selftest, --check, --profile, --mcmc, or --report-only.")
        return

    if args.check:
        run_check(models, args.cmb, args.sn, args.packages)

    if args.profile:
        run_profile_scan(
            models=models,
            cmb_mode=args.cmb,
            sn_mode=args.sn,
            packages_path=args.packages,
            out_dir=args.out_dir,
            mnu_grid=mnu_grid,
            best_of=args.best_of,
            max_evals=args.max_evals,
            reset=args.reset,
        )
        build_report_and_plot(models, args.cmb, args.sn, args.out_dir)

    if args.mcmc:
        run_mcmc_scan(
            models=models,
            cmb_mode=args.cmb,
            sn_mode=args.sn,
            packages_path=args.packages,
            out_dir=args.out_dir,
            r_stop=args.r_stop,
            max_samples=args.max_samples,
            reset=args.reset,
        )
        build_report_and_plot(models, args.cmb, args.sn, args.out_dir)

    if args.report_only and not (args.profile or args.mcmc):
        build_report_and_plot(models, args.cmb, args.sn, args.out_dir)


if __name__ == "__main__":
    main()