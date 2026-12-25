# -*- coding: utf-8 -*-
r"""
run_vcdm_m2_full_benchmark_en.py (v1.9.1-en) — Full Publication Cosmological Benchmark
=====================================================================================
Bayesian model selection comparing the zero-extra-parameter VCDM-M2 model against
8 leading 2025-2026 dark-energy rivals on raw cosmological likelihoods:
Planck PR4 (CamSpec / HiLLiPoP) + LoLLiPoP + PR4 Lensing + ACT DR6 + SPT-3G D1
+ DESI DR2 BAO + SN Ia (none / Pantheon+ / DES-Dovekie / DESY5 / Union3).

9 MODELS IN A UNIFIED PROTOCOL (ordered by extra DE degrees of freedom Δk):
  [Δk = 0 — zero extra dark-energy parameters]
    1. lcdm     : Flat ΛCDM (w == -1) — baseline Strong Rival #0.
    2. vcdm_m2  : VCDM-M2 (H^2 = (8piG/3)rho + alpha*(-Hdot/H^3), exact Fermi-Dirac m_nu=0.06 eV).
    3. pede     : PEDE (Li & Shafieloo 2019): w(a) = -1 - (1 - tanh(log10 a))/(3 ln 10).
  [Δk = +1 — 1 extra dark-energy parameter]
    4. wcdm     : wCDM (constant w0).
    5. sr_vcdm  : F42-VCDM (Borghetto et al. arXiv:2606.17951; De Felice et al. arXiv:2611.16407): w(a) = w0 * a^(-1/2).
    6. mirage   : Mirage (DESI DR2 Extended, arXiv:2503.14743): w(a) = w0 - 3.66*(1 + w0)*(1 - a).
  [Δk = +2 — 2 extra dark-energy parameters]
    7. cpl      : CPL (w0waCDM): w(a) = w0 + wa*(1 - a).
    8. ba       : Barboza-Alcaniz (BA): w(a) = w0 + wa*(1 - a)/(a^2 + (1 - a)^2).
    9. holoeos  : HoloEoS-VCDM (De Felice et al., arXiv:2611.17374): w(a) = w0*(H/H0)^q.

SELECTION METRICS:
  - Frequentist: Best chi^2, global MAP chi^2, Delta chi^2, Delta AIC, Delta BIC.
  - Full Bayesian directly from MCMC chains:
      * DIC = <chi^2> + 0.5*Var(chi^2);
      * Bayesian evidence ln Z and Bayes factor ln B_{M,LCDM} via Truncated-Gaussian
        Reciprocal Importance Sampling (TG-RIS) with exact prior-boundary correction,
        8-block jackknife uncertainty, and alpha_scale in [0.70, 0.90] stability audit;
      * Independent cross-check via Gaussian/Laplace evidence ln Z_Laplace;
      * Normalized posterior model probabilities P(M_i | D).
  - Exact sub-horizon VCDM vs PPF growth audit (k = 0.1 h/Mpc) and weak-lensing S_8 budget
    (DES Y6 2026, DES+KiDS, KiDS-Legacy 2025).

COMPATIBILITY:
  - Windows / Linux / Python 3.10-3.14 / NumPy 1.x & 2.x (zero deprecated APIs).
  - Reuses existing chains in ./chains/mcmc_<model>_<tag>.* automatically.

USAGE EXAMPLES:
  python run_vcdm_m2_full_benchmark_en.py --selftest
  python run_vcdm_m2_full_benchmark_en.py --cmb camspec --sn none --suite full --report-only
  python run_vcdm_m2_full_benchmark_en.py --cmb pactspt --sn desdovekie --suite full --report-only
"""

import os
import sys
import gc
import json
import math
import time
import glob
import shutil
import argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import gammainc, logsumexp

# =============================================================================
# 1. PHYSICAL CONSTANTS AND 9-MODEL CATALOG
# =============================================================================
C_SI = 2.99792458e8
C_KM_S = 299792.458
G_SI = 6.67430e-11
HBAR_SI = 1.054571817e-34
K_B_SI = 1.380649e-23
EV_J = 1.602176634e-19
L_P_SI = math.sqrt(HBAR_SI * G_SI / (C_SI ** 3))
T_P_SI = L_P_SI / C_SI
MPC_M = 3.0856775814913673e22
T_CMB_0 = 2.7255
OMEGA_GAMMA_H2 = 2.4728e-5
N_EFF_TOTAL = 3.044
N_MASSIVE_NU = 1
M_NU_EV = 0.06
N_MASSLESS_NU = N_EFF_TOTAL - (N_MASSIVE_NU * (3.044 / 3.0))
OM_RAD_MASSLESS_H2 = OMEGA_GAMMA_H2 * (1.0 + (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0)) * N_MASSLESS_NU)
T_NU_0_EV = (K_B_SI * T_CMB_0 * ((4.0 / 11.0) ** (1.0 / 3.0)) * ((3.044 / 3.0) ** 0.25)) / EV_J

# 32-node Gauss-Laguerre quadrature for exact massive-neutrino Fermi-Dirac integral (< 1e-11)
_GL_X, _GL_W = np.polynomial.laguerre.laggauss(32)
_FD_FAC = _GL_W * np.exp(_GL_X) / (np.exp(_GL_X) + 1.0)
_FD_NORM_REL = float(np.sum(_FD_FAC * (_GL_X ** 3)))  # == 7*pi^4 / 120
_FD_NORM_NR = float(np.sum(_FD_FAC * (_GL_X ** 2)))   # == 1.5*zeta(3)

MODEL_CATALOG = {
    "lcdm": {
        "label": "ΛCDM (base)", "short": "ΛCDM", "dk": 0, "color": "#222222", "ls": "--",
        "de_params": {},
        "desc": "Flat ΛCDM baseline (w == -1)",
    },
    "vcdm_m2": {
        "label": "VCDM-M2 (this work)", "short": "VCDM-M2", "dk": 0, "color": "#D35400", "ls": "-",
        "de_params": {},
        "desc": "H² = (8πG/3)ρ + α(-Ḣ/H³) <=> Λ_eff = dS_H/dt / V_*",
    },
    "pede": {
        "label": "PEDE (Δk=0)", "short": "PEDE", "dk": 0, "color": "#8E44AD", "ls": ":",
        "de_params": {},
        "desc": "Li & Shafieloo (2019): w(a) = -1 - (1 - tanh(log10 a))/(3 ln 10)",
    },
    "wcdm": {
        "label": "wCDM (Δk=1)", "short": "wCDM", "dk": 1, "color": "#7F8C8D", "ls": ":",
        "de_params": {
            "w": {"prior": {"min": -2.0, "max": -0.3}, "ref": {"dist": "norm", "loc": -0.99, "scale": 0.03}, "proposal": 0.025, "latex": r"w_0"},
        },
        "desc": "Constant equation of state w(a) == w0",
    },
    "sr_vcdm": {
        "label": "F42-VCDM (2606.17951)", "short": "F42-VCDM", "dk": 1, "color": "#1E8449", "ls": "-.",
        "de_params": {
            "w": {"prior": {"min": -1.5, "max": -0.2}, "ref": {"dist": "norm", "loc": -0.80, "scale": 0.03}, "proposal": 0.025, "latex": r"w_0"},
        },
        "desc": "De Felice et al. (2026): w(a) = w0 * a^(-1/2)",
    },
    "mirage": {
        "label": "Mirage (DESI 2025)", "short": "Mirage", "dk": 1, "color": "#16A085", "ls": "--",
        "de_params": {
            "w": {"prior": {"min": -1.5, "max": -0.3}, "ref": {"dist": "norm", "loc": -0.88, "scale": 0.03}, "proposal": 0.025, "latex": r"w_0"},
        },
        "desc": "DESI DR2 Extended: w(a) = w0 - 3.66*(1 + w0)*(1 - a)",
    },
    "cpl": {
        "label": "CPL (w0waCDM)", "short": "CPL", "dk": 2, "color": "#2980B9", "ls": "-",
        "de_params": {
            "w":  {"prior": {"min": -2.0, "max": 0.5},  "ref": {"dist": "norm", "loc": -0.75, "scale": 0.06}, "proposal": 0.05, "latex": r"w_0"},
            "wa": {"prior": {"min": -3.5, "max": 1.5},  "ref": {"dist": "norm", "loc": -0.85, "scale": 0.20}, "proposal": 0.15, "latex": r"w_a"},
        },
        "desc": "Chevallier–Polarski–Linder: w(a) = w0 + wa*(1 - a)",
    },
    "ba": {
        "label": "BA (Barboza–Alcaniz)", "short": "BA", "dk": 2, "color": "#2471A3", "ls": "-.",
        "de_params": {
            "w":  {"prior": {"min": -2.0, "max": 0.5},  "ref": {"dist": "norm", "loc": -0.78, "scale": 0.06}, "proposal": 0.05, "latex": r"w_0"},
            "wa": {"prior": {"min": -2.5, "max": 1.5},  "ref": {"dist": "norm", "loc": -0.45, "scale": 0.12}, "proposal": 0.10, "latex": r"w_a^{\rm BA}"},
        },
        "desc": "Barboza–Alcaniz: w(a) = w0 + wa*(1 - a)/(a^2 + (1 - a)^2)",
    },
    "holoeos": {
        "label": "HoloEoS (2611.17374)", "short": "HoloEoS", "dk": 2, "color": "#C0392B", "ls": "--",
        "de_params": {
            "w":  {"prior": {"min": -2.0, "max": -0.2}, "ref": {"dist": "norm", "loc": -0.84, "scale": 0.05}, "proposal": 0.04, "latex": r"w_0"},
            "wa": {"prior": {"min": -1.0, "max": 2.0},  "ref": {"dist": "norm", "loc":  0.45, "scale": 0.15}, "proposal": 0.12, "latex": r"q_{\rm Holo}"},
        },
        "desc": "De Felice et al. (Nov 2026): w(a) = w0 * (H(a)/H0)^q [wa stores q]",
    },
}

SUITES = {
    "core": ["lcdm", "vcdm_m2", "sr_vcdm", "cpl", "holoeos"],
    "dk01": ["lcdm", "vcdm_m2", "pede", "wcdm", "sr_vcdm", "mirage"],
    "full": ["lcdm", "vcdm_m2", "pede", "wcdm", "sr_vcdm", "mirage", "cpl", "ba", "holoeos"],
}

NDATA_MAP = {
    "camspec": 9960,
    "hillipop": 29800,
    "plik_lite": 660,
    "pact": 560,
    "pactspt": 690,
}
NSN_MAP = {
    "none": 0,
    "pantheonplus": 1590,
    "desy5": 1829,
    "desdovekie": 1829,
    "union3": 22,
}


# =============================================================================
# 2. PARAMETER VALIDATION AND NUMPY 2.x-SAFE UTILITIES
# =============================================================================
def _check_float(val, name, min_val=None, max_val=None, strict_min=False):
    if isinstance(val, bool) or not isinstance(val, (int, float, np.number)):
        raise TypeError(f"Parameter '{name}' must be numeric, got {type(val).__name__}")
    fv = float(val)
    if not math.isfinite(fv):
        raise ValueError(f"Parameter '{name}' must be finite, got {val}")
    if min_val is not None:
        if strict_min and fv <= min_val:
            raise ValueError(f"Parameter '{name}' must be > {min_val}, got {fv}")
        if not strict_min and fv < min_val:
            raise ValueError(f"Parameter '{name}' must be >= {min_val}, got {fv}")
    if max_val is not None and fv > max_val:
        raise ValueError(f"Parameter '{name}' must be <= {max_val}, got {fv}")
    return fv


def _check_int(val, name, min_val=None, max_val=None):
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"Parameter '{name}' must be an integer, got {type(val).__name__}")
    iv = int(val)
    if min_val is not None and iv < min_val:
        raise ValueError(f"Parameter '{name}' must be >= {min_val}, got {iv}")
    if max_val is not None and iv > max_val:
        raise ValueError(f"Parameter '{name}' must be <= {max_val}, got {iv}")
    return iv


def trapezoid_integral(y_vals, x_vals):
    """Cross-version trapezoidal integrator (NumPy 2.x np.trapezoid + vectorized fallback)."""
    if isinstance(y_vals, (bool, str, bytes)) or isinstance(x_vals, (bool, str, bytes)):
        raise TypeError("y_vals and x_vals must be 1D numeric arrays.")
    y = np.asarray(y_vals, dtype=float)
    x = np.asarray(x_vals, dtype=float)
    if y.ndim != 1 or x.ndim != 1 or y.size != x.size or y.size < 2:
        raise ValueError("y_vals and x_vals must be 1D arrays of equal length >= 2.")
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(x))):
        raise ValueError("y_vals or x_vals contain NaN/Inf.")
    fn = getattr(np, "trapezoid", None)
    if fn is not None:
        return float(fn(y, x))
    return float(0.5 * np.sum((y[:-1] + y[1:]) * np.diff(x)))


def exact_massive_nu_rho_and_3rp(a_grid, omnuh2, m_nu_ev=M_NU_EV):
    """
    Exact Fermi-Dirac integral for 1 massive neutrino (32-node Gauss-Laguerre quadrature):
    returns (rho_nu_h2(a), 3*(rho_nu + P_nu)_h2(a)) in units of rho_c(H=100).
    Does not mutate input a_grid.
    """
    a = np.asarray(a_grid, dtype=float)
    if a.ndim != 1 or a.size < 2 or np.any(a <= 0.0):
        raise ValueError("a_grid must be a positive 1D array of length >= 2.")
    omnuh2 = _check_float(omnuh2, "omnuh2", min_val=0.0, max_val=0.05)
    if omnuh2 <= 0.0 or m_nu_ev <= 0.0:
        z = np.zeros_like(a)
        return z, z
    y_a = (m_nu_ev / T_NU_0_EV) * a  # dimensionless y(a) = m_nu * a / T_nu0
    y0 = m_nu_ev / T_NU_0_EV
    # Normalization today (a=1) and across a_grid:
    e0 = np.sqrt(_GL_X ** 2 + y0 ** 2)
    I_rho_0 = float(np.sum(_FD_FAC * (_GL_X ** 2) * e0))
    # Vectorized over a: shape (len(a), 32)
    e_mat = np.sqrt((_GL_X[None, :] ** 2) + (y_a[:, None] ** 2))
    I_rho = np.sum(_FD_FAC[None, :] * (_GL_X[None, :] ** 2) * e_mat, axis=1)
    I_3p = np.sum(_FD_FAC[None, :] * (_GL_X[None, :] ** 4) / e_mat, axis=1)
    scale = omnuh2 / (I_rho_0 * (a ** 4))
    rho_nu_h2 = scale * I_rho
    three_rp_h2 = scale * (3.0 * I_rho + I_3p)
    return rho_nu_h2, three_rp_h2


# =============================================================================
# 3. EXACT w(a) AND BACKGROUND SOLVERS FOR ALL 9 MODELS (CAMB PPF COMPATIBLE)
# =============================================================================
def solve_dark_energy_w_of_a(mode, H0, ombh2, omch2, omnuh2=0.000644, w=None, wa=None, n_pts=305):
    """
    Computes exact (a_grid, w_grid, u_grid, E_grid, meta) tables for any of the 9 models
    on a in [exp(-10), 1.0] (strictly increasing, ready for CAMB set_dark_energy_w_a).
    Uses exact massive-neutrino Fermi-Dirac integrals for vcdm_m2 and holoeos.
    """
    if mode not in MODEL_CATALOG:
        raise ValueError(f"Unknown model mode='{mode}'.")
    H0 = _check_float(H0, "H0", min_val=35.0, max_val=110.0)
    ombh2 = _check_float(ombh2, "ombh2", min_val=0.005, max_val=0.05)
    omch2 = _check_float(omch2, "omch2", min_val=0.05, max_val=0.35)
    omnuh2 = _check_float(omnuh2, "omnuh2", min_val=0.0, max_val=0.05)
    n_pts = _check_int(n_pts, "n_pts", min_val=101, max_val=4001)

    h = H0 / 100.0
    h2_0 = h * h
    Om_bm = (ombh2 + omch2) / h2_0
    Or_ml = OM_RAD_MASSLESS_H2 / h2_0
    Onu0 = omnuh2 / h2_0
    Ol0 = 1.0 - Om_bm - Or_ml - Onu0
    if Ol0 <= 0.05:
        return None

    # Grid: denser at late times (N in [-3.5, 0]) + log tail to N = -10 (a ~ 4.5e-5)
    N_early = np.linspace(-10.0, -3.5, n_pts // 3, endpoint=False)
    N_late = np.linspace(-3.5, 0.0, n_pts - N_early.size)
    Ng = np.concatenate([N_early, N_late])
    ag = np.exp(Ng)
    ag[-1] = 1.0

    rho_nu_h2, three_rp_nu_h2 = exact_massive_nu_rho_and_3rp(ag, omnuh2)
    rm = Om_bm * np.exp(-3.0 * Ng)
    rr = Or_ml * np.exp(-4.0 * Ng)
    rnu = rho_nu_h2 / h2_0
    base = rm + rr + rnu
    # Exact source -d(base)/dN = 3*rm + 4*rr + 3*(rho_nu + P_nu)/h^2
    minus_dbase = 3.0 * rm + 4.0 * rr + (three_rp_nu_h2 / h2_0)

    meta = {"s0": float("nan"), "V_star_182": float("nan"), "V_buf_183": float("nan")}

    if mode == "lcdm":
        w_arr = np.full(n_pts, -1.0, dtype=float)
        u_arr = np.ones(n_pts, dtype=float)

    elif mode == "pede":
        l10a = Ng / math.log(10.0)
        th = np.tanh(l10a)
        u_arr = np.maximum(1.0 + th, 1e-30)
        w_arr = -1.0 - (1.0 - th) / (3.0 * math.log(10.0))

    elif mode == "wcdm":
        w0 = _check_float(w, "w", min_val=-3.0, max_val=1.0)
        w_arr = np.full(n_pts, w0, dtype=float)
        u_arr = np.exp(np.clip(-3.0 * (1.0 + w0) * Ng, -700.0, 200.0))

    elif mode == "mirage":
        w0 = _check_float(w, "w", min_val=-3.0, max_val=1.0)
        wa_eff = -3.66 * (1.0 + w0)
        w_arr = w0 + wa_eff * (1.0 - ag)
        u_arr = np.exp(np.clip(-3.0 * (1.0 + w0 + wa_eff) * Ng + 3.0 * wa_eff * (ag - 1.0), -700.0, 200.0))

    elif mode == "cpl":
        w0 = _check_float(w, "w", min_val=-3.0, max_val=1.5)
        wa_v = _check_float(wa, "wa", min_val=-6.0, max_val=3.0)
        w_arr = w0 + wa_v * (1.0 - ag)
        u_arr = np.exp(np.clip(-3.0 * (1.0 + w0 + wa_v) * Ng + 3.0 * wa_v * (ag - 1.0), -700.0, 200.0))

    elif mode == "ba":
        w0 = _check_float(w, "w", min_val=-3.0, max_val=1.5)
        wa_v = _check_float(wa, "wa", min_val=-5.0, max_val=3.0)
        z = np.exp(-Ng) - 1.0
        w_arr = w0 + wa_v * z * (1.0 + z) / (1.0 + z * z)
        ln_u = 3.0 * (1.0 + w0) * np.log1p(z) + 1.5 * wa_v * np.log1p(z * z)
        u_arr = np.exp(np.clip(ln_u, -700.0, 200.0))

    elif mode == "sr_vcdm":
        # Borghetto/De Felice et al. (arXiv:2606.17951): w(a) = w0 * a^(-1/2), clamped >= -6 for CAMB PPF
        w0 = _check_float(w, "w", min_val=-3.0, max_val=-0.05)
        w_arr = np.maximum(w0 * np.exp(-0.5 * Ng), -6.0)
        integ = -3.0 * (1.0 + w_arr)
        dNs = np.diff(Ng)
        ln_u = np.zeros(n_pts, dtype=float)
        seg = 0.5 * (integ[:-1] + integ[1:]) * dNs
        ln_u[:-1] = -np.cumsum(seg[::-1])[::-1]
        u_arr = np.exp(np.clip(ln_u, -700.0, 200.0))

    elif mode == "holoeos":
        # De Felice et al. (arXiv:2611.17374): w(a) = w0 * (H(a)/H0)^q  [wa stores q]
        w0 = _check_float(w, "w", min_val=-3.0, max_val=-0.05)
        q_v = _check_float(wa, "wa (q_Holo)", min_val=-2.0, max_val=3.0)
        u_arr = np.empty(n_pts, dtype=float)
        w_arr = np.empty(n_pts, dtype=float)
        u_arr[-1] = 1.0
        w_arr[-1] = max(min(w0, 2.5), -6.0)
        for i in range(n_pts - 1, 0, -1):
            dN_step = float(Ng[i] - Ng[i - 1])
            E_i = math.sqrt(max(base[i] + Ol0 * u_arr[i], 1e-30))
            w_i = max(min(w0 * (E_i ** q_v), 2.5), -6.0)
            w_arr[i] = w_i
            ln_ui = math.log(max(u_arr[i], 1e-300))
            u_pr = math.exp(max(min(ln_ui + 3.0 * (1.0 + w_i) * dN_step, 200.0), -650.0))
            E_p = math.sqrt(max(base[i - 1] + Ol0 * u_pr, 1e-30))
            w_p = max(min(w0 * (E_p ** q_v), 2.5), -6.0)
            ln_un = ln_ui + 1.5 * ((1.0 + w_i) + (1.0 + w_p)) * dN_step
            u_arr[i - 1] = math.exp(max(min(ln_un, 200.0), -650.0))
        E_0 = math.sqrt(max(base[0] + Ol0 * u_arr[0], 1e-30))
        w_arr[0] = max(min(w0 * (E_0 ** q_v), 2.5), -6.0)

    elif mode == "vcdm_m2":
        src = minus_dbase / Ol0
        dNs = np.diff(Ng)

        def shoot_m2(s_try):
            kp = 2.0 * s_try / Ol0
            u = (src[0] * Ol0) / (2.0 * s_try * (base[0] ** 1.5))
            for i in range(n_pts - 1):
                half = 0.5 * float(dNs[i])
                E0 = math.sqrt(base[i] + Ol0 * u)
                r0 = src[i] - kp * (E0 ** 3) * u
                u1 = max(u, 1e-18)
                for _ in range(7):
                    E1 = math.sqrt(base[i + 1] + Ol0 * u1)
                    r1 = src[i + 1] - kp * (E1 ** 3) * u1
                    g = u1 - u - half * (r0 + r1)
                    dr1 = -kp * (E1 ** 3 + 1.5 * Ol0 * E1 * u1)
                    u1 = max(u1 - g / (1.0 - half * dr1), 1e-26)
                u = u1
            return u - 1.0

        try:
            s0 = brentq(shoot_m2, 0.10, 3.0, xtol=1e-11)
        except ValueError:
            return None
        kp = 2.0 * s0 / Ol0
        u_arr = np.empty(n_pts, dtype=float)
        u = (src[0] * Ol0) / (2.0 * s0 * (base[0] ** 1.5))
        u_arr[0] = u
        for i in range(n_pts - 1):
            half = 0.5 * float(dNs[i])
            E0 = math.sqrt(base[i] + Ol0 * u)
            r0 = src[i] - kp * (E0 ** 3) * u
            u1 = max(u, 1e-18)
            for _ in range(8):
                E1 = math.sqrt(base[i + 1] + Ol0 * u1)
                r1 = src[i + 1] - kp * (E1 ** 3) * u1
                g = u1 - u - half * (r0 + r1)
                dr1 = -kp * (E1 ** 3 + 1.5 * Ol0 * E1 * u1)
                u1 = max(u1 - g / (1.0 - half * dr1), 1e-26)
            u = u1
            u_arr[i + 1] = u

        h2 = base + Ol0 * u_arr
        du = src - kp * (h2 ** 1.5) * u_arr
        w_arr = np.clip(-1.0 - (1.0 / 3.0) * (du / np.maximum(u_arr, 1e-30)), -6.0, 2.5)
        H0_s = (H0 * 1000.0) / MPC_M
        RH_over_lP_60 = ((C_SI / H0_s) / L_P_SI) / 1e60
        V_alpha_182 = (s0 / Ol0) * (RH_over_lP_60 ** 3) / 100.0
        meta["s0"] = float(s0)
        meta["V_star_182"] = float(V_alpha_182)
        meta["V_buf_183"] = float((8.0 * math.pi / 3.0) * V_alpha_182 / 10.0)

    h2_arr = base + Ol0 * u_arr
    if np.any(h2_arr <= 0.0) or not np.all(np.isfinite(h2_arr)) or not np.all(np.isfinite(w_arr)):
        return None
    E_arr = np.sqrt(h2_arr)

    # Locate z_cross (w = -1 crossing at z < 5)
    z_cross = float("nan")
    for i in range(n_pts - 1, 0, -1):
        if Ng[i] < -math.log(6.0):
            break
        if (w_arr[i] + 1.0) * (w_arr[i - 1] + 1.0) <= 0.0 and abs(w_arr[i] - w_arr[i - 1]) > 1e-6:
            frac = abs(w_arr[i - 1] + 1.0) / (abs(w_arr[i] + 1.0) + abs(w_arr[i - 1] + 1.0))
            Nc = float(Ng[i - 1] + frac * (Ng[i] - Ng[i - 1]))
            z_cross = math.exp(-Nc) - 1.0
            break
    meta["w0"] = float(w_arr[-1])
    meta["z_cross"] = z_cross
    meta["Om0"] = float(Om_bm + Onu0)
    meta["Ol0"] = float(Ol0)
    return {
        "N": Ng, "a": ag, "w": w_arr, "u": u_arr, "E": E_arr,
        "Om_N": (rm + rnu) / h2_arr, "Ode_N": (Ol0 * u_arr) / h2_arr,
        "meta": meta,
    }


# =============================================================================
# 4. EXACT LINEAR PERTURBATION AUDIT: VCDM VS PPF
# =============================================================================
def audit_vcdm_vs_ppf_for_model(bg_dict, k_hmpc=0.10):
    """
    Checks the difference between exact linear VCDM perturbations
      Delta_m'' + (2 + xi - mu_g'/mu_g)*Delta_m' - (3/2)*Omega_m*mu_g*Delta_m = 0,
      mu_g(K, N) = (K^2 - 3*xi) / (K^2 + 4.5*Omega_m)
    and the PPF approximation (mu_g == 1) at clustering/lensing scale k_hmpc.
    Also checks ghost-free stability (min(-3*xi) > 0) for z <= 50.
    """
    Ng = bg_dict["N"]
    E = bg_dict["E"]
    Om = bg_dict["Om_N"]
    cs_lnE = CubicSpline(Ng, np.log(E))
    xi_arr = cs_lnE.derivative(1)(Ng)

    m_late = Ng >= -4.0
    min_neg3xi = float(np.min(-3.0 * xi_arr[m_late]))
    stable = min_neg3xi > 0.0

    # Integrate linear growth from N_start = -4.0 to 0.0 for exact VCDM vs PPF
    N_start = -4.0
    k_c100 = k_hmpc * (C_KM_S / 100.0)
    N_sub = Ng[Ng >= -4.3]
    a_sub = np.exp(N_sub)
    E_sub = np.interp(N_sub, Ng, E)
    xi_sub = cs_lnE.derivative(1)(N_sub)
    Om_sub = np.interp(N_sub, Ng, Om)
    K2_sub = (k_c100 / (a_sub * E_sub)) ** 2
    mu_sub = (K2_sub - 3.0 * xi_sub) / (K2_sub + 4.5 * Om_sub)
    if np.any(mu_sub <= 0.0):
        return {"stable": False, "min_neg3xi": min_neg3xi, "dD0_pct": float("nan"), "mu_z0": float(mu_sub[-1])}

    cs_xi = CubicSpline(N_sub, xi_sub)
    cs_Om = CubicSpline(N_sub, Om_sub)
    cs_mu = CubicSpline(N_sub, mu_sub)
    cs_dmu = cs_mu.derivative(1)

    def _run_growth(use_exact):
        def rhs(N, y):
            D, Dp = y
            xv = float(cs_xi(N))
            ov = float(cs_Om(N))
            if use_exact:
                mv = float(cs_mu(N))
                dmv = float(cs_dmu(N))
                fric = 2.0 + xv - (dmv / mv)
                return [Dp, -fric * Dp + 1.5 * ov * mv * D]
            return [Dp, -(2.0 + xv) * Dp + 1.5 * ov * D]

        a_i = math.exp(N_start)
        sol = solve_ivp(rhs, (N_start, 0.0), [a_i, a_i], method="DOP853", rtol=1e-9, atol=1e-11)
        return float(sol.y[0, -1])

    D0_ex = _run_growth(True)
    D0_ppf = _run_growth(False)
    return {
        "stable": stable,
        "min_neg3xi": min_neg3xi,
        "mu_z0": float(mu_sub[-1]),
        "dD0_pct": 100.0 * (D0_ex / D0_ppf - 1.0),
    }


# =============================================================================
# 5. BAYESIAN EVIDENCE (TG-RIS + LAPLACE) AND DIC FROM MCMC CHAINS
# =============================================================================
def compute_tg_ris_and_laplace_evidence(samples, weights, minuslogpost, bounds=None, alpha_scale=0.80, r_quantile=0.70, seed=42):
    """
    Computes Bayesian evidence ln Z directly from a weighted MCMC chain via two independent estimators:
      1) TG-RIS (Truncated-Gaussian Reciprocal Importance Sampling) with exact prior-boundary
         correction and 8-block jackknife uncertainty +-sigma;
      2) Gaussian/Laplace evidence ln Z_Laplace for cross-verification.
    Does not mutate input arrays.
    """
    X = np.asarray(samples, dtype=float)
    w = np.asarray(weights, dtype=float)
    mlp = np.asarray(minuslogpost, dtype=float)
    if X.ndim != 2 or w.ndim != 1 or mlp.ndim != 1 or X.shape[0] != w.size or w.size != mlp.size:
        raise ValueError("Inconsistent shapes of samples, weights, and minuslogpost.")
    N, d = X.shape
    if N < max(50, 3 * d):
        raise ValueError(f"Chain too short: N={N} for dim d={d}.")
    if np.any(w <= 0.0) or not (np.all(np.isfinite(X)) and np.all(np.isfinite(w)) and np.all(np.isfinite(mlp))):
        raise ValueError("Arrays contain non-positive weights or NaN/Inf.")

    lp = -mlp  # ln(L * pi)
    w_norm = w / np.sum(w)
    mu = np.sum(X * w_norm[:, None], axis=0)
    dX = X - mu
    C = (dX * w_norm[:, None]).T @ dX
    C = 0.5 * (C + C.T)
    evals, evecs = np.linalg.eigh(C)
    max_ev = float(np.max(evals))
    if max_ev <= 0.0:
        raise ValueError("Singular chain covariance matrix.")
    evals = np.maximum(evals, 1e-14 * max_ev)
    C_reg = (evecs * evals) @ evecs.T
    _, logdet_C = np.linalg.slogdet(C_reg)

    # 1. Gaussian/Laplace evidence (using <lp> + d/2 for robustness against noisy max(lp))
    mean_lp = float(np.sum(w_norm * lp))
    lnZ_gauss = mean_lp + 0.5 * d * (1.0 + math.log(2.0 * math.pi)) + 0.5 * logdet_C

    # 2. TG-RIS (non-Gaussian accurate, robust to skewness and prior boundaries)
    Cq = (alpha_scale ** 2) * C_reg
    L = np.linalg.cholesky(Cq)
    _, logdet_Cq = np.linalg.slogdet(Cq)
    Z_w = np.linalg.solve(L, dX.T).T
    r2 = np.sum(Z_w ** 2, axis=1)

    order = np.argsort(r2)
    cdf_w = np.cumsum(w_norm[order])
    idx_q = int(np.searchsorted(cdf_w, r_quantile))
    R2_cut = float(r2[order[min(idx_q, N - 1)]])
    mass_ball = float(gammainc(0.5 * d, 0.5 * R2_cut))
    if mass_ball < 1e-15:
        return {"lnZ_tgris": float("nan"), "err_tgris": float("nan"), "lnZ_gauss": lnZ_gauss}

    # Estimate exact fraction of the truncated ellipsoid inside finite prior bounds
    prior_frac = 1.0
    if bounds is not None and len(bounds) == d:
        has_finite = any((lo is not None or hi is not None) for (lo, hi) in bounds)
        if has_finite:
            rng = np.random.default_rng(seed)
            # Exact sampling from truncated standard normal r^2 <= R2_cut:
            n_mc = 12000
            dirs = rng.normal(size=(n_mc, d))
            dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
            # Sample radius directly from truncated chi^2_d CDF on [0, R2_cut]:
            r2_grid = np.linspace(0.0, R2_cut, 1001)
            cdf_grid = gammainc(0.5 * d, 0.5 * r2_grid) / mass_ball
            u_draw = rng.random(n_mc)
            r_draw = np.sqrt(np.interp(u_draw, cdf_grid, r2_grid))
            draws = mu[None, :] + (dirs * r_draw[:, None]) @ L.T
            ok = np.ones(n_mc, dtype=bool)
            for j, (lo, hi) in enumerate(bounds):
                if lo is not None:
                    ok &= (draws[:, j] >= lo)
                if hi is not None:
                    ok &= (draws[:, j] <= hi)
            prior_frac = max(float(np.mean(ok)), 1e-6)

    eff_mass = mass_ball * prior_frac
    mask = r2 <= R2_cut
    log_q = -0.5 * d * math.log(2.0 * math.pi) - 0.5 * logdet_Cq - 0.5 * r2[mask] - math.log(eff_mass)
    lnZ_tgris = -float(logsumexp(np.log(w_norm[mask]) + log_q - lp[mask]))

    # 8-block jackknife uncertainty +-sigma (accounts for MCMC autocorrelation)
    n_blk = 8
    blk_sz = N // n_blk
    blk_vals = []
    for b in range(n_blk):
        sl = slice(b * blk_sz, (b + 1) * blk_sz)
        wb = w[sl] / np.sum(w[sl])
        mb = r2[sl] <= R2_cut
        if int(np.sum(mb)) < 5:
            continue
        lqb = -0.5 * d * math.log(2.0 * math.pi) - 0.5 * logdet_Cq - 0.5 * r2[sl][mb] - math.log(eff_mass)
        blk_vals.append(-float(logsumexp(np.log(wb[mb]) + lqb - lp[sl][mb])))
    err_tgris = float(np.std(blk_vals, ddof=1) / math.sqrt(len(blk_vals))) if len(blk_vals) >= 3 else float("nan")

    return {
        "lnZ_tgris": lnZ_tgris,
        "err_tgris": err_tgris,
        "lnZ_gauss": lnZ_gauss,
        "prior_frac": prior_frac,
        "dim": d,
    }


# =============================================================================
# 6. COBAYA + CAMB INTERFACE (UNIFIED CLASS FOR ALL 9 MODELS)
# =============================================================================
_HILLIPOP_PATCHED = False


def patch_hillipop_memory():
    """In-place symmetrization patch for HiLLiPoP 29758x29758 invcov (saves ~13.2 GB RAM on Windows)."""
    global _HILLIPOP_PATCHED
    if _HILLIPOP_PATCHED:
        return
    try:
        from planck_2020_hillipop import hillipop as hmod
        if hasattr(hmod, "Hillipop"):
            orig_fn = hmod.Hillipop._read_invcovmatrix

            def _fast_inplace_invcov(self, filename):
                from astropy.io import fits
                with fits.open(filename) as hdul:
                    mat = np.asarray(hdul[0].data, dtype=np.float64)
                n = mat.shape[0]
                iu = np.triu_indices(n, k=1)
                mat[(iu[1], iu[0])] = mat[iu]
                return mat

            hmod.Hillipop._read_invcovmatrix = _fast_inplace_invcov
            _HILLIPOP_PATCHED = True
            print("[RAM-PATCH] HiLLiPoP _read_invcovmatrix switched to in-place symmetrization.")
    except Exception:
        pass


def make_custom_camb_class(mode):
    """Creates a Cobaya CAMB theory subclass for tabulated w(a) models (vcdm_m2, pede, sr_vcdm, ba, holoeos)."""
    from cobaya.theories.camb import CAMB

    class BenchmarkDECAMB(CAMB):
        _de_mode = mode

        def set(self, params_values_dict, state):
            # Extract w/wa and initialize base CAMB with (-1, 0)
            w_val = params_values_dict.get("w", None)
            wa_val = params_values_dict.get("wa", None)
            clean = dict(params_values_dict)
            if "w" in clean:
                clean["w"] = -1.0
            if "wa" in clean:
                clean["wa"] = 0.0
            pars = super().set(clean, state)
            if pars is None:
                return None
            H0 = float(clean.get("H0", pars.H0))
            ombh2 = float(clean.get("ombh2", pars.ombh2))
            omch2 = float(clean.get("omch2", pars.omch2))
            omnuh2 = float(pars.omnuh2)
            bg = solve_dark_energy_w_of_a(
                self._de_mode, H0=H0, ombh2=ombh2, omch2=omch2, omnuh2=omnuh2,
                w=w_val, wa=wa_val, n_pts=305,
            )
            if bg is None:
                return None
            try:
                pars.set_dark_energy_w_a(bg["a"], bg["w"], dark_energy_model="ppf")
            except Exception:
                return None
            return pars

    BenchmarkDECAMB.__name__ = f"CAMB_{mode}"
    return BenchmarkDECAMB


def has_act_dr6_lensing_data():
    """Checks whether ACT DR6 lensing v1.2 data is unpacked in act_dr6_lenslike/data/v1.2."""
    try:
        import act_dr6_lenslike
        v12_dir = os.path.join(os.path.dirname(act_dr6_lenslike.__file__), "data", "v1.2")
        return os.path.isdir(v12_dir) and len(os.listdir(v12_dir)) > 0
    except Exception:
        return False


class _JnpCompatProxy:
    """
    Compatibility proxy for candl 2.2.0 with JAX 0.5+/0.6+ (Python 3.14):
    converts Python list arguments via orig.asarray(...) without modifying global jax.numpy.
    """
    def __init__(self, orig_jnp):
        self._orig = orig_jnp

    def _to_arr(self, a):
        if isinstance(a, (list, tuple)):
            return self._orig.asarray(a)
        return a

    def atleast_1d(self, *arys):
        return self._orig.atleast_1d(*(self._to_arr(a) for a in arys))

    def atleast_2d(self, *arys):
        return self._orig.atleast_2d(*(self._to_arr(a) for a in arys))

    def atleast_3d(self, *arys):
        return self._orig.atleast_3d(*(self._to_arr(a) for a in arys))

    def dot(self, a, b, *args, **kwargs):
        return self._orig.dot(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def matmul(self, x1, x2, *args, **kwargs):
        return self._orig.matmul(self._to_arr(x1), self._to_arr(x2), *args, **kwargs)

    def inner(self, a, b, *args, **kwargs):
        return self._orig.inner(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def outer(self, a, b, *args, **kwargs):
        return self._orig.outer(self._to_arr(a), self._to_arr(b), *args, **kwargs)

    def sum(self, a, *args, **kwargs):
        return self._orig.sum(self._to_arr(a), *args, **kwargs)

    def mean(self, a, *args, **kwargs):
        return self._orig.mean(self._to_arr(a), *args, **kwargs)

    def sqrt(self, x, *args, **kwargs):
        return self._orig.sqrt(self._to_arr(x), *args, **kwargs)

    def abs(self, x, *args, **kwargs):
        return self._orig.abs(self._to_arr(x), *args, **kwargs)

    def exp(self, x, *args, **kwargs):
        return self._orig.exp(self._to_arr(x), *args, **kwargs)

    def log(self, x, *args, **kwargs):
        return self._orig.log(self._to_arr(x), *args, **kwargs)

    def __getattr__(self, name):
        return getattr(self._orig, name)


def _patch_candl_jax_compat():
    """Attaches _JnpCompatProxy to loaded candl.* modules without mutating global jax.numpy."""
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


def _filter_candl_priors_no_tau(priors_list):
    """
    Removes internal candl Gaussian priors on optical depth tau (intended for standalone SPT-3G)
    to prevent double-counting tau with Planck LoLLiPoP. Returns (kept_priors, dropped_param_names).
    """
    tau_names = {"tau", "tau_reio", "optical_depth"}
    kept, dropped = [], []
    for pr in (priors_list or []):
        p_names = list(getattr(pr, "par_names", []) or [])
        if any(str(p).lower() in tau_names for p in p_names):
            dropped.extend(p_names)
        else:
            kept.append(pr)
    return kept, dropped


def build_spt_d1_lite_cobaya_entry():
    """
    Clean Cobaya 3.6.2 wrapper for SPT-3G D1 TnE_lite (spt_candl_data + candl v2.2)
    jointly with Planck LoLLiPoP: drops internal tau prior and keeps calibration priors once inside candl.
    """
    import candl
    import spt_candl_data
    from cobaya.likelihood import Likelihood
    _n_patched = _patch_candl_jax_compat()
    if _n_patched > 0:
        print(f"  [JAX-PATCH] Activated _JnpCompatProxy for {_n_patched} candl.* modules.")

    def _init_candl_like(quiet=False):
        try:
            lk = candl.Like(spt_candl_data.SPT3G_D1_TnE_lite, feedback=not quiet)
        except TypeError:
            lk = candl.Like(spt_candl_data.SPT3G_D1_TnE_lite)
        kept, dropped = _filter_candl_priors_no_tau(getattr(lk, "priors", []))
        lk.priors = kept
        return lk, dropped

    probe, dropped_tau = _init_candl_like(quiet=True)
    if dropped_tau:
        print(f"  [SPT-3G D1] Dropped internal candl prior on {dropped_tau} (using Planck LoLLiPoP, no double counting).")

    ells_probe = getattr(probe, "ells", None)
    if ells_probe is not None and len(ells_probe) >= 2:
        ell_min_req = int(ells_probe[0])
        ell_max_req = int(ells_probe[-1])
    else:
        ell_min_req = int(getattr(probe, "ell_min", 2))
        ell_max_req = int(getattr(probe, "ell_max", 4000))

    # Collect nuisance parameters from required_nuisance_parameters and remaining priors
    nuis_names = list(getattr(probe, "required_nuisance_parameters", []))
    candl_priors = {}
    for pr in getattr(probe, "priors", []):
        p_names = list(getattr(pr, "par_names", []) or [])
        for idx_p, pn in enumerate(p_names):
            if pn not in nuis_names:
                nuis_names.append(pn)
            if len(p_names) == 1:
                candl_priors[pn] = pr

    extra_params = {}
    for pn in nuis_names:
        pr = candl_priors.get(pn, None)
        if pr is not None and hasattr(pr, "central_value") and hasattr(pr, "prior_std"):
            cv = float(np.atleast_1d(pr.central_value)[0])
            sd = float(np.atleast_1d(pr.prior_std)[0])
            # Flat box in Cobaya: Gaussian prior is already applied once inside candl.log_like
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
        def initialize(self):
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

        def get_requirements(self):
            req = {"Cl": {"tt": self._ell_max, "te": self._ell_max, "ee": self._ell_max}}
            for pn in self._nuis:
                req[pn] = None
            return req

        def logp(self, **params_values):
            cls = self.provider.get_Cl(ell_factor=True, units="FIRASmuK2")
            l0, l1 = self._ell_min, self._ell_max
            ell = np.arange(l0, l1 + 1, dtype=float)
            dl_dict = {
                "TT": np.asarray(cls["tt"][l0:l1 + 1], dtype=float),
                "TE": np.asarray(cls["te"][l0:l1 + 1], dtype=float),
                "EE": np.asarray(cls["ee"][l0:l1 + 1], dtype=float),
                "ell": ell,
            }
            pars = {"Dl": dl_dict}
            for pn in self._nuis:
                pars[pn] = float(params_values[pn])
            val = float(self._like.log_like(pars))
            if not math.isfinite(val):
                return -np.inf
            return val

    return "spt3g_d1_tne_lite", {"external": SPT3GD1LiteCobaya}, extra_params, {}


def run_environment_doctor(packages_path="./packages"):
    """Checks availability of required Python packages and Cobaya data files."""
    print("=== ENVIRONMENT AND DATA DIAGNOSTICS (--doctor) ===")
    print(f"  Python {sys.version.split()[0]} | NumPy {np.__version__} | packages={os.path.abspath(packages_path)}")
    mods = ["camb", "cobaya", "planck_2020_hillipop", "planck_2020_lollipop",
            "act_dr6_cmbonly", "act_dr6_lenslike", "candl", "spt_candl_data"]
    for m in mods:
        try:
            mod = __import__(m)
            ver = getattr(mod, "__version__", "OK")
            print(f"  [OK  ] Python module {m:24s} ({ver})")
        except Exception as exc:
            print(f"  [MISS] Python module {m:24s} -> {exc}")

    # Check data directories
    data_root = os.path.join(os.path.abspath(packages_path), "data")
    checks = [
        ("DESI DR2 BAO",         glob.glob(os.path.join(data_root, "*bao*", "*desi*dr2*")) + glob.glob(os.path.join(data_root, "*desi*dr2*"))),
        ("Pantheon+ SN",         glob.glob(os.path.join(data_root, "*sn*", "*Pantheon*"))),
        ("DESY5 SN",             glob.glob(os.path.join(data_root, "*sn*", "*DES*Y5*")) + glob.glob(os.path.join(data_root, "*sn*", "*DES-SN5YR*"))),
        ("DES-Dovekie SN",       glob.glob(os.path.join(data_root, "*sn*", "*Dovekie*")) + glob.glob(os.path.join(data_root, "*sn*", "*dovekie*"))),
        ("Union3 SN",            glob.glob(os.path.join(data_root, "*sn*", "*Union3*")) + glob.glob(os.path.join(data_root, "*sn*", "*union3*"))),
        ("PR4 CamSpec",          glob.glob(os.path.join(data_root, "*CamSpec*")) + glob.glob(os.path.join(data_root, "*planck*NPIPE*"))),
        ("PR4 HiLLiPoP",         glob.glob(os.path.join(data_root, "*hillipop*"))),
        ("ACT DR6 CMB-only",     glob.glob(os.path.join(data_root, "*ACTDR6*")) + glob.glob(os.path.join(data_root, "*act*dr6*"))),
        ("PlanckActCut",         glob.glob(os.path.join(data_root, "*Planck*Cut*")) + glob.glob(os.path.join(data_root, "*planck*act*"))),
    ]
    for nm, hits in checks:
        st = "OK  " if hits else "INFO"
        detail = os.path.basename(hits[0]) if hits else "not found in packages/data (may reside inside pip package)"
        print(f"  [{st}] Data   {nm:20s} -> {detail}")

    if has_act_dr6_lensing_data():
        print("  [OK  ] ACT DR6 Lensing v1.2 data unpacked in act_dr6_lenslike/data/v1.2")
    else:
        print("  [WARN] ACT DR6 Lensing v1.2 not unpacked -> falling back to PR4 Lensing for pact/pactspt.")
    print("=" * 72)


def build_cobaya_info(mode, cmb_mode="camspec", sn_mode="none", packages_path="./packages"):
    """Builds Cobaya 3.6.2 info dictionary for the chosen model and data combination."""
    if mode not in MODEL_CATALOG:
        raise ValueError(f"Unknown model: {mode}")
    if cmb_mode not in ("camspec", "hillipop", "plik_lite", "pact", "pactspt"):
        raise ValueError(f"Unknown CMB preset: {cmb_mode}")
    if sn_mode not in ("none", "pantheonplus", "desy5", "desdovekie", "union3"):
        raise ValueError(f"Unknown SN catalog: {sn_mode}")

    # Likelihoods
    likes = {
        "planck_2018_lowl.TT": None,
        "planck_2020_lollipop.lowlE": None,
        "bao.desi_dr2": None,
    }
    extra_like_params = {}
    extra_like_priors = {}
    use_act_lens = False

    if cmb_mode == "camspec":
        likes["planck_NPIPE_highl_CamSpec.TTTEEE"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode == "hillipop":
        patch_hillipop_memory()
        likes["planck_2020_hillipop.TTTEEE"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode == "plik_lite":
        likes["planck_2018_highl_plik.TTTEEE_lite_native"] = None
        likes["planckpr4lensing.PlanckPR4Lensing"] = None
    elif cmb_mode in ("pact", "pactspt"):
        # Non-overlapping multipole combination: PlanckActCut + ACT DR6 CMB-only
        likes["act_dr6_cmbonly.PlanckActCut"] = None
        likes["act_dr6_cmbonly"] = None
        # Official ACT DR6 cross-calibration prior (A_act = 1.0 +- 0.003) and tight ref scales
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
            print("  [INFO] ACT DR6 Lensing v1.2 not found -> using PR4 Lensing.")
            likes["planckpr4lensing.PlanckPR4Lensing"] = None
        if cmb_mode == "pactspt":
            spt_k, spt_cfg, spt_pars, spt_priors = build_spt_d1_lite_cobaya_entry()
            likes[spt_k] = spt_cfg
            extra_like_params.update(spt_pars)
            extra_like_priors.update(spt_priors)

    if sn_mode == "pantheonplus":
        likes["sn.pantheonplus"] = None
    elif sn_mode == "desy5":
        likes["sn.desy5"] = None
    elif sn_mode == "desdovekie":
        likes["sn.desdovekie"] = None
    elif sn_mode == "union3":
        likes["sn.union3"] = None

    # Base cosmological parameters
    params = {
        "logA": {"prior": {"min": 2.6, "max": 3.5}, "ref": {"dist": "norm", "loc": 3.045, "scale": 0.015}, "proposal": 0.012, "latex": r"\ln(10^{10} A_s)", "drop": True},
        "As":   {"value": "lambda logA: 1e-10*np.exp(logA)", "latex": r"A_s"},
        "ns":   {"prior": {"min": 0.88, "max": 1.05}, "ref": {"dist": "norm", "loc": 0.966, "scale": 0.004}, "proposal": 0.003, "latex": r"n_s"},
        "H0":   {"prior": {"min": 50.0, "max": 85.0}, "ref": {"dist": "norm", "loc": 67.5, "scale": 0.5}, "proposal": 0.35, "latex": r"H_0"},
        "ombh2": {"prior": {"min": 0.019, "max": 0.025}, "ref": {"dist": "norm", "loc": 0.02228, "scale": 0.00015}, "proposal": 0.00012, "latex": r"\Omega_b h^2"},
        "omch2": {"prior": {"min": 0.095, "max": 0.145}, "ref": {"dist": "norm", "loc": 0.1185, "scale": 0.0010}, "proposal": 0.0008, "latex": r"\Omega_c h^2"},
        "tau":  {"prior": {"min": 0.01, "max": 0.15}, "ref": {"dist": "norm", "loc": 0.058, "scale": 0.006}, "proposal": 0.005, "latex": r"\tau_{\rm reio}"},
        "omegam": {"latex": r"\Omega_m"},
        "sigma8": {"latex": r"\sigma_8"},
    }

    # Add model dark-energy and external likelihood parameters
    for pname, pspec in extra_like_params.items():
        if pname not in params:
            params[pname] = dict(pspec)
    for pname, pspec in MODEL_CATALOG[mode]["de_params"].items():
        params[pname] = dict(pspec)
    if mode == "mirage":
        params["wa"] = {"value": "lambda w: -3.66 * (1.0 + w)", "latex": r"w_a^{\rm mirage}"}

    extra_args = {
        "halofit_version": "mead",
        "bbn_predictor": "PArthENoPE_880.2_standard.dat",
        "lens_potential_accuracy": 4 if use_act_lens else (2 if cmb_mode in ("pact", "pactspt") else 1),
        "num_massive_neutrinos": N_MASSIVE_NU,
        "mnu": M_NU_EV,
        "nnu": N_EFF_TOTAL,
        "dark_energy_model": "ppf",
    }
    # Cobaya 3.6.2 automatically sets required lmax from ACT/SPT/Planck likelihoods.
    if cmb_mode in ("pact", "pactspt"):
        extra_args["lAccuracyBoost"] = 1.2

    if mode in ("lcdm", "wcdm", "mirage", "cpl"):
        theory = {"camb": {"extra_args": extra_args}}
    else:
        theory = {"camb": {"external": make_custom_camb_class(mode), "extra_args": extra_args}}

    info_dict = {
        "likelihood": likes,
        "theory": theory,
        "params": params,
        "packages_path": os.path.abspath(packages_path),
    }
    if extra_like_priors:
        info_dict["prior"] = extra_like_priors
    return info_dict


# =============================================================================
# 7. COBAYA CHAIN LOADER, CONVERGENCE (R-1, N_eff), DIC AND EVIDENCE
# =============================================================================
def load_cobaya_chain(prefix, burn_frac=0.30):
    """Loads Cobaya chain files <prefix>.<rank>.txt discarding initial burn_frac."""
    files = sorted(glob.glob(f"{prefix}.*.txt"))
    if not files:
        single = f"{prefix}.txt"
        if os.path.isfile(single):
            files = [single]
    if not files:
        return None

    headers = None
    chunks = []
    for fp in files:
        with open(fp, "r", encoding="utf-8") as f:
            hdr_line = f.readline().strip()
        if not hdr_line.startswith("#"):
            continue
        cols = hdr_line.lstrip("#").split()
        try:
            arr = np.loadtxt(fp, comments="#")
        except Exception:
            continue
        if arr.ndim == 1:
            if arr.size == len(cols):
                arr = arr[None, :]
            else:
                continue
        if arr.shape[0] < 30:
            continue
        b0 = int(arr.shape[0] * burn_frac)
        chunks.append(arr[b0:])
        headers = cols

    if not chunks or headers is None:
        return None
    data = np.vstack(chunks)
    col_idx = {c: i for i, c in enumerate(headers)}
    return {"headers": headers, "col_idx": col_idx, "data": data, "n_files": len(files)}


def compute_chain_diagnostics(ch, cosmo_cols):
    """Computes 4-split Gelman-Rubin R-1 (B/W) and Kish effective sample size N_eff."""
    data = ch["data"]
    ci = ch["col_idx"]
    w = data[:, ci["weight"]]
    N = data.shape[0]
    w_sum = float(np.sum(w))
    n_eff = float((w_sum ** 2) / np.sum(w ** 2))

    # 4-split R-1 on cosmological parameters
    valid_cols = [c for c in cosmo_cols if c in ci]
    if N < 40 or not valid_cols:
        return float("nan"), n_eff
    n_sp = 4
    sp_sz = N // n_sp
    r_vals = []
    for c in valid_cols:
        x = data[:, ci[c]]
        means, vars_ = [], []
        for s in range(n_sp):
            sl = slice(s * sp_sz, (s + 1) * sp_sz)
            ws = w[sl] / np.sum(w[sl])
            xs = x[sl]
            ms = float(np.sum(ws * xs))
            vs = float(np.sum(ws * ((xs - ms) ** 2)))
            means.append(ms)
            vars_.append(vs)
        W = float(np.mean(vars_))
        B = float(np.var(means, ddof=1))
        if W > 1e-30:
            r_vals.append(B / W)
    r_minus_1 = float(max(r_vals)) if r_vals else float("nan")
    return r_minus_1, n_eff


def load_min_record(chains_dir, mode, tag):
    """Loads best-fit minimum record from chains/min_<mode>_<tag>.minimum.txt if available."""
    min_fp = os.path.join(chains_dir, f"min_{mode}_{tag}.minimum.txt")
    if os.path.isfile(min_fp):
        with open(min_fp, "r", encoding="utf-8") as f:
            lines = [ln.strip() for ln in f if ln.strip()]
        hdr = None
        vals = None
        for ln in lines:
            if ln.startswith("#") and "minuslogpost" in ln:
                hdr = ln.lstrip("#").split()
            elif not ln.startswith("#") and hdr is not None:
                parts = ln.split()
                if len(parts) == len(hdr):
                    vals = [float(p) for p in parts]
                    break
        if hdr and vals:
            rec = dict(zip(hdr, vals))
            return rec
    return None


def summarize_model_chain(mode, ch, min_rec=None, cmb_mode="camspec"):
    """Full statistical summary: posterior means +- 1sigma, DIC, TG-RIS & Laplace ln Z, w(z), VCDM audit."""
    data = ch["data"]
    ci = ch["col_idx"]
    headers = ch["headers"]
    w = data[:, ci["weight"]]
    wn = w / np.sum(w)

    def _stat(col):
        if col not in ci:
            return float("nan"), float("nan")
        v = data[:, ci[col]]
        m = float(np.sum(wn * v))
        s = math.sqrt(max(float(np.sum(wn * ((v - m) ** 2))), 0.0))
        return m, s

    # Sampled parameters
    skip_prefixes = ("weight", "minuslogpost", "minuslogprior", "chi2", "As", "omegam", "sigma8", "beta_dusty")
    sampled_cols = []
    for c in headers:
        if any(c == sp or c.startswith(sp + "__") for sp in skip_prefixes):
            continue
        if mode == "mirage" and c == "wa":
            continue
        # Keep only varying parameters
        v = data[:, ci[c]]
        if float(np.std(v)) > 1e-12:
            sampled_cols.append(c)

    cosmo_cols = ["logA", "ns", "H0", "ombh2", "omch2", "tau"] + list(MODEL_CATALOG[mode]["de_params"].keys())
    r_m1, n_eff = compute_chain_diagnostics(ch, cosmo_cols)

    # Best chi2 across chain and optional minimize record
    chi2_arr = data[:, ci["chi2"]]
    idx_best = int(np.argmin(chi2_arr))
    best_chi2_chain = float(chi2_arr[idx_best])
    best_ch = {}
    for c in headers:
        if c.startswith("chi2__") and c not in ("chi2__BAO", "chi2__CMB", "chi2__SN"):
            best_ch[c] = float(data[idx_best, ci[c]])
    best_chi2 = best_chi2_chain
    if min_rec is not None and "chi2" in min_rec and float(min_rec["chi2"]) < best_chi2:
        best_chi2 = float(min_rec["chi2"])
        for k, v in min_rec.items():
            if k.startswith("chi2__") and k not in ("chi2__BAO", "chi2__CMB", "chi2__SN"):
                best_ch[k] = float(v)

    mean_chi2 = float(np.sum(wn * chi2_arr))
    var_chi2 = float(np.sum(wn * ((chi2_arr - mean_chi2) ** 2)))
    std_chi2 = math.sqrt(max(var_chi2, 0.0))
    dic = mean_chi2 + 0.5 * var_chi2

    # Prior bounds for TG-RIS boundary correction
    prior_bounds_map = {
        "logA": (2.6, 3.5), "ns": (0.88, 1.05), "H0": (50.0, 85.0),
        "ombh2": (0.019, 0.025), "omch2": (0.095, 0.145), "tau": (0.01, 0.15),
        "P_act": (0.9, 1.1), "Ecal": (0.8, 1.2), "Tcal": (0.8, 1.2),
    }
    for pname, pspec in MODEL_CATALOG[mode]["de_params"].items():
        prior_bounds_map[pname] = (pspec["prior"]["min"], pspec["prior"]["max"])
    bounds = [prior_bounds_map.get(c, (None, None)) for c in sampled_cols]

    # Bayesian evidence (TG-RIS + Laplace + alpha_scale in [0.70, 0.90] stability check)
    X_samp = data[:, [ci[c] for c in sampled_cols]]
    mlp = data[:, ci["minuslogpost"]]
    ev = compute_tg_ris_and_laplace_evidence(X_samp, w, mlp, bounds=bounds, alpha_scale=0.80)
    ev_a70 = compute_tg_ris_and_laplace_evidence(X_samp, w, mlp, bounds=bounds, alpha_scale=0.70)
    ev_a90 = compute_tg_ris_and_laplace_evidence(X_samp, w, mlp, bounds=bounds, alpha_scale=0.90)
    ev_spread = 0.5 * abs(ev_a90["lnZ_tgris"] - ev_a70["lnZ_tgris"])
    idx_map_post = int(np.argmin(mlp))
    chi2_at_map = float(chi2_arr[idx_map_post])

    # Primary posterior statistics
    H0_m, H0_s = _stat("H0")
    Om_m, Om_s = _stat("omegam")
    s8_m, s8_s = _stat("sigma8")
    omb_m, omb_s = _stat("ombh2")
    omc_m, omc_s = _stat("omch2")
    ns_m, ns_s = _stat("ns")
    tau_m, tau_s = _stat("tau")
    w_m, w_s = _stat("w")
    wa_m, wa_s = _stat("wa")

    # S8 = sigma8 * sqrt(omegam / 0.3)
    S8_arr = data[:, ci["sigma8"]] * np.sqrt(data[:, ci["omegam"]] / 0.3)
    S8_m = float(np.sum(wn * S8_arr))
    S8_s = math.sqrt(max(float(np.sum(wn * ((S8_arr - S8_m) ** 2))), 0.0))
    shoes_sig = (73.04 - H0_m) / math.hypot(1.04, H0_s)

    # Reconstruct 68% posterior bands for w_DE(z) and rho_DE(z) from chain draws
    z_grid = np.linspace(0.0, 2.5, 126)
    N_z = -np.log1p(z_grid)
    rng = np.random.default_rng(77)
    n_draw = min(100, data.shape[0])
    draw_idx = rng.choice(data.shape[0], size=n_draw, replace=True, p=wn)
    w_draws, u_draws, w0_list, zx_list, vstar_list = [], [], [], [], []
    for idx in draw_idx:
        bg_i = solve_dark_energy_w_of_a(
            mode,
            H0=float(data[idx, ci["H0"]]),
            ombh2=float(data[idx, ci["ombh2"]]),
            omch2=float(data[idx, ci["omch2"]]),
            omnuh2=0.000644,
            w=float(data[idx, ci["w"]]) if "w" in ci else None,
            wa=float(data[idx, ci["wa"]]) if "wa" in ci else None,
            n_pts=201,
        )
        if bg_i is None:
            continue
        w_draws.append(np.interp(N_z, bg_i["N"], bg_i["w"]))
        u_draws.append(np.interp(N_z, bg_i["N"], bg_i["u"]))
        w0_list.append(bg_i["meta"]["w0"])
        if math.isfinite(bg_i["meta"]["z_cross"]):
            zx_list.append(bg_i["meta"]["z_cross"])
        if math.isfinite(bg_i["meta"]["V_star_182"]):
            vstar_list.append(bg_i["meta"]["V_star_182"])

    w_med = np.median(w_draws, axis=0) if w_draws else np.full_like(z_grid, -1.0)
    w_lo = np.percentile(w_draws, 16, axis=0) if w_draws else w_med
    w_hi = np.percentile(w_draws, 84, axis=0) if w_draws else w_med
    u_med = np.median(u_draws, axis=0) if u_draws else np.ones_like(z_grid)
    u_lo = np.percentile(u_draws, 16, axis=0) if u_draws else u_med
    u_hi = np.percentile(u_draws, 84, axis=0) if u_draws else u_med

    # Exact sub-horizon VCDM vs PPF audit at posterior mean
    bg_mean = solve_dark_energy_w_of_a(
        mode, H0=H0_m, ombh2=omb_m, omch2=omc_m, omnuh2=0.000644,
        w=w_m if math.isfinite(w_m) else None, wa=wa_m if math.isfinite(wa_m) else None, n_pts=305
    )
    vcdm_audit = audit_vcdm_vs_ppf_for_model(bg_mean, k_hmpc=0.10) if bg_mean is not None else {"stable": False, "dD0_pct": float("nan"), "min_neg3xi": float("nan")}

    return {
        "mode": mode, "label": MODEL_CATALOG[mode]["label"], "short": MODEL_CATALOG[mode]["short"],
        "dk": MODEL_CATALOG[mode]["dk"],
        "best_chi2": best_chi2, "chi2_at_map": chi2_at_map, "mean_chi2": mean_chi2, "std_chi2": std_chi2, "dic": dic,
        "r_m1": r_m1, "n_eff": n_eff, "dim_sampled": len(sampled_cols),
        "lnZ_tgris": ev["lnZ_tgris"], "err_tgris": ev["err_tgris"], "ev_spread": ev_spread, "lnZ_gauss": ev["lnZ_gauss"],
        "H0": (H0_m, H0_s), "Om": (Om_m, Om_s), "sigma8": (s8_m, s8_s), "S8": (S8_m, S8_s),
        "ombh2": (omb_m, omb_s), "omch2": (omc_m, omc_s), "ns": (ns_m, ns_s), "tau": (tau_m, tau_s),
        "w_param": (w_m, w_s), "wa_param": (wa_m, wa_s), "shoes_sig": shoes_sig,
        "w0_eff": (float(np.mean(w0_list)), float(np.std(w0_list))) if w0_list else (-1.0, 0.0),
        "z_cross": (float(np.mean(zx_list)), float(np.std(zx_list))) if zx_list else (float("nan"), float("nan")),
        "V_star_182": (float(np.mean(vstar_list)), float(np.std(vstar_list))) if vstar_list else (float("nan"), float("nan")),
        "best_channels": best_ch,
        "vcdm_audit": vcdm_audit,
        "z_grid": z_grid, "w_med": w_med, "w_lo": w_lo, "w_hi": w_hi, "u_med": u_med, "u_lo": u_lo, "u_hi": u_hi,
        "H0_chain": data[:, ci["H0"]], "Om_chain": data[:, ci["omegam"]], "S8_chain": S8_arr, "w_chain": wn,
    }


# =============================================================================
# 8. PUBLICATION REPORT AND 6-PANEL DASHBOARD GENERATION
# =============================================================================
def _plot_2d_contour_68(ax, x, y, w, color, ls, label, lw=2.0):
    """Draws a smooth 68% credible contour from a weighted 2D histogram."""
    from scipy.ndimage import gaussian_filter
    xb = np.linspace(float(np.percentile(x, 0.5)), float(np.percentile(x, 99.5)), 48)
    yb = np.linspace(float(np.percentile(y, 0.5)), float(np.percentile(y, 99.5)), 48)
    H, xe, ye = np.histogram2d(x, y, bins=[xb, yb], weights=w)
    H = gaussian_filter(H.T, sigma=1.35)
    H_flat = np.sort(H.ravel())[::-1]
    cdf = np.cumsum(H_flat) / max(float(np.sum(H_flat)), 1e-30)
    lv68 = float(H_flat[min(int(np.searchsorted(cdf, 0.68)), H_flat.size - 1)])
    xc = 0.5 * (xe[:-1] + xe[1:])
    yc = 0.5 * (ye[:-1] + ye[1:])
    ax.contour(xc, yc, H, levels=[lv68], colors=[color], linewidths=[lw], linestyles=[ls])
    xm, ym = float(np.sum(w * x)), float(np.sum(w * y))
    ax.scatter([xm], [ym], s=26, color=color, edgecolor="#111", lw=0.6, zorder=7, label=label)


def generate_benchmark_report_and_plots(tag, cmb_mode, sn_mode, summaries, out_dir="reports"):
    """Generates the English publication report (AIC/BIC/DIC/ln B/P(M|D)/VCDM audit/WL) and 6-panel figure."""
    os.makedirs(out_dir, exist_ok=True)
    n_data = NDATA_MAP.get(cmb_mode, 9960) + NSN_MAP.get(sn_mode, 0)
    ln_n = math.log(max(n_data, 2))

    # Canonical model ordering
    ordered = [summaries[m] for m in SUITES["full"] if m in summaries]
    ref = summaries.get("lcdm", ordered[0])

    # Normalized Bayesian model probabilities P(M_i | D) under equal model priors
    lnZs = np.array([r["lnZ_tgris"] for r in ordered], dtype=float)
    valid_z = np.isfinite(lnZs)
    if np.any(valid_z):
        lse = float(logsumexp(lnZs[valid_z]))
        probs = np.where(valid_z, np.exp(lnZs - lse), float("nan"))
    else:
        probs = np.full(len(ordered), float("nan"))

    lines = []
    lines.append("=" * 124)
    lines.append(f"FULL COSMOLOGICAL BENCHMARK: VCDM-M2 VS 2025-2026 RIVALS ({tag} | N_data ~ {n_data}, ln N = {ln_n:.2f})")
    lines.append(f"Date: {time.strftime('%Y-%m-%d %H:%M:%S')} | Python {sys.version.split()[0]}, NumPy {np.__version__} | Cobaya + CAMB MCMC")
    lines.append("=" * 124)

    lines.append("\n1. MODEL SELECTION SUMMARY: FREQUENTIST (Δχ², ΔAIC, ΔBIC) + FULL BAYESIAN (ΔDIC, ln B, P(M|D))")
    lines.append("-" * 124)
    lines.append(
        f"  {'Model':21s} | {'Δk':>2s} | {'Best χ²':>9s} | {'Δχ²':>7s} | {'ΔAIC':>7s} | {'ΔBIC':>7s} | "
        f"{'ΔDIC':>7s} | {'ln B (TG-RIS)':>15s} | {'ln B(Lap)':>9s} | {'P(M|D)':>7s} | {'R-1':>6s} | {'N_eff':>5s}"
    )
    lines.append("  " + "-" * 120)
    for r, pm in zip(ordered, probs):
        dchi2 = r["best_chi2"] - ref["best_chi2"]
        daic = dchi2 + 2.0 * (r["dk"] - ref["dk"])
        dbic = dchi2 + (r["dk"] - ref["dk"]) * ln_n
        ddic = r["dic"] - ref["dic"]
        lnB_tg = r["lnZ_tgris"] - ref["lnZ_tgris"]
        err_B = math.hypot(r["err_tgris"], ref["err_tgris"]) if r["mode"] != ref["mode"] else 0.0
        lnB_g = r["lnZ_gauss"] - ref["lnZ_gauss"]
        lnB_s = f"{lnB_tg:+6.2f} ± {err_B:4.2f}" if math.isfinite(lnB_tg) else "     n/a     "
        pm_s = f"{100.0 * pm:6.2f}%" if math.isfinite(pm) else "  n/a "
        lines.append(
            f"  {r['label']:21s} | {r['dk']:2d} | {r['best_chi2']:9.3f} | {dchi2:+7.3f} | {daic:+7.2f} | {dbic:+7.2f} | "
            f"{ddic:+7.2f} | {lnB_s:>15s} | {lnB_g:+9.2f} | {pm_s:>7s} | {r['r_m1']:6.4f} | {int(round(r['n_eff'])):5d}"
        )
    lines.append("  Jeffreys scale for ln B_{M,Λ}: >+1.0 weak, >+2.5 moderate, >+5.0 strong evidence vs ΛCDM (negative favors ΛCDM).")
    map_notes = ", ".join(f"{r['short']}:{r['chi2_at_map']-ref['chi2_at_map']:+.2f}" for r in ordered if r['mode'] != ref['mode'])
    spr_notes = ", ".join(f"{r['short']}:±{r['ev_spread']:.2f}" for r in ordered)
    lines.append(f"  Global MAP check Δχ² (at argmin -ln P): {map_notes}")
    lines.append(f"  TG-RIS stability across alpha_scale in [0.70, 0.90]: {spr_notes}")

    lines.append("\n2. POSTERIOR PARAMETERS (MEAN ± 1σ), SH0ES TENSION, AND SUB-HORIZON VCDM VS PPF AUDIT")
    lines.append("-" * 124)
    lines.append(
        f"  {'Model':21s} | {'H0':>13s} | {'Ω_m':>15s} | {'S_8':>15s} | {'SH0ES':>6s} | {'w0_eff':>13s} | {'z_×':>11s} | {'VCDM vs PPF':>12s}"
    )
    lines.append("  " + "-" * 120)
    for r in ordered:
        h_s = f"{r['H0'][0]:5.2f} ± {r['H0'][1]:4.2f}"
        om_s = f"{r['Om'][0]:.4f} ± {r['Om'][1]:.4f}"
        s8_s = f"{r['S8'][0]:.4f} ± {r['S8'][1]:.4f}"
        w0_s = f"{r['w0_eff'][0]:+.3f} ± {r['w0_eff'][1]:.3f}"
        zx_s = f"{r['z_cross'][0]:.3f}±{r['z_cross'][1]:.3f}" if math.isfinite(r["z_cross"][0]) else "   none    "
        va = r["vcdm_audit"]
        va_s = f"{va['dD0_pct']:+.4f}% OK" if (va["stable"] and math.isfinite(va["dD0_pct"])) else "UNSTABLE!"
        lines.append(
            f"  {r['label']:21s} | {h_s:>13s} | {om_s:>15s} | {s8_s:>15s} | {r['shoes_sig']:5.2f}σ | {w0_s:>13s} | {zx_s:>11s} | {va_s:>12s}"
        )

    lines.append("\n3. EXTERNAL WEAK-LENSING S_8 PENALTY BUDGET (ADDED ON TOP OF BASE Δχ², COMBINED σ_obs ⊕ σ_mod)")
    lines.append("-" * 124)
    wl_refs = [("DES Y6 (0.789±0.012)", 0.789, 0.012), ("DES+KiDS (0.790±0.015)", 0.790, 0.015), ("KiDS-Leg (0.815±0.018)", 0.815, 0.018)]
    lines.append(f"  {'Model':21s} | {'Base Δχ²':>9s} | {'+DES Y6 (net)':>15s} | {'+DES+KiDS (net)':>16s} | {'+KiDS-Leg (net)':>16s}")
    lines.append("  " + "-" * 88)
    for r in ordered:
        dc0 = r["best_chi2"] - ref["best_chi2"]
        cols_wl = []
        for _, s8o, er in wl_refs:
            tl = (ref["S8"][0] - s8o) / math.hypot(ref["S8"][1], er)
            tm = (r["S8"][0] - s8o) / math.hypot(r["S8"][1], er)
            dwl = tm * tm - tl * tl
            cols_wl.append(f"{dc0 + dwl:+6.2f} ({dwl:+5.2f})")
        lines.append(f"  {r['label']:21s} | {dc0:+9.2f} | {cols_wl[0]:>15s} | {cols_wl[1]:>16s} | {cols_wl[2]:>16s}")

    lines.append("\n4. PER-CHANNEL BEST-FIT χ² BREAKDOWN (Δ = MODEL − ΛCDM)")
    lines.append("-" * 124)
    all_chs = sorted(ref["best_channels"].keys())
    if all_chs:
        hdr_ch = f"  {'Likelihood channel':42s} | {'ΛCDM':>9s}" + "".join(f" | {r['short']:>8s}" for r in ordered if r["mode"] != ref["mode"])
        lines.append(hdr_ch)
        lines.append("  " + "-" * (len(hdr_ch) - 2))
        for ch_k in all_chs:
            base_v = ref["best_channels"].get(ch_k, float("nan"))
            row_s = f"  {ch_k:42s} | {base_v:9.2f}"
            for r in ordered:
                if r["mode"] == ref["mode"]:
                    continue
                dv = r["best_channels"].get(ch_k, float("nan")) - base_v
                row_s += f" | {dv:+8.2f}"
            lines.append(row_s)

    if "vcdm_m2" in summaries and math.isfinite(summaries["vcdm_m2"]["V_star_182"][0]):
        vm, vs = summaries["vcdm_m2"]["V_star_182"]
        lines.append(f"\n  VCDM-M2 constant: V_* = ({vm:.3f} ± {vs:.3f}) × 10^182 l_P^3  [V_buf = {(8*math.pi/3)*vm/10:.3f} × 10^183 l_P^3]")
    lines.append("=" * 124)

    rep_txt = "\n".join(lines) + "\n"
    rep_path = os.path.join(out_dir, f"benchmark_report_{tag}.txt")
    with open(rep_path, "w", encoding="utf-8") as f:
        f.write(rep_txt)
    print(rep_txt)
    print(f"[OK] Full report saved: {rep_path}")

    # --- 6-PANEL PUBLICATION DASHBOARD ---
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.sans-serif"] = ["DejaVu Sans"]
    plt.rcParams["mathtext.fontset"] = "dejavusans"
    plt.rcParams["axes.edgecolor"] = "#333333"
    plt.rcParams["axes.linewidth"] = 0.85

    fig, axes = plt.subplots(2, 3, figsize=(19.0, 11.4), dpi=200)
    fig.patch.set_facecolor("#FAF9F6")

    # Select up to 6 key models for 2D contours; show all 9 in selection panels
    priority_plot = [m for m in ("lcdm", "vcdm_m2", "sr_vcdm", "mirage", "cpl", "holoeos", "ba", "pede", "wcdm") if m in summaries]
    contour_models = priority_plot[:6]

    # Panel 1: 68% 2D contours H0 vs Omega_m + SH0ES
    ax = axes[0, 0]
    ax.set_facecolor("#FAF9F6")
    ax.axvspan(73.04 - 1.04, 73.04 + 1.04, color="#E74C3C", alpha=0.16, label="SH0ES (73.04±1.04)")
    for m in contour_models:
        r = summaries[m]
        st = MODEL_CATALOG[m]
        _plot_2d_contour_68(ax, r["H0_chain"], r["Om_chain"], r["w_chain"], st["color"], st["ls"],
                            rf"{r['short']}: $H_0={r['H0'][0]:.2f}\pm{r['H0'][1]:.2f}$", lw=2.3 if m == "vcdm_m2" else 1.7)
    ax.set_xlabel(r"$H_0\;[\mathrm{km\,s^{-1}\,Mpc^{-1}}]$", fontsize=9.6)
    ax.set_ylabel(r"$\Omega_m$", fontsize=9.4)
    ax.set_title(r"1. 68% 2D Posterior: $H_0$ vs $\Omega_m$", fontsize=10.4, fontweight="bold")
    ax.legend(fontsize=7.3, loc="upper right", framealpha=0.94)
    ax.grid(True, ls="--", alpha=0.28)

    # Panel 2: 68% 2D contours Omega_m vs S8 + WL bands
    ax = axes[0, 1]
    ax.set_facecolor("#FAF9F6")
    ax.axhspan(0.789 - 0.012, 0.789 + 0.012, color="#E74C3C", alpha=0.14, label="DES Y6 2026 (0.789±0.012)")
    ax.axhspan(0.815 - 0.018, 0.815 + 0.018, color="#16A085", alpha=0.11, label="KiDS-Legacy (0.815±0.018)")
    for m in contour_models:
        r = summaries[m]
        st = MODEL_CATALOG[m]
        _plot_2d_contour_68(ax, r["Om_chain"], r["S8_chain"], r["w_chain"], st["color"], st["ls"],
                            rf"{r['short']}: $S_8={r['S8'][0]:.3f}\pm{r['S8'][1]:.3f}$", lw=2.3 if m == "vcdm_m2" else 1.7)
    ax.set_xlabel(r"$\Omega_m$", fontsize=9.4)
    ax.set_ylabel(r"$S_8 = \sigma_8 \sqrt{\Omega_m / 0.3}$", fontsize=9.4)
    ax.set_title(r"2. 68% 2D Posterior: $\Omega_m$ vs $S_8$", fontsize=10.4, fontweight="bold")
    ax.legend(fontsize=7.1, loc="lower right", framealpha=0.94)
    ax.grid(True, ls="--", alpha=0.28)

    # Panel 3: Reconstructed w_DE(z)
    ax = axes[0, 2]
    ax.set_facecolor("#FAF9F6")
    ax.axhline(-1.0, color="#222222", lw=1.4, ls="--", label=r"$\Lambda$CDM ($w \equiv -1$)")
    for m in contour_models:
        if m == "lcdm":
            continue
        r = summaries[m]
        st = MODEL_CATALOG[m]
        lw = 2.8 if m == "vcdm_m2" else 1.9
        ax.plot(r["z_grid"], r["w_med"], color=st["color"], ls=st["ls"], lw=lw, label=rf"{r['short']} ($w_0={r['w0_eff'][0]:+.2f}$)")
        if m in ("vcdm_m2", "sr_vcdm", "cpl"):
            ax.fill_between(r["z_grid"], r["w_lo"], r["w_hi"], color=st["color"], alpha=0.14)
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(-1.65, -0.45)
    ax.set_xlabel(r"Redshift $z$", fontsize=9.6)
    ax.set_ylabel(r"$w_{\mathrm{DE}}(z)$", fontsize=9.4)
    ax.set_title(r"3. Equation of State $w_{\mathrm{DE}}(z)$ and Phantom Crossing", fontsize=10.4, fontweight="bold")
    ax.legend(fontsize=7.4, loc="lower left", framealpha=0.94)
    ax.grid(True, ls="--", alpha=0.28)

    # Panel 4: Reconstructed rho_DE(z)/rho_DE(0)
    ax = axes[1, 0]
    ax.set_facecolor("#FAF9F6")
    ax.axhline(1.0, color="#222222", lw=1.4, ls="--", label=r"$\Lambda$CDM (const)")
    for m in contour_models:
        if m == "lcdm":
            continue
        r = summaries[m]
        st = MODEL_CATALOG[m]
        lw = 2.8 if m == "vcdm_m2" else 1.9
        ax.plot(r["z_grid"], r["u_med"], color=st["color"], ls=st["ls"], lw=lw, label=r["short"])
        if m in ("vcdm_m2", "sr_vcdm", "cpl"):
            ax.fill_between(r["z_grid"], r["u_lo"], r["u_hi"], color=st["color"], alpha=0.14)
    ax.set_xlim(0.0, 2.5)
    ax.set_ylim(0.25, 1.35)
    ax.set_xlabel(r"Redshift $z$", fontsize=9.6)
    ax.set_ylabel(r"$\rho_{\mathrm{DE}}(z) / \rho_{\mathrm{DE}}(0)$", fontsize=9.4)
    ax.set_title(r"4. Dark Energy Density Evolution $\rho_{\mathrm{DE}}(z)/\rho_{\mathrm{DE}}(0)$", fontsize=10.4, fontweight="bold")
    ax.legend(fontsize=7.6, loc="lower left", framealpha=0.94)
    ax.grid(True, ls="--", alpha=0.28)

    # Panel 5: Model Selection Comparison (Delta AIC, BIC, DIC, -2 ln B; lower = better)
    ax = axes[1, 1]
    ax.set_facecolor("#FAF9F6")
    non_ref = [r for r in ordered if r["mode"] != ref["mode"]]
    y_idx = np.arange(len(non_ref))
    bh = 0.21
    v_aic = [(r["best_chi2"] - ref["best_chi2"]) + 2.0 * (r["dk"] - ref["dk"]) for r in non_ref]
    v_bic = [(r["best_chi2"] - ref["best_chi2"]) + (r["dk"] - ref["dk"]) * ln_n for r in non_ref]
    v_dic = [r["dic"] - ref["dic"] for r in non_ref]
    v_ev2 = [-2.0 * (r["lnZ_tgris"] - ref["lnZ_tgris"]) if math.isfinite(r["lnZ_tgris"]) else 0.0 for r in non_ref]

    ax.axvline(0.0, color="#222222", lw=1.3, ls="--")
    ax.barh(y_idx - 1.5 * bh, v_aic, height=bh * 0.92, color="#2980B9", edgecolor="#222", lw=0.4, label=r"$\Delta\mathrm{AIC}$")
    ax.barh(y_idx - 0.5 * bh, v_bic, height=bh * 0.92, color="#8E44AD", edgecolor="#222", lw=0.4, label=r"$\Delta\mathrm{BIC}$")
    ax.barh(y_idx + 0.5 * bh, v_dic, height=bh * 0.92, color="#16A085", edgecolor="#222", lw=0.4, label=r"$\Delta\mathrm{DIC}$")
    ax.barh(y_idx + 1.5 * bh, v_ev2, height=bh * 0.92, color="#D35400", edgecolor="#222", lw=0.5, label=r"$-2\ln B$ (TG-RIS)")
    all_p5 = v_aic + v_bic + v_dic + v_ev2
    if max(all_p5) > 22.0:
        x_lo = min(min(all_p5) * 1.15, -14.5)
        x_hi = 18.0
        ax.set_xlim(x_lo, x_hi)
        for i_row, (va_r, vb_r, vd_r, ve_r) in enumerate(zip(v_aic, v_bic, v_dic, v_ev2)):
            m_row = max(va_r, vb_r, vd_r, ve_r)
            if m_row > x_hi:
                ax.text(x_hi - 0.4, i_row, f"off-scale: +{m_row:.1f} →", ha="right", va="center",
                        fontsize=7.3, fontweight="bold", color="#FFFFFF",
                        bbox=dict(boxstyle="round,pad=0.18", fc="#222222", alpha=0.82, ec="none"))
    ax.set_yticks(y_idx)
    ax.set_yticklabels([f"{r['short']} ($\\Delta k={r['dk']}$)" for r in non_ref], fontsize=8.0, fontweight="bold")
    ax.set_ylim(len(non_ref) + 0.55, -0.60)
    ax.set_xlabel(r"Relative criterion vs $\Lambda$CDM (negative = favored over $\Lambda$CDM)", fontsize=9.1)
    ax.set_title(r"5. Model Selection: $\Delta\mathrm{AIC}$, $\Delta\mathrm{BIC}$, $\Delta\mathrm{DIC}$, $-2\ln B$", fontsize=10.4, fontweight="bold")
    ax.legend(fontsize=7.2, loc="lower center", ncol=4, columnspacing=0.85, handlelength=1.4, framealpha=0.96)
    ax.grid(axis="x", ls="--", alpha=0.30)

    # Panel 6: Normalized Bayesian model probabilities P(M_i | D) (%)
    ax = axes[1, 2]
    ax.set_facecolor("#FAF9F6")
    y_all = np.arange(len(ordered))
    p_pct = [100.0 * p if math.isfinite(p) else 0.0 for p in probs]
    bar_cols = [MODEL_CATALOG[r["mode"]]["color"] for r in ordered]
    ax.barh(y_all, p_pct, height=0.62, color=bar_cols, edgecolor="#111", lw=0.6)
    for i, pv in enumerate(p_pct):
        ax.text(pv + 1.0, i, f"{pv:.1f}%", va="center", fontsize=8.1, fontweight="bold")
    ax.set_yticks(y_all)
    ax.set_yticklabels([f"{r['short']} ($\\Delta k={r['dk']}$)" for r in ordered], fontsize=8.0)
    ax.invert_yaxis()
    ax.set_xlim(0.0, max(max(p_pct) * 1.22, 10.0))
    ax.set_xlabel(r"Posterior model probability $P(M_i \mid D)$ (%)", fontsize=9.4)
    ax.set_title(r"6. Bayesian Model Weights $P(M_i \mid D)$ (TG-RIS)", fontsize=10.4, fontweight="bold")
    ax.grid(axis="x", ls="--", alpha=0.30)

    fig.suptitle(
        rf"9-Model Cosmological Benchmark ({tag}): VCDM-M2 vs 2025-2026 Rivals ($\Delta\mathrm{{AIC}}$, $\Delta\mathrm{{BIC}}$, $\Delta\mathrm{{DIC}}$ & TG-RIS Evidence)",
        fontsize=12.4, fontweight="bold", y=0.985
    )
    plt.tight_layout(rect=[0, 0, 1, 0.955])
    png_path = os.path.join(out_dir, f"benchmark_dashboard_{tag}.png")
    plt.savefig(png_path, dpi=200)
    plt.close(fig)
    print(f"[OK] 6-panel dashboard saved: {png_path}")
    return rep_path, png_path


# =============================================================================
# 9. COBAYA INSTALL, CHECK, MINIMIZE AND MCMC
# =============================================================================
def run_cobaya_install(cmb_mode, sn_mode, packages_path):
    from cobaya.install import install
    info = build_cobaya_info("lcdm", cmb_mode=cmb_mode, sn_mode=sn_mode, packages_path=packages_path)
    # Skip theory:camb installation (use pre-installed pip wheel)
    install_info = {"likelihood": info["likelihood"]}
    print(f"=== INSTALLING COBAYA LIKELIHOODS ({cmb_mode} + {sn_mode}) into {packages_path} ===")
    install(install_info, path=os.path.abspath(packages_path), skip_global=False)
    print("[OK] Likelihood installation complete.")


def _reference_point_dict(model):
    """
    Extracts a parameter reference dictionary from Cobaya model.prior.reference(...) (handles dict and ndarray).
    """
    ref_val = model.prior.reference(max_tries=20, warn_if_no_ref=False)
    if isinstance(ref_val, dict):
        return {k: float(v) for k, v in ref_val.items()}
    p_names = getattr(model.prior, "params", None)
    if p_names is None:
        p_names = list(model.parameterization.sampled_params().keys())
    else:
        p_names = list(p_names)
    arr = np.asarray(ref_val, dtype=float).ravel()
    if len(p_names) != arr.size:
        raise ValueError(f"Parameter count mismatch: {len(p_names)} vs reference size {arr.size}.")
    return {k: float(v) for k, v in zip(p_names, arr)}


def _fix_nominal_nuisances_for_check(pt_dict):
    """
    Deterministically sets calibration nuisances to 1.0 for clean single-point comparison (--check).
    """
    out = dict(pt_dict)
    cal_exact = {"A_planck", "A_act", "P_act", "calTE", "calEE", "A_pol"}
    for k in list(out.keys()):
        kl = k.lower()
        if k in cal_exact or kl.startswith(("cal", "tcal", "ecal", "a_act", "p_act", "a_planck")):
            out[k] = 1.0
    return out


def run_cobaya_check(models, cmb_mode, sn_mode, packages_path):
    from cobaya.model import get_model
    print(f"=== SINGLE-POINT CHECK [v1.9.1-en] ({cmb_mode} + {sn_mode}) FOR {len(models)} MODELS ===")
    base_pt = {"logA": 3.045, "ns": 0.966, "H0": 67.5, "ombh2": 0.02228, "omch2": 0.1185, "tau": 0.058}
    printed_nuis = False
    for mode in models:
        t1 = time.time()
        info = build_cobaya_info(mode, cmb_mode=cmb_mode, sn_mode=sn_mode, packages_path=packages_path)
        model = get_model(info)
        pt = _fix_nominal_nuisances_for_check(_reference_point_dict(model))
        for k, v in base_pt.items():
            if k in pt:
                pt[k] = v
        for pname, pspec in MODEL_CATALOG[mode]["de_params"].items():
            if pname in pt:
                pt[pname] = pspec["ref"]["loc"]
        if not printed_nuis:
            nuis_only = {k: round(v, 5) for k, v in pt.items() if k not in base_pt and k not in MODEL_CATALOG[mode]["de_params"]}
            print(f"  [CHECK-POINT] Fixed nuisance parameters: {nuis_only}")
            try:
                p_info = model.info().get("params", {})
                for np_k in nuis_only:
                    if np_k in p_info:
                        print(f"    prior/ref[{np_k}]: {p_info[np_k]}")
            except Exception:
                pass
            printed_nuis = True
        loglikes, derived = model.loglikes(pt, return_derived=True)
        tot_chi2 = float(-2.0 * np.sum(loglikes))
        ch_str = ", ".join(f"{nm}={-2.0*val:.2f}" for nm, val in zip(model.likelihood, loglikes))
        print(f"  [{mode:8s}] ({time.time()-t1:5.1f} s) | TOT chi2 = {tot_chi2:9.2f} | {ch_str}")
        del model
        gc.collect()


def run_cobaya_minimize(models, cmb_mode, sn_mode, packages_path, chains_dir, reset=False):
    from cobaya.run import run as cobaya_run
    tag = f"{cmb_mode}_{sn_mode}"
    os.makedirs(chains_dir, exist_ok=True)
    print(f"=== MINIMIZE [v1.9.1-en] (Py-BOBYQA) ON RAW DATA ({tag}) ===")
    for mode in models:
        prefix = os.path.join(chains_dir, f"min_{mode}_{tag}")
        if not reset and os.path.isfile(f"{prefix}.minimum.txt"):
            rec = load_min_record(chains_dir, mode, tag)
            if rec and "chi2" in rec:
                print(f"  [SKIP MIN {mode.upper()}] existing minimum chi2={rec['chi2']:.3f}")
                continue
        info = build_cobaya_info(mode, cmb_mode=cmb_mode, sn_mode=sn_mode, packages_path=packages_path)
        dk = MODEL_CATALOG[mode]["dk"]
        max_ev = (5000 if dk == 2 else 4200) if cmb_mode == "hillipop" else (3200 if dk == 2 else 2500)
        n_runs = 2 if cmb_mode == "hillipop" else 3
        info["output"] = prefix
        info["force"] = True
        info["sampler"] = {
            "minimize": {
                "method": "bobyqa",
                "ignore_prior": False,
                "best_of": n_runs,
                "max_evals": max_ev,
                "override_bobyqa": {"rhoend": 1e-4},
            }
        }
        t1 = time.time()
        print(f"\n--- Start MINIMIZE: {mode.upper()} (dk={dk}, best_of={n_runs}, max_evals={max_ev}) ---")
        try:
            cobaya_run(info)
            rec = load_min_record(chains_dir, mode, tag)
            if rec:
                print(f"[DONE MIN {mode.upper()}] in {(time.time()-t1)/60.0:.1f} min | chi2={rec.get('chi2', float('nan')):.3f}")
        except Exception as exc:
            print(f"  [WARN] MINIMIZE failed for {mode.upper()}: {exc}")
        gc.collect()


def run_cobaya_mcmc(models, cmb_mode, sn_mode, packages_path, chains_dir, out_dir, r_stop=0.04, max_samples=12000, reset=False):
    from cobaya.run import run as cobaya_run
    tag = f"{cmb_mode}_{sn_mode}"
    os.makedirs(chains_dir, exist_ok=True)
    summaries = {}
    print(f"=== FULL BAYESIAN MCMC [v1.9.1-en] ({tag}, r_stop={r_stop}, max_samples={max_samples}) ===")
    for mode in models:
        prefix = os.path.join(chains_dir, f"mcmc_{mode}_{tag}")
        min_rec = load_min_record(chains_dir, mode, tag)

        # Skip models whose existing MCMC chains have already converged
        if not reset:
            ch_ex = load_cobaya_chain(prefix, burn_frac=0.30)
            if ch_ex is not None:
                cosmo_cols = ["logA", "ns", "H0", "ombh2", "omch2", "tau"] + list(MODEL_CATALOG[mode]["de_params"].keys())
                rm1, neff = compute_chain_diagnostics(ch_ex, cosmo_cols)
                if math.isfinite(rm1) and rm1 <= r_stop and neff >= 400:
                    print(f"  [SKIP MCMC {mode.upper()}] already converged: R-1={rm1:.4f} <= {r_stop}, N_eff={int(neff)}")
                    summaries[mode] = summarize_model_chain(mode, ch_ex, min_rec=min_rec, cmb_mode=cmb_mode)
                    continue

        info = build_cobaya_info(mode, cmb_mode=cmb_mode, sn_mode=sn_mode, packages_path=packages_path)
        info["output"] = prefix
        info["resume"] = not reset
        info["force"] = reset
        info["sampler"] = {
            "mcmc": {
                "drag": True,
                "oversample_power": 0.4,
                "proposal_scale": 1.9,
                "covmat": "auto",
                "Rminus1_stop": float(r_stop),
                "Rminus1_cl_stop": 0.15,
                "max_samples": int(max_samples),
                "learn_proposal": True,
                "learn_every": "40d",
                "output_every": "60s",
            }
        }
        t1 = time.time()
        print(f"\n--- Start MCMC: {mode.upper()} (dk={MODEL_CATALOG[mode]['dk']}, output={prefix}) ---")
        try:
            cobaya_run(info)
            print(f"[DONE MCMC {mode.upper()}] finished in {(time.time()-t1)/60.0:.1f} min.")
        except KeyboardInterrupt:
            print(f"\n[PAUSE] Interrupted on {mode.upper()}. Building report from completed chains...")
            ch_now = load_cobaya_chain(prefix, burn_frac=0.30)
            if ch_now is not None:
                summaries[mode] = summarize_model_chain(mode, ch_now, min_rec=min_rec, cmb_mode=cmb_mode)
            break
        except Exception as exc:
            print(f"  [WARN] MCMC failed for {mode.upper()}: {exc}")
            gc.collect()
            continue

        ch_done = load_cobaya_chain(prefix, burn_frac=0.30)
        if ch_done is not None:
            summaries[mode] = summarize_model_chain(mode, ch_done, min_rec=min_rec, cmb_mode=cmb_mode)
            # Update report after each completed model
            generate_benchmark_report_and_plots(tag, cmb_mode, sn_mode, summaries, out_dir=out_dir)
        gc.collect()

    if summaries:
        generate_benchmark_report_and_plots(tag, cmb_mode, sn_mode, summaries, out_dir=out_dir)


# =============================================================================
# 10. BUILT-IN SELF-TESTS (--selftest, runs without Cobaya/CAMB)
# =============================================================================
def run_selftest():
    print("=== SELF-TEST: run_vcdm_m2_full_benchmark_en.py ===")

    # 1. Negative validation tests
    bad = [
        lambda: trapezoid_integral([1.0], [0.0]),
        lambda: trapezoid_integral([1.0, float("nan")], [0.0, 1.0]),
        lambda: trapezoid_integral("bad", [0.0, 1.0]),
        lambda: solve_dark_energy_w_of_a("unknown", 67.2, 0.022, 0.118),
        lambda: solve_dark_energy_w_of_a("vcdm_m2", True, 0.022, 0.118),
        lambda: solve_dark_energy_w_of_a("vcdm_m2", 15.0, 0.022, 0.118),
        lambda: compute_tg_ris_and_laplace_evidence(np.zeros((10, 4)), np.ones(10), np.ones(10)),
        lambda: exact_massive_nu_rho_and_3rp([-0.1, 1.0], 0.000644),
    ]
    for k, fn in enumerate(bad, 1):
        try:
            fn()
            raise AssertionError(f"Negative test #{k} did not raise!")
        except (TypeError, ValueError):
            pass
    print("[PASS] All 8 negative validation tests passed.")

    # 2. NumPy 2.x compatibility check
    with open(__file__, "r", encoding="utf-8") as f_self:
        code_body = f_self.read()
    for banned in ("np." + "trapz(", "integrate." + "trapz(", "np." + "in1d(", "np." + "row_stack(", "np." + "product(", 'extra_args["lens_' + 'margin"]'):
        assert banned not in code_body, f"Deprecated NumPy 2.x API found: {banned}"
    xs = np.linspace(0.0, 1.0, 501)
    assert abs(trapezoid_integral(xs ** 3, xs) - 0.25) < 1e-5
    print("[PASS] NumPy 2.x compatibility check passed (0 deprecated APIs, trapezoid_integral < 1e-5).")

    # 3. Exact massive-neutrino Fermi-Dirac limits
    a_test = np.array([1e-5, 1e-3, 1.0])
    a_orig = a_test.copy()
    r_nu, rp3_nu = exact_massive_nu_rho_and_3rp(a_test, 0.000644, m_nu_ev=0.06)
    assert np.array_equal(a_test, a_orig), "a_grid was mutated!"
    assert abs(r_nu[-1] - 0.000644) < 1e-12
    assert abs((rp3_nu[0] / r_nu[0]) - 4.0) < 1e-3, f"UV neutrino limit != 4: {rp3_nu[0]/r_nu[0]}"
    assert abs((rp3_nu[-1] / r_nu[-1]) - 3.0) < 1e-2, f"IR neutrino limit != 3: {rp3_nu[-1]/r_nu[-1]}"
    print("[PASS] Massive-neutrino Fermi-Dirac integral (limits 4.000 and 3.00) passed.")

    # 4. All 9 dark-energy solvers and VCDM vs PPF audit
    test_pars = {
        "lcdm": (None, None), "vcdm_m2": (None, None), "pede": (None, None),
        "wcdm": (-0.98, None), "sr_vcdm": (-0.80, None), "mirage": (-0.88, None),
        "cpl": (-0.75, -0.85), "ba": (-0.78, -0.45), "holoeos": (-0.84, 0.45),
    }
    for md, (wv, wav) in test_pars.items():
        bg = solve_dark_energy_w_of_a(md, 67.21, 0.02225, 0.11873, 0.000644, w=wv, wa=wav, n_pts=241)
        assert bg is not None and abs(bg["u"][-1] - 1.0) < 1e-9 and abs(bg["E"][-1] - 1.0) < 1e-9
        va = audit_vcdm_vs_ppf_for_model(bg, k_hmpc=0.10)
        assert va["stable"] and abs(va["dD0_pct"]) < 0.05, f"Unstable audit for {md}: {va}"
    print("[PASS] All 9 dark-energy solvers + VCDM vs PPF perturbation audit passed.")

    # 5. TG-RIS Bayesian Evidence on 10D correlated Gaussian and truncated prior
    rng = np.random.default_rng(42)
    d = 10
    A = rng.normal(size=(d, d))
    C = A @ A.T + 0.5 * np.eye(d)
    _, ldC = np.linalg.slogdet(C)
    C_inv = np.linalg.inv(C)
    X = rng.multivariate_normal(np.zeros(d), C, size=6000)
    w = rng.integers(1, 4, size=6000).astype(float)
    lp_max = -5300.0
    mlp = -(lp_max - 0.5 * np.einsum("ij,jk,ik->i", X, C_inv, X))
    lnZ_ex = lp_max + 0.5 * d * math.log(2.0 * math.pi) + 0.5 * ldC
    ev1 = compute_tg_ris_and_laplace_evidence(X, w, mlp)
    assert abs(ev1["lnZ_tgris"] - lnZ_ex) < 0.12, f"TG-RIS 10D error: {ev1['lnZ_tgris'] - lnZ_ex}"

    # Prior truncation x0 >= 0 (exact shift -ln 2 = -0.6931)
    X2 = rng.normal(size=(16000, 6))
    X2 = X2[X2[:, 0] >= 0.0]
    w2 = np.ones(X2.shape[0])
    mlp2 = -(lp_max - 0.5 * np.sum(X2 ** 2, axis=1))
    lnZ_ex2 = lp_max + 3.0 * math.log(2.0 * math.pi) - math.log(2.0)
    bnds2 = [(0.0, None)] + [(None, None)] * 5
    ev2 = compute_tg_ris_and_laplace_evidence(X2, w2, mlp2, bounds=bnds2)
    assert abs(ev2["lnZ_tgris"] - lnZ_ex2) < 0.08, f"TG-RIS prior-boundary error: {ev2['lnZ_tgris'] - lnZ_ex2}"
    print(f"[PASS] TG-RIS Evidence (10D err={ev1['lnZ_tgris']-lnZ_ex:+.3f}, boundary err={ev2['lnZ_tgris']-lnZ_ex2:+.3f}) passed.")

    # 6. End-to-end 9-model mock report + 6-panel dashboard test
    mock_specs = [
        ("lcdm",    10623.3, 68.21, 0.3021, 0.8076, None,  None),
        ("vcdm_m2", 10615.0, 67.17, 0.3142, 0.8081, None,  None),
        ("pede",    10648.5, 72.10, 0.2710, 0.8220, None,  None),
        ("wcdm",    10623.0, 68.40, 0.3005, 0.8080, -1.01, None),
        ("sr_vcdm", 10614.1, 66.85, 0.3180, 0.8070, -0.80, None),
        ("mirage",  10618.2, 67.95, 0.3055, 0.8075, -0.89, None),
        ("cpl",     10613.4, 65.40, 0.3320, 0.7940, -0.60, -1.15),
        ("ba",      10613.1, 65.60, 0.3300, 0.7950, -0.66, -0.52),
        ("holoeos", 10614.4, 66.95, 0.3165, 0.8065, -0.83,  0.44),
    ]
    mock_sums = {}
    for md, c2_0, h0_0, om_0, s8_0, w_0, wa_0 in mock_specs:
        n_m = 2400
        cols = ["weight", "minuslogpost", "logA", "ns", "H0", "ombh2", "omch2", "tau"]
        if md in ("wcdm", "sr_vcdm", "mirage", "cpl", "ba", "holoeos"):
            cols.append("w")
        if md in ("cpl", "ba", "holoeos"):
            cols.append("wa")
        cols += ["omegam", "sigma8", "chi2", "chi2__bao.desi_dr2", "chi2__planck_NPIPE_highl_CamSpec.TTTEEE"]
        arr = np.zeros((n_m, len(cols)), dtype=float)
        ci = {c: i for i, c in enumerate(cols)}
        arr[:, ci["weight"]] = rng.integers(1, 4, size=n_m)
        z_lat = rng.normal(size=(n_m, 6 + MODEL_CATALOG[md]["dk"]))
        arr[:, ci["logA"]] = 3.045 + 0.012 * z_lat[:, 0]
        arr[:, ci["ns"]] = 0.966 + 0.0035 * z_lat[:, 1]
        arr[:, ci["H0"]] = h0_0 + 0.25 * z_lat[:, 2]
        arr[:, ci["ombh2"]] = 0.02225 + 0.00012 * z_lat[:, 3]
        arr[:, ci["omch2"]] = 0.1187 + 0.0006 * z_lat[:, 4]
        arr[:, ci["tau"]] = 0.058 + 0.005 * z_lat[:, 5]
        prior_pen = 0.0
        if "w" in ci:
            sw = 0.06 if MODEL_CATALOG[md]["dk"] == 2 else 0.04
            arr[:, ci["w"]] = np.clip(w_0 + sw * z_lat[:, 6], MODEL_CATALOG[md]["de_params"]["w"]["prior"]["min"] + 0.01,
                                      MODEL_CATALOG[md]["de_params"]["w"]["prior"]["max"] - 0.01)
            pr = MODEL_CATALOG[md]["de_params"]["w"]["prior"]
            prior_pen += math.log(pr["max"] - pr["min"])
        if "wa" in ci:
            swa = 0.20 if md != "ba" else 0.12
            arr[:, ci["wa"]] = np.clip(wa_0 + swa * z_lat[:, 7], MODEL_CATALOG[md]["de_params"]["wa"]["prior"]["min"] + 0.01,
                                       MODEL_CATALOG[md]["de_params"]["wa"]["prior"]["max"] - 0.01)
            pr = MODEL_CATALOG[md]["de_params"]["wa"]["prior"]
            prior_pen += math.log(pr["max"] - pr["min"])
        arr[:, ci["omegam"]] = om_0 - 0.0032 * z_lat[:, 2] + 0.0012 * z_lat[:, 4]
        arr[:, ci["sigma8"]] = s8_0 + 0.0048 * z_lat[:, 0]
        chi2_v = c2_0 + np.sum(z_lat ** 2, axis=1)
        arr[:, ci["chi2"]] = chi2_v
        arr[:, ci["minuslogpost"]] = 0.5 * chi2_v + 5.08 + prior_pen
        arr[:, ci["chi2__bao.desi_dr2"]] = 12.4 + (c2_0 - 10623.3) * 0.5
        arr[:, ci["chi2__planck_NPIPE_highl_CamSpec.TTTEEE"]] = 10545.9 + (c2_0 - 10623.3) * 0.5
        ch_m = {"headers": cols, "col_idx": ci, "data": arr, "n_files": 1}
        mock_sums[md] = summarize_model_chain(md, ch_m, cmb_mode="camspec")

    rep_m, png_m = generate_benchmark_report_and_plots("MOCK_9MODELS_PREVIEW", "camspec", "none", mock_sums, out_dir="_selftest_bench")
    assert os.path.isfile(rep_m) and os.path.isfile(png_m)
    # 7. Cobaya 3.6.x _reference_point_dict compatibility test
    class _MockPriorArr:
        params = ["logA", "H0", "A_planck"]
        def reference(self, **kw):
            return np.array([3.045, 67.5, 1.000], dtype=float)
    class _MockModelArr:
        prior = _MockPriorArr()
    pt_arr = _reference_point_dict(_MockModelArr())
    assert pt_arr == {"logA": 3.045, "H0": 67.5, "A_planck": 1.0}, f"_reference_point_dict(ndarray) failed: {pt_arr}"

    class _MockPriorDict:
        def reference(self, **kw):
            return {"logA": 3.045, "H0": 67.5}
    class _MockModelDict:
        prior = _MockPriorDict()
    assert _reference_point_dict(_MockModelDict()) == {"logA": 3.045, "H0": 67.5}
    # 8. candl internal tau-prior filter test
    class _MockPriorObj:
        def __init__(self, names):
            self.par_names = names
    p_kept, p_drop = _filter_candl_priors_no_tau([_MockPriorObj(["tau"]), _MockPriorObj(["Tcal_ext", "Ecal_ext"])])
    assert len(p_kept) == 1 and p_kept[0].par_names == ["Tcal_ext", "Ecal_ext"] and p_drop == ["tau"]
    # 9. _JnpCompatProxy strict mock-JAX test
    class _StrictMockJaxNumpy:
        __name__ = "jax.numpy"
        @staticmethod
        def asarray(x):
            return np.asarray(x, dtype=float)
        @staticmethod
        def _reject_list(fn_name, x):
            if isinstance(x, (list, tuple)):
                raise TypeError(f"{fn_name} requires ndarray or scalar, got {type(x)}")
        def atleast_1d(self, *arys):
            for a in arys:
                self._reject_list("atleast_1d", a)
            return np.atleast_1d(*arys)
        def dot(self, a, b):
            self._reject_list("dot", a); self._reject_list("dot", b)
            return np.dot(a, b)
        def sum(self, a, axis=None):
            self._reject_list("sum", a)
            return np.sum(a, axis=axis)

    proxy = _JnpCompatProxy(_StrictMockJaxNumpy())
    v1 = proxy.atleast_1d([1.0, 2.0])
    assert isinstance(v1, np.ndarray) and np.allclose(v1, [1.0, 2.0])
    assert abs(float(proxy.dot([1.0, 2.0], [3.0, 4.0])) - 11.0) < 1e-12
    assert abs(float(proxy.sum([[1.0, 2.0], [3.0, 4.0]], axis=(0, 1))) - 10.0) < 1e-12
    # 10. Deterministic nuisance calibration check
    pt_raw = {"H0": 67.5, "A_act": 0.87, "P_act": 1.14, "A_planck": 0.99, "Tcal_ext": 1.03, "amp_143": 17.5}
    pt_fix = _fix_nominal_nuisances_for_check(pt_raw)
    assert pt_raw["A_act"] == 0.87, "Input dictionary was mutated!"
    assert pt_fix["A_act"] == 1.0 and pt_fix["P_act"] == 1.0 and pt_fix["A_planck"] == 1.0 and pt_fix["Tcal_ext"] == 1.0
    assert pt_fix["amp_143"] == 17.5 and pt_fix["H0"] == 67.5
    # 11. Official ACT DR6 A_act prior and P_act ref test
    info_pact = build_cobaya_info("lcdm", cmb_mode="pact", sn_mode="none", packages_path="./packages")
    assert info_pact["params"]["A_act"]["prior"] == {"dist": "norm", "loc": 1.0, "scale": 0.003}
    assert info_pact["params"]["A_act"]["ref"]["scale"] == 0.003
    assert info_pact["params"]["P_act"]["ref"]["scale"] == 0.01
    print("[PASS] End-to-end 9-model mock + Cobaya 3.6.x, tau-prior, _JnpCompatProxy, and ACT DR6 tests passed!")


# =============================================================================
# 11. CLI ENTRY POINT
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="Full 9-model cosmological benchmark: VCDM-M2 vs 2025-2026 rivals (Cobaya + CAMB)")
    parser.add_argument("--cmb", choices=["camspec", "hillipop", "plik_lite", "pact", "pactspt"], default="camspec", help="CMB dataset preset: camspec, hillipop, plik_lite, pact (P-ACT), pactspt (P-ACT-SPT)")
    parser.add_argument("--sn", choices=["none", "pantheonplus", "desy5", "desdovekie", "union3"], default="none", help="SN Ia catalog: none, pantheonplus, desy5, desdovekie, union3")
    parser.add_argument("--suite", choices=["core", "dk01", "full"], default="core", help="Model suite: core(5), dk01(6), full(9)")
    parser.add_argument("--models", default=None, help="Comma-separated model list (overrides --suite)")
    parser.add_argument("--packages", default="./packages", help="Cobaya packages directory")
    parser.add_argument("--chains-dir", default="./chains", help="MCMC/minimize chains directory")
    parser.add_argument("--out-dir", default="./reports", help="Output directory for reports and figures")
    parser.add_argument("--r-stop", type=float, default=0.04, help="MCMC R-1 convergence threshold")
    parser.add_argument("--max-samples", type=int, default=12000, help="Maximum accepted MCMC samples per model")
    parser.add_argument("--reset", action="store_true", help="Overwrite existing chains/minima")
    parser.add_argument("--install", action="store_true", help="Install missing Cobaya likelihoods")
    parser.add_argument("--check", action="store_true", help="Evaluate a single test point for all selected models")
    parser.add_argument("--minimize", action="store_true", help="Run Py-BOBYQA minimization")
    parser.add_argument("--mcmc", action="store_true", help="Run full Bayesian MCMC")
    parser.add_argument("--report-only", action="store_true", help="Build report and dashboard from existing chains")
    parser.add_argument("--doctor", action="store_true", help="Check installed Python modules and likelihood data files")
    parser.add_argument("--selftest", action="store_true", help="Run built-in self-tests (no Cobaya required)")
    args = parser.parse_args()

    if args.selftest:
        run_selftest()
        return
    if args.doctor:
        run_environment_doctor(args.packages)
        return

    models = [m.strip().lower() for m in args.models.split(",") if m.strip()] if args.models else list(SUITES[args.suite])
    for m in models:
        if m not in MODEL_CATALOG:
            raise ValueError(f"Unknown model '{m}'. Available: {', '.join(MODEL_CATALOG.keys())}")

    tag = f"{args.cmb}_{args.sn}"
    if args.install:
        run_cobaya_install(args.cmb, args.sn, args.packages)
    if args.check:
        run_cobaya_check(models, args.cmb, args.sn, args.packages)
    if args.minimize:
        run_cobaya_minimize(models, args.cmb, args.sn, args.packages, args.chains_dir, reset=args.reset)
    if args.mcmc:
        run_cobaya_mcmc(models, args.cmb, args.sn, args.packages, args.chains_dir, args.out_dir,
                        r_stop=args.r_stop, max_samples=args.max_samples, reset=args.reset)
    if args.report_only:
        summaries = {}
        for mode in models:
            prefix = os.path.join(args.chains_dir, f"mcmc_{mode}_{tag}")
            ch = load_cobaya_chain(prefix, burn_frac=0.30)
            if ch is None:
                print(f"  [SKIP {mode.upper()}] chain not found: {prefix}.*.txt")
                continue
            min_rec = load_min_record(args.chains_dir, mode, tag)
            summaries[mode] = summarize_model_chain(mode, ch, min_rec=min_rec, cmb_mode=args.cmb)
        if summaries:
            generate_benchmark_report_and_plots(tag, args.cmb, args.sn, summaries, out_dir=args.out_dir)
        else:
            print("[WARN] No chains found to generate report.")

    if not any([args.install, args.check, args.minimize, args.mcmc, args.report_only]):
        parser.print_help()


if __name__ == "__main__":
    main()
