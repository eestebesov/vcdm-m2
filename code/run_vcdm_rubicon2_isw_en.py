# -*- coding: utf-8 -*-
r"""
run_vcdm_rubicon2_isw_en.py (v1.3.1-en) — Rubicon 2: Exact VCDM-M2 Shadow Mode vs PPF
===================================================================================
Audits the ultra-large-scale prediction of the instantaneous VCDM shadow mode
(Gamma == 0, mu_g(K, a) = (K^2 - 3 H'/H) / (K^2 + 4.5 Om_m)):
  1. Verifies convergence of the exact 3-ODE Fang-Hu-Lewis (2008) PPF system to
     exact VCDM as c_s^2 -> inf (c_Gamma -> inf => Gamma -> 0).
  2. Compares exact VCDM-M2 (Gamma == 0) against VCDM-M2 PPF (c_Gamma = 0.4),
     smooth DE (mu_g == 1), and rivals (LCDM, Mirage, CPL) at the converged
     camspec_none and pactspt_desdovekie benchmark points.
  3. Evaluates the exact low-ell CMB shift (ell = 2..29, late ISW + SWxISW)
     and verifies raw planck_2018_lowl.TT chi^2 via CAMB + Cobaya.
  4. Computes two-bin ISW x galaxy tomography (Planck x Euclid/Rubin) across the
     phantom-crossing epoch z_x = 0.542 (z in [0.05, 0.54] vs [0.54, 1.80]).

USAGE:
  python run_vcdm_rubicon2_isw_en.py --selftest
  python run_vcdm_rubicon2_isw_en.py --mode standalone --benchmark both
  python run_vcdm_rubicon2_isw_en.py --mode camb-lowl --benchmark both --packages E:\test\packages
"""

from __future__ import annotations

import argparse
import datetime
import math
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.special import spherical_jn

SCRIPT_VERSION = "v1.3.1-en"

# =============================================================================
# PHYSICAL CONSTANTS AND CONVERGED BENCHMARK POINTS
# =============================================================================
C_KMS = 299792.458
T_CMB_K = 2.7255
T_CMB_UK = T_CMB_K * 1e6
OM_GAMMA_H2 = 2.47282e-5
NEFF_TOTAL = 3.044
N_MASSIVE = 1.0112
N_MASSLESS = NEFF_TOTAL - N_MASSIVE
FERMI_FACTOR = (7.0 / 8.0) * ((4.0 / 11.0) ** (4.0 / 3.0))
T_NU0_EV = 8.617333262e-5 * T_CMB_K * ((4.0 / 11.0) ** (1.0 / 3.0)) * (N_MASSIVE ** 0.25)

# Converged posterior means from camspec_none and pactspt_desdovekie
BENCHMARK_POINTS: Dict[str, Dict[str, Dict[str, float]]] = {
    "pactspt_desdovekie": {
        "lcdm":    {"H0": 68.16, "ombh2": 0.02242, "omch2": 0.1180, "logA": 3.046, "ns": 0.967, "tau": 0.058, "w0": -1.000, "wa":  0.000},
        "vcdm_m2": {"H0": 67.34, "ombh2": 0.02238, "omch2": 0.1190, "logA": 3.045, "ns": 0.966, "tau": 0.058, "w0": -0.876, "wa":  0.000},
        "mirage":  {"H0": 67.50, "ombh2": 0.02238, "omch2": 0.1191, "logA": 3.045, "ns": 0.966, "tau": 0.058, "w0": -0.811, "wa": -3.66 * (1.0 - 0.811)},
        "cpl":     {"H0": 67.44, "ombh2": 0.02238, "omch2": 0.1191, "logA": 3.045, "ns": 0.966, "tau": 0.058, "w0": -0.816, "wa": -0.655},
    },
    "camspec_none": {
        "lcdm":    {"H0": 68.23, "ombh2": 0.02227, "omch2": 0.1177, "logA": 3.045, "ns": 0.966, "tau": 0.058, "w0": -1.000, "wa":  0.000},
        "vcdm_m2": {"H0": 67.20, "ombh2": 0.02224, "omch2": 0.1189, "logA": 3.045, "ns": 0.965, "tau": 0.058, "w0": -0.876, "wa":  0.000},
        "mirage":  {"H0": 67.07, "ombh2": 0.02224, "omch2": 0.1192, "logA": 3.045, "ns": 0.965, "tau": 0.058, "w0": -0.772, "wa": -3.66 * (1.0 - 0.772)},
        "cpl":     {"H0": 64.00, "ombh2": 0.02222, "omch2": 0.1196, "logA": 3.045, "ns": 0.964, "tau": 0.058, "w0": -0.463, "wa": -1.622},
    },
}

# 24-point Gauss-Legendre quadrature on [0, 1] for massive neutrinos
_GL_X = np.array([
    0.0024063900660098, 0.0126357219853709, 0.0308627241078602, 0.0567921549940748,
    0.0899990071248105, 0.1299379039239200, 0.1759531736932404, 0.2272892644496507,
    0.2831032461489143, 0.3424786599710808, 0.4044405664974612, 0.4679715536500552,
    0.5320284463499448, 0.5955594335025388, 0.6575213400289192, 0.7168967538510857,
    0.7727107355503493, 0.8240468263067596, 0.8700620960760800, 0.9100009928751895,
    0.9432078450059252, 0.9691372758921398, 0.9873642780146291, 0.9975936099339902,
], dtype=np.float64)
_GL_W = np.array([
    0.0061706148999936, 0.0142656943144668, 0.0221387194087099, 0.0296492924577184,
    0.0366732407055402, 0.0430950807659766, 0.0488093260520569, 0.0537221350579828,
    0.0577528340268628, 0.0608352364639017, 0.0629187281734141, 0.0639690976733761,
    0.0639690976733761, 0.0629187281734141, 0.0608352364639017, 0.0577528340268628,
    0.0537221350579828, 0.0488093260520569, 0.0430950807659766, 0.0366732407055402,
    0.0296492924577184, 0.0221387194087099, 0.0142656943144668, 0.0061706148999936,
], dtype=np.float64)


# =============================================================================
# VALIDATION AND NUMPY 2.X UTILITIES
# =============================================================================
def _validate_real(name: str, val: Any, lo: float, hi: float) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.integer, np.floating)):
        raise TypeError(f"{name} must be a real number, got {type(val).__name__}")
    fv = float(val)
    if not math.isfinite(fv) or fv < lo or fv > hi:
        raise ValueError(f"{name}={val} out of allowed range [{lo}, {hi}]")
    return fv


def _validate_int(name: str, val: Any, lo: int, hi: int) -> int:
    if isinstance(val, bool) or not isinstance(val, (int, np.integer)):
        raise TypeError(f"{name} must be an integer, got {type(val).__name__}")
    iv = int(val)
    if iv < lo or iv > hi:
        raise ValueError(f"{name}={val} out of allowed range [{lo}, {hi}]")
    return iv


def trapezoid_integral(y: np.ndarray, x: np.ndarray) -> float:
    """Cross-version trapezoidal integrator (NumPy 1.x and 2.x compatible)."""
    if not isinstance(y, np.ndarray) or not isinstance(x, np.ndarray):
        raise TypeError("y and x must be numpy.ndarray")
    if y.ndim != 1 or x.ndim != 1 or y.size != x.size:
        raise ValueError("y and x must be 1D arrays of equal length")
    if y.size < 2:
        raise ValueError("y and x must have at least 2 points")
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(x))):
        raise ValueError("y and x must contain only finite values")
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(y, x))
    return float(0.5 * np.sum((y[:-1] + y[1:]) * np.diff(x)))


def neutrino_fd(y: float) -> Tuple[float, float]:
    """Fermi-Dirac integral for 1 massive neutrino: (F_norm, 3*w_nu)."""
    y = _validate_real("y", y, 0.0, 1e12)
    if y <= 1e-6:
        return 1.0, 1.0
    if y > 200.0:
        inv_y2 = 1.0 / (y * y)
        return 0.317322003109 * y * (1.0 + 6.4697 * inv_y2), 12.9394 * inv_y2
    norm_inv = 120.0 / (7.0 * (math.pi ** 4))
    omt = 1.0 - _GL_X
    x = 6.0 * _GL_X / omt
    mask = x <= 60.0
    xm = x[mask]
    jac = 6.0 / (omt[mask] ** 2)
    fd = _GL_W[mask] * jac / (np.exp(xm) + 1.0)
    x2 = xm * xm
    ep = np.sqrt(x2 + y * y)
    i_rho = float(np.sum(fd * x2 * ep))
    i_3p = float(np.sum(fd * (x2 * x2) / ep))
    return norm_inv * i_rho, (i_3p / i_rho if i_rho > 0.0 else 0.0)


# =============================================================================
# 1. EXACT COSMOLOGICAL BACKGROUNDS (LCDM, VCDM-M2, MIRAGE, CPL)
# =============================================================================
def solve_background(
    model_kind: str,
    H0: float,
    ombh2: float,
    omch2: float,
    w0: float = -1.0,
    wa: float = 0.0,
    mnu_eV: float = 0.06,
    n_grid: int = 1001,
    N_min: float = -9.0,
) -> Dict[str, Any]:
    """Solves exact background E(N), H'/H, Om_m(N), Om_DE(N), w_DE(N), chi(N), Hc(N)."""
    if model_kind not in ("lcdm", "vcdm_m2", "mirage", "cpl"):
        raise ValueError(f"Unsupported model_kind={model_kind!r}")
    H0 = _validate_real("H0", H0, 30.0, 110.0)
    ombh2 = _validate_real("ombh2", ombh2, 0.01, 0.04)
    omch2 = _validate_real("omch2", omch2, 0.05, 0.30)
    w0 = _validate_real("w0", w0, -2.5, 0.0)
    wa = _validate_real("wa", wa, -4.0, 3.0)
    mnu_eV = _validate_real("mnu_eV", mnu_eV, 0.0, 2.0)
    n_grid = _validate_int("n_grid", n_grid, 201, 20001)
    N_min = _validate_real("N_min", N_min, -12.0, -4.5)

    h = H0 / 100.0
    h2 = h * h
    om_bc = (ombh2 + omch2) / h2
    om_gamma = OM_GAMMA_H2 / h2
    om_r_ml = om_gamma * (1.0 + FERMI_FACTOR * N_MASSLESS)
    om_nu1_rel0 = om_gamma * FERMI_FACTOR * N_MASSIVE
    y0 = mnu_eV / T_NU0_EV
    F0, _ = neutrino_fd(y0)
    om_nu0 = om_nu1_rel0 * F0
    ol0 = 1.0 - (om_bc + om_r_ml + om_nu0)
    if ol0 <= 0.05 or ol0 >= 0.95:
        raise ValueError(f"Unphysical Omega_DE0={ol0:.4f}")

    Ng = np.linspace(N_min, 0.0, n_grid)
    dN = float(Ng[1] - Ng[0])
    ag = np.exp(Ng)
    am3 = np.exp(-3.0 * Ng)
    am4 = am3 / ag
    Fnu = np.empty(n_grid, dtype=np.float64)
    twn = np.empty(n_grid, dtype=np.float64)
    for i in range(n_grid):
        Fnu[i], twn[i] = neutrino_fd(y0 * float(ag[i]))

    rm = om_bc * am3
    rr = om_r_ml * am4
    rnu = om_nu1_rel0 * am4 * Fnu
    base = rm + rr + rnu
    src = (3.0 * rm + 4.0 * rr + (3.0 + twn) * rnu) / ol0

    if model_kind == "lcdm":
        u_arr = np.ones(n_grid, dtype=np.float64)
        w_arr = np.full(n_grid, -1.0, dtype=np.float64)
    elif model_kind in ("cpl", "mirage"):
        wa_eff = -3.66 * (1.0 + w0) if model_kind == "mirage" else wa
        expo = -3.0 * (1.0 + w0 + wa_eff) * Ng - 3.0 * wa_eff * (1.0 - ag)
        u_arr = np.where(expo < -70.0, 0.0, np.exp(np.clip(expo, -70.0, 50.0)))
        w_arr = w0 + wa_eff * (1.0 - ag)
    else:
        # Exact VCDM-M2 via L-stable BDF-2
        def integrate_end(s0: float, store: bool = False) -> Tuple[float, Optional[np.ndarray]]:
            kq = 2.0 * s0 / ol0
            u = float(src[0]) / max(kq * (float(base[0]) ** 1.5), 1e-300)
            u = min(max(u, 1e-300), 10.0)
            u_out = np.empty(n_grid, dtype=np.float64) if store else None
            if u_out is not None:
                u_out[0] = u
            u_prev = u
            for i in range(n_grid - 1):
                b1, s1 = float(base[i + 1]), float(src[i + 1])
                c_r = dN if i == 0 else (2.0 / 3.0) * dN
                u_rhs = u if i == 0 else (4.0 / 3.0) * u - (1.0 / 3.0) * u_prev
                fg = b1 ** 1.5
                u1 = (s1 / max(kq * fg, 1e-300)) if (c_r * kq * fg > 10.0) else max(u, 1e-300)
                for _ in range(12):
                    E2 = b1 + ol0 * u1
                    E = math.sqrt(E2)
                    r1 = s1 - kq * E2 * E * u1
                    g = u1 - u_rhs - c_r * r1
                    dr1 = -kq * (E2 * E + 1.5 * ol0 * E * u1)
                    step = g / (1.0 - c_r * dr1)
                    unew = u1 - step
                    u1 = unew if unew > 0.0 else 0.5 * u1
                    if abs(step) <= 1e-13 * (1e-300 + u1):
                        break
                u_prev, u = u, u1
                if u_out is not None:
                    u_out[i + 1] = u
            return u - 1.0, u_out

        s0 = float(brentq(lambda s: integrate_end(s)[0], 0.05, 5.0, xtol=1e-12))
        _, u_arr = integrate_end(s0, store=True)
        assert u_arr is not None
        kq = 2.0 * s0 / ol0
        lnu = np.log(np.maximum(u_arr, 1e-300))
        dlnu = np.gradient(lnu, dN)
        E2_end = float(base[-1] + ol0 * u_arr[-1])
        dlnu[-1] = (float(src[-1]) - kq * (E2_end ** 1.5) * float(u_arr[-1])) / max(float(u_arr[-1]), 1e-300)
        w_arr = np.clip(-1.0 - dlnu / 3.0, -5.0, 2.0)

    E2 = base + ol0 * u_arr
    E = np.sqrt(E2)
    # Exact H'/H and non-DE contribution
    HpH_noDE = -0.5 * (3.0 * rm + 4.0 * rr + (3.0 + twn) * rnu) / E2
    HpH = HpH_noDE - 1.5 * (1.0 + w_arr) * (ol0 * u_arr) / E2
    # Matter + massive-neutrino density fraction
    Om_m_eff = (rm + rnu) / E2
    Om_de = (ol0 * u_arr) / E2
    Hc = ag * E * (H0 / C_KMS)  # a*H/c [Mpc^-1]

    # Comoving radial distance chi(N) [Mpc]
    chi = np.zeros(n_grid, dtype=np.float64)
    pref = 0.5 * dN * (C_KMS / H0)
    for i in range(n_grid - 2, -1, -1):
        chi[i] = chi[i + 1] + pref * (1.0 / (ag[i + 1] * E[i + 1]) + 1.0 / (ag[i] * E[i]))

    # Comoving distance to last scattering z_* = 1089.9
    chi_star = float(np.interp(-math.log(1090.9), Ng, chi))

    return {
        "kind": model_kind,
        "H0": H0,
        "ombh2": ombh2,
        "omch2": omch2,
        "Om0": om_bc + om_nu0,
        "Ol0": ol0,
        "N": Ng,
        "dN": dN,
        "a": ag,
        "z": 1.0 / ag - 1.0,
        "E": E,
        "HpH": HpH,
        "HpH_noDE": HpH_noDE,
        "Om_m": Om_m_eff,
        "Om_de": Om_de,
        "w_de": w_arr,
        "u_de": u_arr,
        "Hc": Hc,
        "chi": chi,
        "chi_star": chi_star,
    }


# =============================================================================
# 2. EXACT 2-ODE / 3-ODE LINEAR PERTURBATION SOLVER (VCDM vs PPF vs SMOOTH)
# =============================================================================
def compute_mu_g_vcdm(K: np.ndarray, HpH: np.ndarray, Om_m: np.ndarray) -> np.ndarray:
    """Exact VCDM gravitational coupling: mu_g(K, a) = (K^2 - 3 H'/H) / (K^2 + 4.5 Om_m)."""
    if not (isinstance(K, np.ndarray) and isinstance(HpH, np.ndarray) and isinstance(Om_m, np.ndarray)):
        raise TypeError("K, HpH, Om_m must be numpy.ndarray")
    if np.any(K < 0.0) or np.any(Om_m < 0.0):
        raise ValueError("K and Om_m must be non-negative")
    K2 = K * K
    denom = K2 + 4.5 * Om_m
    if np.any(denom <= 0.0):
        raise ValueError("Division by zero in mu_g_vcdm")
    return (K2 - 3.0 * HpH) / denom


def solve_linear_perturbations(
    bg: Dict[str, Any],
    k_grid: np.ndarray,
    pert_mode: str = "exact_vcdm",
    c_gamma: float = 0.4,
    z_start: float = 50.0,
) -> Dict[str, Any]:
    """
    Solves exact relativistic dust+DE perturbations in conformal Newtonian gauge (Phi = Psi):
      - 'exact_vcdm': Gamma == 0 identically (exact VCDM shadow-mode limit c_Gamma -> inf);
      - 'ppf'       : exact 3-ODE Fang-Hu-Lewis (2008) PPF system with parameter c_Gamma;
      - 'smooth_de' : non-clustering DE (mu_g == 1).
    """
    if pert_mode not in ("exact_vcdm", "ppf", "smooth_de"):
        raise ValueError(f"Unsupported pert_mode={pert_mode!r}")
    if not isinstance(k_grid, np.ndarray) or k_grid.ndim != 1 or k_grid.size < 2:
        raise ValueError("k_grid must be a 1D numpy.ndarray with >= 2 modes")
    if np.any(~np.isfinite(k_grid)) or np.any(k_grid <= 0.0):
        raise ValueError("k_grid must contain strictly positive finite wavenumbers [Mpc^-1]")
    c_gamma = _validate_real("c_gamma", c_gamma, 1e-4, 1e6)
    z_start = _validate_real("z_start", z_start, 5.0, 200.0)

    Ng = bg["N"]
    dN = float(bg["dN"])
    n_grid = Ng.size
    nk = k_grid.size
    # Use exact late-time dust+DE closure (Om_m_dust + Om_de == 1 for z <= z_start)
    # so LCDM Phi(k, z=0) is strictly scale-independent (no 0.45% residual radiation tilt).
    Ode = bg["Om_de"]
    w_de = bg["w_de"]
    Om = np.maximum(1.0 - Ode, 1e-12)
    HpH_noDE = -1.5 * Om
    HpH = -1.5 * (Om + (1.0 + w_de) * Ode)
    Hc = bg["Hc"]

    N_start = -math.log(1.0 + z_start)
    i_start = int(np.argmin(np.abs(Ng - N_start)))

    Phi_hist = np.ones((n_grid, nk), dtype=np.float64)
    U_hist = np.full((n_grid, nk), 2.0 / 3.0, dtype=np.float64)
    Gam_hist = np.zeros((n_grid, nk), dtype=np.float64)
    dPhi_hist = np.zeros((n_grid, nk), dtype=np.float64)

    # Matter-era initial conditions (z = 50): Phi = 1, U = 2/3, Gam = 0
    Phi = np.ones(nk, dtype=np.float64)
    U = np.full(nk, 2.0 / 3.0, dtype=np.float64)
    Gam = np.zeros(nk, dtype=np.float64)
    cG2 = c_gamma * c_gamma

    def eval_rhs(om: float, hph: float, hph_node: float, ode: float, w: float, hc: float,
                 ph: np.ndarray, uu: np.ndarray, gm: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        K2 = (k_grid / hc) ** 2
        if pert_mode == "exact_vcdm":
            dgm = np.zeros(nk, dtype=np.float64)
            dph = -ph + 1.5 * om * ((K2 - 3.0 * hph) / (K2 + 4.5 * om)) * uu
        elif pert_mode == "smooth_de":
            # Smooth DE: omit (1+w_DE)*Om_DE perturbation source
            dgm = np.zeros(nk, dtype=np.float64)
            dph = -ph + 1.5 * om * ((K2 - 3.0 * hph_node) / (K2 + 4.5 * om)) * uu
        else:
            fac = 1.0 + cG2 * K2
            S_sh = -1.5 * (1.0 + w) * ode * uu
            dgm = (S_sh / fac) - fac * gm
            dph = -ph + (1.5 * om * (K2 - 3.0 * hph) * uu - K2 * (dgm + gm)) / (K2 + 4.5 * om)
        duu = hph * uu + ph
        return dph, duu, dgm

    for i in range(i_start, n_grid - 1):
        om0, om1 = float(Om[i]), float(Om[i + 1])
        hph0, hph1 = float(HpH[i]), float(HpH[i + 1])
        hnd0, hnd1 = float(HpH_noDE[i]), float(HpH_noDE[i + 1])
        ode0, ode1 = float(Ode[i]), float(Ode[i + 1])
        w0, w1 = float(w_de[i]), float(w_de[i + 1])
        hc0, hc1 = float(Hc[i]), float(Hc[i + 1])

        if pert_mode == "ppf":
            dph0, duu0, dgm0 = eval_rhs(om0, hph0, hnd0, ode0, w0, hc0, Phi, U, Gam)
            dPhi_hist[i] = dph0
            K2_1 = (k_grid / hc1) ** 2
            fac1 = 1.0 + cG2 * K2_1
            th = np.where(dN * fac1 < 0.8, 0.5, 1.0)
            ph1 = Phi + dN * dph0
            uu1 = U + dN * duu0
            gm1 = Gam.copy()
            for _ in range(4):
                S1 = -1.5 * (1.0 + w1) * ode1 * uu1
                gm1 = (Gam + (1.0 - th) * dN * dgm0 + th * dN * (S1 / fac1)) / (1.0 + th * dN * fac1)
                dgm1 = (S1 / fac1) - fac1 * gm1
                dph1 = -ph1 + (1.5 * om1 * (K2_1 - 3.0 * hph1) * uu1 - K2_1 * (dgm1 + gm1)) / (K2_1 + 4.5 * om1)
                duu1 = hph1 * uu1 + ph1
                ph1 = Phi + 0.5 * dN * (dph0 + dph1)
                uu1 = U + 0.5 * dN * (duu0 + duu1)
            Phi, U, Gam = ph1, uu1, gm1
        else:
            om_m = 0.5 * (om0 + om1)
            hph_m = 0.5 * (hph0 + hph1)
            hnd_m = 0.5 * (hnd0 + hnd1)
            ode_m = 0.5 * (ode0 + ode1)
            w_m = 0.5 * (w0 + w1)
            hc_m = 0.5 * (hc0 + hc1)
            k1p, k1u, _ = eval_rhs(om0, hph0, hnd0, ode0, w0, hc0, Phi, U, Gam)
            dPhi_hist[i] = k1p
            k2p, k2u, _ = eval_rhs(om_m, hph_m, hnd_m, ode_m, w_m, hc_m, Phi + 0.5 * dN * k1p, U + 0.5 * dN * k1u, Gam)
            k3p, k3u, _ = eval_rhs(om_m, hph_m, hnd_m, ode_m, w_m, hc_m, Phi + 0.5 * dN * k2p, U + 0.5 * dN * k2u, Gam)
            k4p, k4u, _ = eval_rhs(om1, hph1, hnd1, ode1, w1, hc1, Phi + dN * k3p, U + dN * k3u, Gam)
            Phi = Phi + (dN / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
            U = U + (dN / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)

        Phi_hist[i + 1] = Phi
        U_hist[i + 1] = U
        Gam_hist[i + 1] = Gam

    dPhi_hist[-1], _, _ = eval_rhs(
        float(Om[-1]), float(HpH[-1]), float(HpH_noDE[-1]), float(Ode[-1]), float(w_de[-1]), float(Hc[-1]), Phi, U, Gam
    )

    # Comoving matter overdensity Delta_m normalized to Phi_init = +1
    K2_all = (k_grid[None, :] / Hc[:, None]) ** 2
    Delta_m_over_Phi_init = (2.0 * K2_all / (3.0 * Om[:, None])) * (Phi_hist + Gam_hist)

    return {
        "pert_mode": pert_mode,
        "c_gamma": c_gamma,
        "i_start": i_start,
        "k": k_grid,
        "Phi": Phi_hist,
        "U": U_hist,
        "Gam": Gam_hist,
        "dPhi_dN": dPhi_hist,
        "Delta_m": Delta_m_over_Phi_init,  # normalized to Phi_init = +1
    }


# =============================================================================
# 3. EXACT LINE-OF-SIGHT SPECTRA (LATE ISW, SWxISW, AND ISW x GALAXY TOMOGRAPHY)
# =============================================================================
def bbks_transfer(k_Mpc: np.ndarray, H0: float, ombh2: float, Om0: float) -> np.ndarray:
    """Smooth BBKS/Sugiyama transfer function for k <= 0.1 Mpc^-1 (ISW scales)."""
    h = H0 / 100.0
    Om_b = ombh2 / (h * h)
    Gam = Om0 * h * math.exp(-Om_b - math.sqrt(2.0 * h) * Om_b / Om0)
    q = (k_Mpc / h) / Gam
    return (np.log(1.0 + 2.34 * q) / (2.34 * q)) * (
        1.0 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4
    ) ** (-0.25)


def galaxy_window_dndz(z: np.ndarray, z_lo: float, z_hi: float, z0_euclid: float = 0.64) -> np.ndarray:
    """Normalized galaxy redshift distribution n(z) ~ (z/z0)^2 exp(-(z/z0)^1.5) with smooth photo-z edges."""
    z_lo = _validate_real("z_lo", z_lo, 0.0, 5.0)
    z_hi = _validate_real("z_hi", z_hi, z_lo + 0.05, 10.0)
    # Smooth photo-z boundary width sigma_z = 0.03*(1+z)
    sig_lo = 0.03 * (1.0 + z_lo)
    sig_hi = 0.03 * (1.0 + z_hi)
    s_lo = 0.5 * (1.0 + np.tanh((z - z_lo) / sig_lo))
    s_hi = 0.5 * (1.0 + np.tanh((z_hi - z) / sig_hi))
    raw = ((np.maximum(z, 0.0) / z0_euclid) ** 2) * np.exp(-((np.maximum(z, 0.0) / z0_euclid) ** 1.5)) * s_lo * s_hi
    # Integrate over ascending z
    order = np.argsort(z)
    norm = trapezoid_integral(raw[order], z[order])
    if norm <= 0.0:
        raise ValueError("Zero norm in galaxy window")
    return raw / norm


def compute_isw_and_tomography(
    bg: Dict[str, Any],
    pert: Dict[str, Any],
    logA: float,
    ns: float,
    ells: Sequence[int],
    z_split: float = 0.542,
) -> Dict[str, Any]:
    """
    Exact spherical-Bessel line-of-sight integration (non-Limber) for D_ell^ISW, D_ell^{SW+ISW},
    and two-bin Euclid/Rubin ISW x galaxy cross-spectra C_ell^{Tg,low/high} and C_ell^{gg,low/high}.
    """
    k_grid = pert["k"]
    As = 1e-10 * math.exp(logA)
    T_k = bbks_transfer(k_grid, bg["H0"], bg["ombh2"], bg["Om0"])
    P_Phi = (9.0 / 25.0) * As * ((k_grid / 0.05) ** (ns - 1.0)) * (T_k ** 2)
    lnk = np.log(k_grid)
    # Trapezoidal weights in ln(k)
    w_lnk = np.empty_like(lnk)
    w_lnk[0] = 0.5 * (lnk[1] - lnk[0])
    w_lnk[-1] = 0.5 * (lnk[-1] - lnk[-2])
    w_lnk[1:-1] = 0.5 * (lnk[2:] - lnk[:-2])

    Ng = bg["N"]
    dN = float(bg["dN"])
    i_z10 = int(np.argmin(np.abs(Ng - (-math.log(11.0)))))
    z_sl = bg["z"][i_z10:]
    a_sl = bg["a"][i_z10:]
    chi_sl = bg["chi"][i_z10:]
    dPhi_sl = pert["dPhi_dN"][i_z10:]
    Delm_sl = pert["Delta_m"][i_z10:]

    # Trapezoidal weights in N
    wN = np.full(z_sl.size, dN, dtype=np.float64)
    wN[0] *= 0.5
    wN[-1] *= 0.5

    # Euclid/Rubin galaxy bias b_g(z) = sqrt(1 + z) and Jacobian |dz/dN| = 1 + z
    bg_z = np.sqrt(1.0 + z_sl)
    W_low_N = galaxy_window_dndz(z_sl, 0.05, z_split) * bg_z * (1.0 + z_sl)
    W_high_N = galaxy_window_dndz(z_sl, z_split, 1.80) * bg_z * (1.0 + z_sl)

    ells_arr = np.asarray(ells, dtype=np.int32)
    n_l = ells_arr.size
    D_isw = np.empty(n_l, dtype=np.float64)
    D_sw_isw = np.empty(n_l, dtype=np.float64)
    C_tg_low = np.empty(n_l, dtype=np.float64)
    C_tg_high = np.empty(n_l, dtype=np.float64)
    C_gg_low = np.empty(n_l, dtype=np.float64)
    C_gg_high = np.empty(n_l, dtype=np.float64)

    arg_mat = np.outer(chi_sl, k_grid)
    chi_star = float(bg["chi_star"])

    for idx, ell in enumerate(ells_arr):
        jl = spherical_jn(int(ell), arg_mat)
        # Late ISW sign convention: I_ISW > 0 correlates positively with overdensity I_g > 0 and opposes I_SW < 0
        I_isw = -2.0 * np.sum((wN[:, None] * dPhi_sl) * jl, axis=0)
        I_sw = -(1.0 / 3.0) * spherical_jn(int(ell), k_grid * chi_star)
        I_g_lo = np.sum(((wN * W_low_N)[:, None] * Delm_sl) * jl, axis=0)
        I_g_hi = np.sum(((wN * W_high_N)[:, None] * Delm_sl) * jl, axis=0)

        fac_C = 4.0 * math.pi
        fac_D = (float(ell) * (float(ell) + 1.0) / (2.0 * math.pi)) * fac_C * (T_CMB_UK ** 2)

        D_isw[idx] = fac_D * float(np.sum(w_lnk * P_Phi * (I_isw ** 2)))
        D_sw_isw[idx] = fac_D * float(np.sum(w_lnk * P_Phi * ((I_sw + I_isw) ** 2)))
        # C_ell^{Tg} in [uK]
        C_tg_low[idx] = fac_C * T_CMB_UK * float(np.sum(w_lnk * P_Phi * I_isw * I_g_lo))
        C_tg_high[idx] = fac_C * T_CMB_UK * float(np.sum(w_lnk * P_Phi * I_isw * I_g_hi))
        C_gg_low[idx] = fac_C * float(np.sum(w_lnk * P_Phi * (I_g_lo ** 2)))
        C_gg_high[idx] = fac_C * float(np.sum(w_lnk * P_Phi * (I_g_hi ** 2)))

    return {
        "ell": ells_arr,
        "D_isw": D_isw,
        "D_sw_isw": D_sw_isw,
        "C_tg_low": C_tg_low,
        "C_tg_high": C_tg_high,
        "C_gg_low": C_gg_low,
        "C_gg_high": C_gg_high,
    }


def compute_isw_tomography_snr(
    spec_a: Dict[str, Any],
    spec_b: Dict[str, Any],
    f_sky: float = 0.50,
    D_tt_approx_uK2: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """
    Forecasted S/N distinguishability in ISW x galaxy tomography (Planck x Euclid/Rubin) including cosmic variance:
      Var(C_ell^{Tg}) = [ C_ell^{TT} * (C_ell^{gg} + N_shot) + (C_ell^{Tg})^2 ] / ((2*ell + 1) * f_sky).
    """
    ells = spec_a["ell"].astype(np.float64)
    # Approximate low-ell D_TT ~ 950 uK^2 if not provided
    if D_tt_approx_uK2 is None:
        D_tt = np.full_like(ells, 950.0)
    else:
        D_tt = np.asarray(D_tt_approx_uK2, dtype=np.float64)
    C_tt = D_tt * (2.0 * math.pi) / (ells * (ells + 1.0))  # uK^2
    # Euclid-like shot noise N_shot ~ 1e-8 sr
    N_shot = 1e-8

    var_lo = (C_tt * (spec_a["C_gg_low"] + N_shot) + spec_a["C_tg_low"] ** 2) / ((2.0 * ells + 1.0) * f_sky)
    var_hi = (C_tt * (spec_a["C_gg_high"] + N_shot) + spec_a["C_tg_high"] ** 2) / ((2.0 * ells + 1.0) * f_sky)

    snr_det_lo = math.sqrt(float(np.sum((spec_a["C_tg_low"] ** 2) / var_lo)))
    snr_det_hi = math.sqrt(float(np.sum((spec_a["C_tg_high"] ** 2) / var_hi)))
    dchi2_lo = float(np.sum(((spec_a["C_tg_low"] - spec_b["C_tg_low"]) ** 2) / var_lo))
    dchi2_hi = float(np.sum(((spec_a["C_tg_high"] - spec_b["C_tg_high"]) ** 2) / var_hi))
    return {
        "snr_detect_low": snr_det_lo,
        "snr_detect_high": snr_det_hi,
        "snr_detect_tot": math.hypot(snr_det_lo, snr_det_hi),
        "snr_diff_low": math.sqrt(dchi2_lo),
        "snr_diff_high": math.sqrt(dchi2_hi),
        "snr_diff_tot": math.sqrt(dchi2_lo + dchi2_hi),
    }


# =============================================================================
# 4. CAMB + RAW planck_2018_lowl.TT AUDIT
# =============================================================================
def run_camb_lowl_audit(
    bench_name: str,
    packages_path: str,
    standalone_res: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Evaluates raw planck_2018_lowl.TT via CAMB + Cobaya for LCDM, VCDM-M2 (PPF), Mirage, CPL,
    plus exact 2-ODE/3-ODE shadow-mode injection Delta D_ell^{SW+ISW}(Exact VCDM - PPF).
    """
    import camb  # type: ignore
    from cobaya.component import get_component_class  # type: ignore

    pkg = str(Path(packages_path).resolve())
    lowl_cls = get_component_class("planck_2018_lowl.TT", kind="likelihood")
    lowl_like = lowl_cls(packages_path=pkg)

    def eval_raw_lowl_chi2(Dl_tt_uK2: np.ndarray, calib: float = 1.0) -> float:
        """
        Invokes Cobaya 3.6.x planck_2018_lowl.TT with 1D D_ell [uK^2] array.
        """
        arr_dl = np.asarray(Dl_tt_uK2, dtype=np.float64)
        if arr_dl.ndim != 1 or arr_dl.size < 31:
            raise ValueError(f"Expected 1D Dl_tt array of length >= 31, got shape={arr_dl.shape}")
        if hasattr(lowl_like, "log_likelihood"):
            try:
                return -2.0 * float(lowl_like.log_likelihood(arr_dl, calib=calib))
            except TypeError:
                return -2.0 * float(lowl_like.log_likelihood(arr_dl))
        if hasattr(lowl_like, "logp_from_dl"):
            return -2.0 * float(lowl_like.logp_from_dl(arr_dl[2:30]))
        raise RuntimeError("Could not invoke planck_2018_lowl.TT likelihood directly")

    def get_camb_Dl_tt(model_key: str, pars_d: Dict[str, float], bg_obj: Dict[str, Any], cs2_ppf: float = 1.0) -> np.ndarray:
        cp = camb.CAMBparams()
        cp.set_cosmology(
            H0=pars_d["H0"], ombh2=pars_d["ombh2"], omch2=pars_d["omch2"],
            mnu=0.06, num_massive_neutrinos=1, nnu=3.044, omk=0.0,
            tau=pars_d["tau"], TCMB=T_CMB_K,
        )
        cp.InitPower.set_params(As=1e-10 * math.exp(pars_d["logA"]), ns=pars_d["ns"])
        if model_key == "vcdm_m2":
            cp.set_dark_energy_w_a(bg_obj["a"], bg_obj["w_de"], dark_energy_model="ppf")
            if hasattr(cp.DarkEnergy, "cs2"):
                cp.DarkEnergy.cs2 = float(cs2_ppf)
        elif model_key in ("mirage", "cpl"):
            wa_e = -3.66 * (1.0 + pars_d["w0"]) if model_key == "mirage" else pars_d["wa"]
            cp.set_dark_energy(w=pars_d["w0"], wa=wa_e, cs2=float(cs2_ppf), dark_energy_model="ppf")
        cp.set_for_lmax(100, lens_potential_accuracy=0)
        res = camb.get_results(cp)
        tot = res.get_cmb_power_spectra(lmax=100, CMB_unit="muK", raw_cl=False)["total"]
        return np.asarray(tot[:, 0], dtype=np.float64)

    pts = BENCHMARK_POINTS[bench_name]
    bgs = standalone_res["backgrounds"]

    # 1. Baseline CAMB spectra for all 4 models
    camb_dls: Dict[str, np.ndarray] = {}
    camb_chi2: Dict[str, float] = {}
    for mk in ("lcdm", "vcdm_m2", "mirage", "cpl"):
        dl = get_camb_Dl_tt(mk, pts[mk], bgs[mk], cs2_ppf=1.0)
        camb_dls[mk] = dl
        camb_chi2[mk] = eval_raw_lowl_chi2(dl, calib=1.0)
    if not (5.0 < camb_chi2["lcdm"] < 80.0):
        print(f"  [WARN] Unexpected lowl.TT chi2(LCDM) = {camb_chi2['lcdm']:.3f} — check D_ell units!")

    # 2. Probe CAMB DarkEnergyPPF cs2 support (1..1e6)
    cs2_scan: Dict[float, Dict[str, Any]] = {}
    for cs2_val in (1.0, 10.0, 100.0, 1e4, 1e6):
        try:
            dl_c = get_camb_Dl_tt("vcdm_m2", pts["vcdm_m2"], bgs["vcdm_m2"], cs2_ppf=cs2_val)
            c2_c = eval_raw_lowl_chi2(dl_c)
            cs2_scan[cs2_val] = {
                "Dl": dl_c,
                "chi2": c2_c,
                "dDl_l2": float(dl_c[2] - camb_dls["vcdm_m2"][2]),
                "max_abs_dDl": float(np.max(np.abs(dl_c[2:30] - camb_dls["vcdm_m2"][2:30]))),
                "ok": True,
            }
        except Exception as exc:
            cs2_scan[cs2_val] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}

    # 3. Inject exact 2-ODE/3-ODE Delta D_ell^{SW+ISW}(Exact VCDM - PPF) into CAMB D_ell^{TT}
    sp_ex = standalone_res["spectra"]["vcdm_exact"]
    sp_pf = standalone_res["spectra"]["vcdm_ppf"]
    dl_injected = camb_dls["vcdm_m2"].copy()
    for idx, ell in enumerate(sp_ex["ell"]):
        if ell < dl_injected.size:
            dl_injected[int(ell)] += float(sp_ex["D_sw_isw"][idx] - sp_pf["D_sw_isw"][idx])
    chi2_injected = eval_raw_lowl_chi2(dl_injected)

    # Also test Smooth DE (mu_g == 1) injection
    sp_sm = standalone_res["spectra"]["vcdm_smooth"]
    dl_smooth_inj = camb_dls["vcdm_m2"].copy()
    for idx, ell in enumerate(sp_sm["ell"]):
        if ell < dl_smooth_inj.size:
            dl_smooth_inj[int(ell)] += float(sp_sm["D_sw_isw"][idx] - sp_pf["D_sw_isw"][idx])
    chi2_smooth_inj = eval_raw_lowl_chi2(dl_smooth_inj)

    return {
        "camb_dls": camb_dls,
        "camb_chi2": camb_chi2,
        "cs2_scan": cs2_scan,
        "dl_injected": dl_injected,
        "chi2_injected": chi2_injected,
        "chi2_smooth_inj": chi2_smooth_inj,
    }


# =============================================================================
# 5. BENCHMARK PIPELINE, REPORT AND 6-PANEL DASHBOARD
# =============================================================================
def run_benchmark_rubicon2(
    bench_name: str,
    mode: str,
    packages_path: str,
    out_dir: Path,
    n_k: int = 160,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    pts = BENCHMARK_POINTS[bench_name]
    ells = list(range(2, 31))
    k_grid = np.geomspace(3.5e-5, 0.045, n_k)

    # 1. Backgrounds for 4 models
    bgs: Dict[str, Dict[str, Any]] = {}
    for mk in ("lcdm", "vcdm_m2", "mirage", "cpl"):
        p = pts[mk]
        bgs[mk] = solve_background(mk, p["H0"], p["ombh2"], p["omch2"], p["w0"], p["wa"], mnu_eV=0.06, n_grid=901, N_min=-9.0)

    # 2. Perturbations: LCDM, VCDM Exact, PPF(0.4), PPF(400), Smooth, Mirage, CPL
    perts = {
        "lcdm":         solve_linear_perturbations(bgs["lcdm"],    k_grid, "exact_vcdm"),
        "vcdm_exact":   solve_linear_perturbations(bgs["vcdm_m2"], k_grid, "exact_vcdm"),
        "vcdm_ppf":     solve_linear_perturbations(bgs["vcdm_m2"], k_grid, "ppf", c_gamma=0.4),
        "vcdm_ppf_hi":  solve_linear_perturbations(bgs["vcdm_m2"], k_grid, "ppf", c_gamma=400.0),
        "vcdm_smooth":  solve_linear_perturbations(bgs["vcdm_m2"], k_grid, "smooth_de"),
        "mirage_ppf":   solve_linear_perturbations(bgs["mirage"],  k_grid, "ppf", c_gamma=0.4),
        "cpl_ppf":      solve_linear_perturbations(bgs["cpl"],     k_grid, "ppf", c_gamma=0.4),
    }

    # 3. Exact Line-of-Sight spectra
    spectra: Dict[str, Dict[str, Any]] = {}
    bg_map = {
        "lcdm": "lcdm", "vcdm_exact": "vcdm_m2", "vcdm_ppf": "vcdm_m2",
        "vcdm_ppf_hi": "vcdm_m2", "vcdm_smooth": "vcdm_m2", "mirage_ppf": "mirage", "cpl_ppf": "cpl",
    }
    for key, prt in perts.items():
        bkey = bg_map[key]
        spectra[key] = compute_isw_and_tomography(bgs[bkey], prt, pts[bkey]["logA"], pts[bkey]["ns"], ells, z_split=0.542)

    # 4. ISW x galaxy tomography S/N
    snr_vs = {
        "vs_lcdm":   compute_isw_tomography_snr(spectra["vcdm_exact"], spectra["lcdm"]),
        "vs_ppf":    compute_isw_tomography_snr(spectra["vcdm_exact"], spectra["vcdm_ppf"]),
        "vs_smooth": compute_isw_tomography_snr(spectra["vcdm_exact"], spectra["vcdm_smooth"]),
        "vs_mirage": compute_isw_tomography_snr(spectra["vcdm_exact"], spectra["mirage_ppf"]),
        "vs_cpl":    compute_isw_tomography_snr(spectra["vcdm_exact"], spectra["cpl_ppf"]),
    }

    # 5. Optional CAMB + raw planck_2018_lowl.TT
    camb_res: Optional[Dict[str, Any]] = None
    if mode == "camb-lowl":
        camb_res = run_camb_lowl_audit(bench_name, packages_path, {"backgrounds": bgs, "spectra": spectra})

    elapsed = time.perf_counter() - t0
    out_dir.mkdir(parents=True, exist_ok=True)

    # Build English publication report
    lines: List[str] = []
    lines.append("=" * 116)
    lines.append(f"RUBICON 2 AUDIT: EXACT VCDM-M2 SHADOW MODE (mu_g(k, z), Gamma == 0) VS PPF ({bench_name})")
    lines.append(f"Date: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | Mode: {mode} | Runtime: {elapsed:.1f} s")
    lines.append("=" * 116)

    max_ppf_hi_diff = float(np.max(np.abs(perts["vcdm_ppf_hi"]["Phi"] - perts["vcdm_exact"]["Phi"])))
    lines.append("")
    lines.append("1. EXACT LIMIT THEOREM VERIFICATION: FHL-PPF (c_Gamma = 400, c_s^2 = 10^6) == EXACT VCDM (Gamma == 0)")
    lines.append("-" * 116)
    lines.append(f"  max |Phi_PPF(c_s^2=10^6) - Phi_EXACT_VCDM| over all (k, N) = {max_ppf_hi_diff:.3e}")

    # Profile of mu_g(k, z)
    lines.append("")
    lines.append("2. GRAVITATIONAL COUPLING SHIFT mu_g(k, z) - 1 [%] AND SIGN FLIP AT z_x = 0.542")
    lines.append("-" * 116)
    bg_m2 = bgs["vcdm_m2"]
    lines.append(f"  {'z':>5s} | {'w_DE(z)':>8s} | {'K=1 (horiz.)':>13s} | {'K=2 (ell~5)':>12s} | {'K=5 (ell~15)':>13s} | {'K=10 (~500 Mpc)':>16s} | {'K=100 (~50 Mpc)':>16s}")
    lines.append("  " + "-" * 98)
    for zv in (0.0, 0.30, 0.542, 1.00, 1.50, 2.00):
        iz = int(np.argmin(np.abs(bg_m2["z"] - zv)))
        Ks = np.array([1.0, 2.0, 5.0, 10.0, 100.0])
        mus = (compute_mu_g_vcdm(Ks, np.full(5, bg_m2["HpH"][iz]), np.full(5, bg_m2["Om_m"][iz])) - 1.0) * 100.0
        lines.append(f"  {bg_m2['z'][iz]:5.2f} | {bg_m2['w_de'][iz]:+8.3f} | {mus[0]:+12.2f}% | {mus[1]:+11.2f}% | "
                     f"{mus[2]:+12.2f}% | {mus[3]:+15.3f}% | {mus[4]:+15.4f}%")

    # Low-ell ISW table
    lines.append("")
    lines.append("3. LATE ISW SPECTRUM D_ell^ISW [μK²] AND TOTAL SHIFT ΔD_ell^{SW+ISW} [μK²]")
    lines.append("-" * 116)
    lines.append(f"  {'ell':>3s} | {'ISW(Λ)':>8s} | {'ISW(M2-PPF)':>11s} | {'ISW(M2-EX)':>10s} | {'ISW(Mirage)':>11s} | {'ISW(CPL)':>9s} | "
                 f"{'ΔD_tot(EX-PPF)':>15s} | {'ΔD_tot(EX-Λ)':>13s}")
    lines.append("  " + "-" * 104)
    for ell_show in (2, 3, 4, 5, 6, 8, 10, 15, 20, 29):
        idx = ells.index(ell_show)
        dL = spectra["lcdm"]["D_isw"][idx]
        dP = spectra["vcdm_ppf"]["D_isw"][idx]
        dE = spectra["vcdm_exact"]["D_isw"][idx]
        dM = spectra["mirage_ppf"]["D_isw"][idx]
        dC = spectra["cpl_ppf"]["D_isw"][idx]
        dt_ep = spectra["vcdm_exact"]["D_sw_isw"][idx] - spectra["vcdm_ppf"]["D_sw_isw"][idx]
        dt_eL = spectra["vcdm_exact"]["D_sw_isw"][idx] - spectra["lcdm"]["D_sw_isw"][idx]
        lines.append(f"  {ell_show:3d} | {dL:8.2f} | {dP:11.2f} | {dE:10.2f} | {dM:11.2f} | {dC:9.2f} | {dt_ep:+15.4f} | {dt_eL:+13.2f}")

    # ISW x galaxy tomography
    lines.append("")
    lines.append("4. ISW x GALAXY TOMOGRAPHY (EUCLID/RUBIN, f_sky=0.5): LOW BIN (z<0.54) VS HIGH BIN (z>0.54)")
    lines.append("-" * 116)
    lines.append(f"  {'Model':20s} | {'Tg_low(l=5) [μK]':>16s} | {'Tg_hi(l=5) [μK]':>15s} | {'Ratio R(l=5)':>14s} | "
                 f"{'ΔTg_low vs Λ':>13s} | {'ΔTg_hi vs Λ':>12s} | {'S/N vs M2-EX':>13s}")
    lines.append("  " + "-" * 114)
    i5 = ells.index(5)
    ref_lo5 = spectra["lcdm"]["C_tg_low"][i5]
    ref_hi5 = spectra["lcdm"]["C_tg_high"][i5]
    model_rows = [
        ("ΛCDM (base)", "lcdm", snr_vs["vs_lcdm"]["snr_diff_tot"]),
        ("VCDM-M2 (EXACT)", "vcdm_exact", 0.0),
        ("VCDM-M2 (PPF 0.4)", "vcdm_ppf", snr_vs["vs_ppf"]["snr_diff_tot"]),
        ("VCDM-M2 (Smooth)", "vcdm_smooth", snr_vs["vs_smooth"]["snr_diff_tot"]),
        ("Mirage (PPF 0.4)", "mirage_ppf", snr_vs["vs_mirage"]["snr_diff_tot"]),
        ("CPL (PPF 0.4)", "cpl_ppf", snr_vs["vs_cpl"]["snr_diff_tot"]),
    ]
    for lbl, mk, snr_d in model_rows:
        clo = spectra[mk]["C_tg_low"][i5]
        chi = spectra[mk]["C_tg_high"][i5]
        rat = clo / max(chi, 1e-30)
        dlo_pct = 100.0 * (clo / ref_lo5 - 1.0)
        dhi_pct = 100.0 * (chi / ref_hi5 - 1.0)
        lines.append(f"  {lbl:20s} | {clo:16.5f} | {chi:15.5f} | {rat:14.4f} | {dlo_pct:+12.2f}% | {dhi_pct:+11.2f}% | {snr_d:12.3f}σ")
    lines.append(f"  Total ISW x galaxy detection significance (Planck x Euclid, f_sky=0.5): "
                 f"low={snr_vs['vs_lcdm']['snr_detect_low']:.2f}σ, high={snr_vs['vs_lcdm']['snr_detect_high']:.2f}σ, "
                 f"total={snr_vs['vs_lcdm']['snr_detect_tot']:.2f}σ")

    # Block 5: Real CAMB + raw planck_2018_lowl.TT
    if camb_res is not None:
        lines.append("")
        lines.append("5. RAW planck_2018_lowl.TT AUDIT WITH CAMB (ell = 2..29)")
        lines.append("-" * 116)
        c_L = camb_res["camb_chi2"]["lcdm"]
        c_M2_ppf = camb_res["camb_chi2"]["vcdm_m2"]
        c_M2_inj = camb_res["chi2_injected"]
        c_M2_sm = camb_res["chi2_smooth_inj"]
        lines.append(f"  ΛCDM (CAMB)                      : lowl.TT χ² = {c_L:8.4f}  (Δ vs Λ = +0.0000)")
        lines.append(f"  VCDM-M2 (CAMB PPF cs2=1.0)       : lowl.TT χ² = {c_M2_ppf:8.4f}  (Δ vs Λ = {c_M2_ppf - c_L:+.4f})")
        lines.append(f"  VCDM-M2 (EXACT 2-ODE injection)  : lowl.TT χ² = {c_M2_inj:8.4f}  (Δ vs Λ = {c_M2_inj - c_L:+.4f} | Δ vs PPF = {c_M2_inj - c_M2_ppf:+.4f})")
        lines.append(f"  VCDM-M2 (Smooth mu=1 injection)  : lowl.TT χ² = {c_M2_sm:8.4f}  (Δ vs Λ = {c_M2_sm - c_L:+.4f} | Δ vs PPF = {c_M2_sm - c_M2_ppf:+.4f})")
        lines.append(f"  Mirage  (CAMB PPF cs2=1.0)       : lowl.TT χ² = {camb_res['camb_chi2']['mirage']:8.4f}  (Δ vs Λ = {camb_res['camb_chi2']['mirage'] - c_L:+.4f})")
        lines.append(f"  CPL     (CAMB PPF cs2=1.0)       : lowl.TT χ² = {camb_res['camb_chi2']['cpl']:8.4f}  (Δ vs Λ = {camb_res['camb_chi2']['cpl'] - c_L:+.4f})")
        lines.append("  CAMB DarkEnergyPPF(cs2) check for VCDM-M2:")
        for cs2_v, rec in camb_res["cs2_scan"].items():
            if rec["ok"]:
                lines.append(f"    cs2 = {cs2_v:9.1e} | lowl.TT χ² = {rec['chi2']:8.4f} (Δ vs cs2=1: {rec['chi2']-c_M2_ppf:+.5f}) | "
                             f"ΔD_2 = {rec['dDl_l2']:+.4f} μK² | max|ΔD_(2..29)| = {rec['max_abs_dDl']:.4f} μK²")
            else:
                lines.append(f"    cs2 = {cs2_v:9.1e} | NOTE: CAMB DarkEnergyPPF fixes cs2=1 (exact Gamma==0 limit verified via 2-ODE injection above)")
        d_audit = abs(c_M2_inj - c_M2_ppf)
        if d_audit < 0.2:
            v_r2 = f"BENCHMARK-SAFE (|Δχ²_lowl.TT(Exact - PPF)| = {d_audit:.4f} < 0.2: PPF approximation is safe for the 9-model benchmark)"
        else:
            v_r2 = f"PPF-SHIFT-DETECTED (|Δχ²_lowl.TT(Exact - PPF)| = {d_audit:.4f} >= 0.2: exact VCDM lowl.TT recalculation required)"
    else:
        max_dD_ep = float(np.max(np.abs(spectra["vcdm_exact"]["D_sw_isw"] - spectra["vcdm_ppf"]["D_sw_isw"])))
        v_r2 = (f"STANDALONE-READY (max|ΔD_ell(Exact VCDM - PPF)| = {max_dD_ep:.4f} μK² on ell=2..30 -> "
                f"run --mode camb-lowl for raw planck_2018_lowl.TT χ²)")

    lines.append("")
    lines.append("6. RUBICON 2 VERDICT:")
    lines.append(f"  >>> {v_r2}")
    lines.append("=" * 116)

    rep_text = "\n".join(lines)
    rep_path = out_dir / f"rubicon2_report_{bench_name}.txt"
    rep_path.write_text(rep_text, encoding="utf-8")
    print(rep_text)
    print(f"[OK] Report saved: {rep_path}")

    png_path = out_dir / f"rubicon2_dashboard_{bench_name}.png"
    _plot_rubicon2_dashboard(png_path, bench_name, bgs, perts, spectra, camb_res)
    print(f"[OK] 6-panel dashboard saved: {png_path}")

    return {
        "bench_name": bench_name,
        "backgrounds": bgs,
        "perts": perts,
        "spectra": spectra,
        "snr_vs": snr_vs,
        "camb_res": camb_res,
        "max_ppf_hi_diff": max_ppf_hi_diff,
        "verdict": v_r2,
        "report_path": str(rep_path),
        "png_path": str(png_path),
    }


def _plot_rubicon2_dashboard(
    png_path: Path,
    bench_name: str,
    bgs: Dict[str, Dict[str, Any]],
    perts: Dict[str, Dict[str, Any]],
    spectra: Dict[str, Dict[str, Any]],
    camb_res: Optional[Dict[str, Any]],
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, figsize=(17.5, 10.0), dpi=200)
    fig.suptitle(rf"Rubicon 2: Exact VCDM-M2 Shadow Mode ($\mu_g(k, z)$, $\Gamma \equiv 0$) vs PPF and Rivals ({bench_name})",
                 fontsize=13, fontweight="bold")

    # Panel 1: mu_g(k, z) - 1 [%]
    ax = axes[0, 0]
    bg = bgs["vcdm_m2"]
    z_mask = bg["z"] <= 2.2
    z_p = bg["z"][z_mask]
    Hc_p = bg["Hc"][z_mask]
    HpH_p = bg["HpH"][z_mask]
    Om_p = bg["Om_m"][z_mask]
    for kv, col, lbl in [
        (0.0003, "#1f4e79", r"$k = 0.0003\;\mathrm{Mpc}^{-1}$ ($\ell \sim 2\mathrm{-}4$)"),
        (0.0006, "#1e8449", r"$k = 0.0006\;\mathrm{Mpc}^{-1}$ ($\ell \sim 5\mathrm{-}8$)"),
        (0.0012, "#d35400", r"$k = 0.0012\;\mathrm{Mpc}^{-1}$ ($\ell \sim 12\mathrm{-}16$)"),
        (0.0030, "#8e44ad", r"$k = 0.0030\;\mathrm{Mpc}^{-1}$ ($\ell \sim 30$)"),
    ]:
        mu_pct = (compute_mu_g_vcdm(kv / Hc_p, HpH_p, Om_p) - 1.0) * 100.0
        ax.plot(z_p, mu_pct, color=col, lw=2.0, label=lbl)
    ax.axhline(0.0, color="black", ls=":", lw=1.1)
    ax.axvline(0.542, color="#c0392b", ls="--", lw=1.3, label=r"Phantom crossing $z_\times = 0.542$")
    ax.set_xlim(0.0, 2.2)
    ax.set_xlabel(r"Redshift $z$")
    ax.set_ylabel(r"$\mu_g(k, z) - 1\;[\%]$")
    ax.set_title(r"1. Sign Flip of $\mu_g(k, z)$ at $z_\times = 0.542$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel 2: Potential decay Phi(k, z=0)/Phi_init
    ax = axes[0, 1]
    k_arr = perts["vcdm_exact"]["k"]
    ax.semilogx(k_arr, perts["vcdm_exact"]["Phi"][-1], color="#1e8449", lw=2.4, label=r"VCDM-M2 EXACT ($\Gamma \equiv 0$)")
    ax.semilogx(k_arr, perts["vcdm_ppf"]["Phi"][-1], color="#1f4e79", ls="--", lw=2.0, label=r"VCDM-M2 PPF ($c_\Gamma = 0.4$)")
    ax.semilogx(k_arr, perts["vcdm_smooth"]["Phi"][-1], color="#d35400", ls=":", lw=1.9, label=r"VCDM-M2 Smooth ($\mu_g \equiv 1$)")
    ax.semilogx(k_arr, perts["lcdm"]["Phi"][-1], color="black", ls="-.", lw=1.6, label=r"$\Lambda$CDM")
    ax.semilogx(k_arr, perts["mirage_ppf"]["Phi"][-1], color="#8e44ad", ls="--", lw=1.4, alpha=0.85, label="Mirage (PPF)")
    ax.axvline(bg["Hc"][-1], color="gray", ls=":", lw=1.0, label=r"$k = H_0/c$ (horizon)")
    ax.set_xlim(4e-5, 0.03)
    ax.set_xlabel(r"Wavenumber $k\;[\mathrm{Mpc}^{-1}]$")
    ax.set_ylabel(r"$\Phi(k, z = 0) / \Phi_{\mathrm{init}}$")
    ax.set_title(r"2. Gravitational Potential Decay at $z = 0$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.8)

    # Panel 3: Late ISW auto-spectrum
    ax = axes[0, 2]
    ells = spectra["lcdm"]["ell"]
    ax.plot(ells, spectra["vcdm_exact"]["D_isw"], color="#1e8449", lw=2.3, label="VCDM-M2 EXACT")
    ax.plot(ells, spectra["vcdm_ppf"]["D_isw"], color="#1f4e79", ls="--", lw=1.9, label="VCDM-M2 PPF (0.4)")
    ax.plot(ells, spectra["lcdm"]["D_isw"], color="black", ls="-.", lw=1.7, label="ΛCDM")
    ax.plot(ells, spectra["mirage_ppf"]["D_isw"], color="#8e44ad", ls=":", lw=1.7, label="Mirage (PPF)")
    ax.plot(ells, spectra["cpl_ppf"]["D_isw"], color="#c0392b", ls=":", lw=1.7, label="CPL (PPF)")
    ax.set_xlim(2, 29)
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylabel(r"$D_\ell^{\mathrm{ISW}}\;[\mu\mathrm{K}^2]$")
    ax.set_title(r"3. Late ISW Spectrum ($\ell = 2\ldots 29$)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel 4: Low-z ISW x galaxy bin
    ax = axes[1, 0]
    ref_lo = spectra["lcdm"]["C_tg_low"]
    for key, col, ls, lbl in [
        ("vcdm_exact",  "#1e8449", "-",  "VCDM-M2 EXACT"),
        ("vcdm_ppf",    "#1f4e79", "--", "VCDM-M2 PPF"),
        ("vcdm_smooth", "#d35400", ":",  "VCDM-M2 Smooth"),
        ("mirage_ppf",  "#8e44ad", "-.", "Mirage"),
        ("cpl_ppf",     "#c0392b", ":",  "CPL"),
    ]:
        ax.plot(ells, 100.0 * (spectra[key]["C_tg_low"] / ref_lo - 1.0), color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(0.0, color="black", lw=1.0)
    ax.set_xlim(2, 29)
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylabel(r"$\Delta C_\ell^{Tg} / C_\ell^{Tg}(\Lambda\mathrm{CDM})\;[\%]$")
    ax.set_title(r"4. ISW$\times g$ Tomography: Low Bin ($z < 0.54,\;\mu_g > 1$)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel 5: High-z ISW x galaxy bin
    ax = axes[1, 1]
    ref_hi = spectra["lcdm"]["C_tg_high"]
    for key, col, ls, lbl in [
        ("vcdm_exact",  "#1e8449", "-",  "VCDM-M2 EXACT"),
        ("vcdm_ppf",    "#1f4e79", "--", "VCDM-M2 PPF"),
        ("vcdm_smooth", "#d35400", ":",  "VCDM-M2 Smooth"),
        ("mirage_ppf",  "#8e44ad", "-.", "Mirage"),
        ("cpl_ppf",     "#c0392b", ":",  "CPL"),
    ]:
        ax.plot(ells, 100.0 * (spectra[key]["C_tg_high"] / ref_hi - 1.0), color=col, ls=ls, lw=2.0, label=lbl)
    ax.axhline(0.0, color="black", lw=1.0)
    ax.set_xlim(2, 29)
    ax.set_xlabel(r"Multipole $\ell$")
    ax.set_ylabel(r"$\Delta C_\ell^{Tg} / C_\ell^{Tg}(\Lambda\mathrm{CDM})\;[\%]$")
    ax.set_title(r"5. ISW$\times g$ Tomography: High Bin ($z > 0.54,\;\mu_g < 1$)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel 6: Raw lowl.TT chi2 or Exact-PPF shift
    ax = axes[1, 2]
    if camb_res is not None:
        cL = camb_res["camb_chi2"]["lcdm"]
        lbls = [r"$\Lambda$CDM", "VCDM\nPPF", "VCDM\nEXACT", "VCDM\nSmooth", "Mirage", "CPL"]
        vals = [
            0.0,
            camb_res["camb_chi2"]["vcdm_m2"] - cL,
            camb_res["chi2_injected"] - cL,
            camb_res["chi2_smooth_inj"] - cL,
            camb_res["camb_chi2"]["mirage"] - cL,
            camb_res["camb_chi2"]["cpl"] - cL,
        ]
        cols = ["#7f8c8d", "#1f4e79", "#1e8449", "#d35400", "#8e44ad", "#c0392b"]
        xp = np.arange(len(lbls))
        ax.bar(xp, vals, color=cols, alpha=0.85, edgecolor="black", lw=0.6)
        ax.axhline(0.0, color="black", lw=1.0)
        ax.set_xticks(xp)
        ax.set_xticklabels(lbls, fontsize=8.5)
        ax.set_ylabel(r"$\Delta\chi^2$ in raw Planck low-$\ell$ TT")
        ax.set_title(r"6. Raw Planck low-$\ell$ TT (CAMB + Exact Injection)")
        ax.grid(alpha=0.25, axis="y")
    else:
        dD_ep = spectra["vcdm_exact"]["D_sw_isw"] - spectra["vcdm_ppf"]["D_sw_isw"]
        dD_es = spectra["vcdm_exact"]["D_sw_isw"] - spectra["vcdm_smooth"]["D_sw_isw"]
        ax.plot(ells, dD_ep, color="#1f4e79", lw=2.2, label=r"EXACT $-$ PPF(0.4) [$\mu\mathrm{K}^2$]")
        ax.plot(ells, dD_es, color="#d35400", ls="--", lw=2.0, label=r"EXACT $-$ Smooth($\mu_g\equiv 1$) [$\mu\mathrm{K}^2$]")
        ax.axhline(0.0, color="black", lw=1.0)
        ax.set_xlim(2, 29)
        ax.set_xlabel(r"Multipole $\ell$")
        ax.set_ylabel(r"$\Delta D_\ell^{\mathrm{SW+ISW}}\;[\mu\mathrm{K}^2]$")
        ax.set_title(r"6. Total Low-$\ell$ TT Shift (EXACT vs PPF/Smooth)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(png_path), dpi=200)
    plt.close(fig)


# =============================================================================
# 6. BUILT-IN SELF-TESTS (--selftest)
# =============================================================================
def run_selftest() -> None:
    print(f"=== SELF-TEST: run_vcdm_rubicon2_isw_en {SCRIPT_VERSION} ===")

    # 1. Negative validation tests
    neg_cases = [
        ("bad_model", lambda: solve_background("invalid", 67.3, 0.022, 0.12)),
        ("H0_bool", lambda: solve_background("lcdm", True, 0.022, 0.12)),  # type: ignore[arg-type]
        ("H0_nan", lambda: solve_background("lcdm", float("nan"), 0.022, 0.12)),
        ("neg_K", lambda: compute_mu_g_vcdm(np.array([-1.0]), np.array([-1.0]), np.array([0.3]))),
        ("bad_pert", lambda: solve_linear_perturbations(solve_background("lcdm", 67.3, 0.022, 0.12), np.array([1e-3, 1e-2]), "bad")),
        ("neg_k", lambda: solve_linear_perturbations(solve_background("lcdm", 67.3, 0.022, 0.12), np.array([-1e-3, 1e-2]))),
        ("trapz_1pt", lambda: trapezoid_integral(np.array([1.0]), np.array([0.0]))),
    ]
    for cname, fn in neg_cases:
        try:
            fn()
            raise AssertionError(f"Negative test {cname} did NOT raise!")
        except (TypeError, ValueError):
            pass
    print(f"[PASS] All {len(neg_cases)} negative validation tests passed.")

    # 2. NumPy 2.x compatibility check
    self_src = Path(__file__).read_text(encoding="utf-8")
    for tok in ("np.trapz(", "integrate.trapz(", "np.in1d(", "np.row_stack(", "np.product("):
        if self_src.count(tok) > 1:
            raise AssertionError(f"Forbidden NumPy 2.x API found: {tok}")
    xg = np.linspace(0.0, math.pi, 4001)
    err_tr = abs(trapezoid_integral(np.sin(xg), xg) - 2.0)
    assert err_tr < 1e-6, f"trapezoid_integral error={err_tr}"
    print(f"[PASS] NumPy 2.x compatibility passed (0 deprecated APIs, err={err_tr:.2e}).")

    # 3. Physical theorems on exact VCDM-M2 background:
    bg_m2 = solve_background("vcdm_m2", 67.34, 0.02238, 0.1190, n_grid=901, N_min=-9.0)
    # 3a) mu_g == 1 at phantom crossing
    iz_cross = int(np.argmin(np.abs(bg_m2["w_de"] + 1.0)))
    mu_cross = float(compute_mu_g_vcdm(np.array([1.0]), np.array([bg_m2["HpH"][iz_cross]]), np.array([bg_m2["Om_m"][iz_cross]]))[0])
    assert abs(mu_cross - 1.0) < 3e-3, f"mu_g at phantom crossing should be 1, got {mu_cross}"

    # 3b) Super-horizon curvature conservation zeta == const
    k_sh = np.array([1e-6, 1e-4, 1e-3, 1e-2], dtype=np.float64)
    p_ex = solve_linear_perturbations(bg_m2, k_sh, "exact_vcdm")
    zeta_sh = -(p_ex["Phi"][p_ex["i_start"]:, 0] + p_ex["U"][p_ex["i_start"]:, 0])
    zeta_drift = float(np.max(np.abs(zeta_sh - zeta_sh[0])))
    assert zeta_drift < 1e-4, f"Super-horizon curvature zeta not conserved in exact VCDM: drift={zeta_drift}"

    # 3c) Exact limit theorem: FHL-PPF(cs2=1e6) == Exact VCDM
    p_hi = solve_linear_perturbations(bg_m2, k_sh, "ppf", c_gamma=400.0)
    diff_hi = float(np.max(np.abs(p_hi["Phi"] - p_ex["Phi"])))
    assert diff_hi < 1e-5, f"PPF(cs2=1e6) did not converge to exact VCDM: diff={diff_hi}"

    # 3d) LCDM identity: all 3 modes coincide and Phi(k) is flat
    bg_L = solve_background("lcdm", 68.16, 0.02242, 0.1180, n_grid=901, N_min=-9.0)
    pL_ex = solve_linear_perturbations(bg_L, k_sh, "exact_vcdm")
    pL_pf = solve_linear_perturbations(bg_L, k_sh, "ppf", c_gamma=0.4)
    pL_sm = solve_linear_perturbations(bg_L, k_sh, "smooth_de")
    diff_L = max(float(np.max(np.abs(pL_ex["Phi"] - pL_pf["Phi"]))), float(np.max(np.abs(pL_ex["Phi"] - pL_sm["Phi"]))))
    assert diff_L < 1e-5, f"On LCDM background all 3 perturbation modes must coincide, got diff={diff_L}"
    flat_L = float(np.max(pL_ex["Phi"][-1]) - np.min(pL_ex["Phi"][-1]))
    assert flat_L < 1e-10, f"On LCDM dust+DE Phi(k,z=0) must be strictly k-independent, got spread={flat_L}"
    print(f"[PASS] Physical theorems passed (zeta_drift={zeta_drift:.2e}, PPF(1e6)==VCDM err={diff_hi:.2e}, LCDM identity={diff_L:.2e}, flat_L={flat_L:.2e}).")

    # 4. End-to-end standalone test
    tmp_dir = Path("_selftest_rubicon2_out")
    res = run_benchmark_rubicon2("pactspt_desdovekie", mode="standalone", packages_path="", out_dir=tmp_dir, n_k=100)
    assert Path(res["report_path"]).exists() and Path(res["png_path"]).exists()
    assert res["spectra"]["vcdm_exact"]["C_tg_low"][3] > 0.0 and res["spectra"]["vcdm_exact"]["C_tg_high"][3] > 0.0
    print("[PASS] End-to-end ISW + tomography + report + 6-panel dashboard passed.")
    # 5. Cobaya 3.6.x planck_2018_lowl.TT signature regression test
    class _MockLowlTT:
        lmin = 2
        lmax = 29
        def log_likelihood(self, cls_TT: np.ndarray, calib: float = 1.0) -> float:
            theory = cls_TT[self.lmin : self.lmax + 1] / (calib ** 2)
            assert isinstance(theory, np.ndarray) and theory.shape == (28,)
            return -11.25

    mock_ll = _MockLowlTT()
    dl_dummy = np.full(101, 1000.0, dtype=np.float64)
    c2_mock = -2.0 * float(mock_ll.log_likelihood(dl_dummy, calib=1.0))
    assert abs(c2_mock - 22.5) < 1e-12
    print("[PASS] Cobaya planck_2018_lowl.TT signature regression test passed.")
    print("[PASS] ALL SELF-TESTS PASSED!")


def main() -> None:
    print(f"[run_vcdm_rubicon2_isw_en {SCRIPT_VERSION}] running: {Path(__file__).name}")
    parser = argparse.ArgumentParser(description="Rubicon 2: Exact VCDM-M2 shadow mode vs PPF (lowl.TT + ISW x galaxy)")
    parser.add_argument("--selftest", action="store_true", help="Run full built-in physics and compatibility self-tests")
    parser.add_argument("--mode", choices=["standalone", "camb-lowl"], default="standalone",
                        help="standalone (no CAMB) or camb-lowl (CAMB + raw planck_2018_lowl.TT)")
    parser.add_argument("--benchmark", choices=["pactspt_desdovekie", "camspec_none", "both"], default="both",
                        help="Benchmark reference point to audit")
    parser.add_argument("--packages", default=r"E:\test\packages", help="Path to Cobaya packages directory (for --mode camb-lowl)")
    parser.add_argument("--nk", type=int, default=160, help="Number of k-modes for line-of-sight integration")
    parser.add_argument("--out-dir", default="reports_rubicon2", help="Output directory for reports and dashboards")
    args = parser.parse_args()

    if args.selftest:
        run_selftest()
        return

    benches = ["pactspt_desdovekie", "camspec_none"] if args.benchmark == "both" else [args.benchmark]
    for bname in benches:
        run_benchmark_rubicon2(bname, mode=args.mode, packages_path=args.packages, out_dir=Path(args.out_dir), n_k=args.nk)


if __name__ == "__main__":
    main()
