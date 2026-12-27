# -*- coding: utf-8 -*-
r"""
run_vcdm_torture_test_en.py (v1.1.1-en) — 5-Strike Stress Test for VCDM-M2 (C++17)
================================================================================
Falsification-driven stress test attempting to break VCDM-M2 (q=4, m=1, f_dyn=1)
along 5 independent axes:
  STRIKE 1 : All 5 SN Ia catalogs (none, pantheonplus, desdovekie, desy5, union3)
             + 8-start Powell/Nelder-Mead optimization of Strong Rivals (LCDM, wCDM, CPL, BA, VCDM).
  STRIKE 2 : 2D (q, m) exponent test in Omega_DE ~ R_H^(q-1) * (dR_H/dt)^m (5D adaptive C++ MCMC)
             — checks whether (4, 1) is isolated or lies on a degeneracy ridge (q - m ~ 3).
  STRIKE 3 : Bare cosmological constant test (VCDM-M2 + Lambda_0, f_dyn in [0, 1.8])
             — tests LCDM (f=0), 50/50 mix (f=0.5), pure M2 (f=1), and AdS vacuum (f>1).
  STRIKE 4 : DESI DR2 Jackknife (Leave-One-z-Bin-Out with exact covariance marginalization)
             — ensures q = 4 does not hinge on a single outlier redshift bin.
  STRIKE 5 : Late Universe WITHOUT CMB (DESI DR2 + SN + BBN prior ombh2 = 0.02218 +- 0.00055)
             — tests whether q ~ 4 survives without Planck CMB distance priors.

USAGE:
  python run_vcdm_torture_test_en.py --selftest
  python run_vcdm_torture_test_en.py --threads 1 --packages ./packages
"""

from __future__ import annotations

import argparse
import ctypes
import datetime
import hashlib
import math
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple


def _early_set_threads() -> None:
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
from scipy.optimize import minimize

SCRIPT_VERSION = "v1.1.1-en"
DEFAULT_CPP_SOURCE = '// =============================================================================\n// vcdm_torture_engine.cpp — C++17 engine for the 5-strike VCDM-M2 stress test\n// =============================================================================\n// Unified generalized VCDM-M(q, m, f_dyn) law:\n//   E^2(N) = base(N) + Ol0 * [ (1 - f_dyn) + v(N) ]\n//   v\'(N)  = src(N) - kappa * E(N)^(2 + (q - 3)/m) * v(N)^(1/m),   v(0) = f_dyn\n// where:\n//   (q=4, m=1, f_dyn=1)  ->  exact 0-parameter VCDM-M2 (zero bare Lambda_0)\n//   (q=free, m=1, f=1)   ->  1D integer-exponent q test\n//   (q=free, m=free, f=1)->  2D (q, m) stress test: Omega_DE ~ R_H^(q-1)*(dR_H/dt)^m\n//   (q=4, m=1, f=free)   ->  bare Lambda_0 + VCDM-M2 mixture test (f=0 -> LCDM)\n//\n// Strong Rivals in the same C++ kernel:\n//   mode = 0 : VCDM-M(q, m, f_dyn)  [p1=q, p2=m, p3=f_dyn]\n//   mode = 1 : LCDM\n//   mode = 2 : CPL                  [p1=w0, p2=wa]\n//   mode = 3 : wCDM                 [p1=w0]\n//   mode = 4 : Barboza-Alcaniz (BA) [p1=w0, p2=wa]\n//\n// [USER C++ HOOK]: edit user_qm_damping() below to test alternative laws.\n// =============================================================================\n\n#include <cmath>\n#include <cstdint>\n#include <algorithm>\n#include <vector>\n#include <random>\n#include <limits>\n\n#ifdef _WIN32\n  #define API_EXPORT extern "C" __declspec(dllexport)\n#else\n  #define API_EXPORT extern "C" __attribute__((visibility("default")))\n#endif\n\nnamespace vcdm_t {\n\nstatic constexpr double PI_VAL       = 3.14159265358979323846;\nstatic constexpr double C_KMS        = 299792.458;\nstatic constexpr double OM_GAMMA_H2  = 2.47282e-5;\nstatic constexpr double NEFF_TOTAL   = 3.044;\nstatic constexpr double N_MASSIVE    = 1.0112;\nstatic constexpr double N_MASSLESS   = NEFF_TOTAL - N_MASSIVE;\nstatic constexpr double FERMI_FACTOR = 0.22710731766023898;\nstatic constexpr double T_NU0_EV     = 0.00016810634635977889;\n\n// [USER C++ HOOK]: F(E^2, q, m) = (E^2)^(1 + (q-3)/(2m))\ninline void user_qm_damping(double E2, double q, double m, double& FE, double& dFE_dE2) {\n    if (m == 1.0 && q == 4.0) {\n        const double E = std::sqrt(E2);\n        FE      = E2 * E;\n        dFE_dE2 = 1.5 * E;\n        return;\n    }\n    const double half_ex = 1.0 + 0.5 * (q - 3.0) / m;\n    FE      = std::pow(E2, half_ex);\n    dFE_dE2 = half_ex * FE / E2;\n}\n\nstatic constexpr int GL_N = 24;\nstatic constexpr double GL_X[GL_N] = {\n    0.0024063900660098, 0.0126357219853709, 0.0308627241078602, 0.0567921549940748,\n    0.0899990071248105, 0.1299379039239200, 0.1759531736932404, 0.2272892644496507,\n    0.2831032461489143, 0.3424786599710808, 0.4044405664974612, 0.4679715536500552,\n    0.5320284463499448, 0.5955594335025388, 0.6575213400289192, 0.7168967538510857,\n    0.7727107355503493, 0.8240468263067596, 0.8700620960760800, 0.9100009928751895,\n    0.9432078450059252, 0.9691372758921398, 0.9873642780146291, 0.9975936099339902\n};\nstatic constexpr double GL_W[GL_N] = {\n    0.0061706148999936, 0.0142656943144668, 0.0221387194087099, 0.0296492924577184,\n    0.0366732407055402, 0.0430950807659766, 0.0488093260520569, 0.0537221350579828,\n    0.0577528340268628, 0.0608352364639017, 0.0629187281734141, 0.0639690976733761,\n    0.0639690976733761, 0.0629187281734141, 0.0608352364639017, 0.0577528340268628,\n    0.0537221350579828, 0.0488093260520569, 0.0430950807659766, 0.0366732407055402,\n    0.0296492924577184, 0.0221387194087099, 0.0142656943144668, 0.0061706148999936\n};\n\ninline void neutrino_fd(double y, double& F_norm, double& three_w) {\n    if (y <= 1e-6) { F_norm = 1.0; three_w = 1.0; return; }\n    if (y > 200.0) {\n        const double inv_y2 = 1.0 / (y * y);\n        F_norm  = 0.317322003109 * y * (1.0 + 6.4697 * inv_y2);\n        three_w = 12.9394 * inv_y2;\n        return;\n    }\n    static constexpr double NORM_INV = 120.0 / (7.0 * 97.4090910340024372);\n    double I_rho = 0.0, I_3p = 0.0;\n    const double y2 = y * y;\n    for (int k = 0; k < GL_N; ++k) {\n        const double t   = GL_X[k];\n        const double omt = 1.0 - t;\n        const double x   = 6.0 * t / omt;\n        if (x > 60.0) continue;\n        const double jac = 6.0 / (omt * omt);\n        const double fd  = GL_W[k] * jac / (std::exp(x) + 1.0);\n        const double x2  = x * x;\n        const double ep  = std::sqrt(x2 + y2);\n        I_rho += fd * x2 * ep;\n        I_3p  += fd * (x2 * x2) / ep;\n    }\n    F_norm  = NORM_INV * I_rho;\n    three_w = (I_rho > 0.0) ? (I_3p / I_rho) : 0.0;\n}\n\nstruct GridCache {\n    int n_grid = 0;\n    double N_min = 0.0;\n    double mnu_eV = -1.0;\n    double dN = 0.0;\n    double y0 = 0.0;\n    double F0 = 1.0;\n    std::vector<double> N, a, am3, am4, F_nu, tw_nu;\n\n    void ensure(int n, double nmin, double mnu) {\n        if (n_grid == n && N_min == nmin && mnu_eV == mnu) return;\n        n_grid = n; N_min = nmin; mnu_eV = mnu;\n        dN = (0.0 - nmin) / static_cast<double>(n - 1);\n        y0 = mnu / T_NU0_EV;\n        double tw0 = 1.0;\n        neutrino_fd(y0, F0, tw0);\n        N.resize(n); a.resize(n); am3.resize(n); am4.resize(n);\n        F_nu.resize(n); tw_nu.resize(n);\n        for (int i = 0; i < n; ++i) {\n            const double Ni = nmin + i * dN;\n            const double ai = std::exp(Ni);\n            N[i]   = Ni;\n            a[i]   = ai;\n            am3[i] = std::exp(-3.0 * Ni);\n            am4[i] = am3[i] / ai;\n            neutrino_fd(y0 * ai, F_nu[i], tw_nu[i]);\n        }\n    }\n};\n\nstruct BgGrid {\n    int n;\n    double N_min, dN, Ol0, Om_tot, Om_bc, Om_gamma, Om_r_ml, Om_nu1_rel0, y0;\n    const std::vector<double>* N_ptr;\n    const std::vector<double>* a_ptr;\n    std::vector<double> base;\n    std::vector<double> src;\n};\n\ninline bool build_bg_grid(double H0, double ombh2, double omch2, double mnu_eV,\n                          int n_grid, double N_min, BgGrid& bg) {\n    if (H0 <= 25.0 || H0 >= 115.0 || ombh2 <= 0.005 || omch2 <= 0.02 || mnu_eV < 0.0 || n_grid < 101)\n        return false;\n    static thread_local GridCache cache;\n    cache.ensure(n_grid, N_min, mnu_eV);\n\n    const double h  = H0 / 100.0;\n    const double h2 = h * h;\n    bg.n     = n_grid;\n    bg.N_min = N_min;\n    bg.dN    = cache.dN;\n    bg.Om_bc = (ombh2 + omch2) / h2;\n    bg.Om_gamma = OM_GAMMA_H2 / h2;\n    bg.Om_r_ml  = bg.Om_gamma * (1.0 + FERMI_FACTOR * N_MASSLESS);\n    bg.Om_nu1_rel0 = bg.Om_gamma * FERMI_FACTOR * N_MASSIVE;\n    bg.y0    = cache.y0;\n    bg.N_ptr = &cache.N;\n    bg.a_ptr = &cache.a;\n\n    const double Om_nu0 = bg.Om_nu1_rel0 * cache.F0;\n    const double base0  = bg.Om_bc + bg.Om_r_ml + Om_nu0;\n    bg.Ol0 = 1.0 - base0;\n    if (bg.Ol0 <= 0.05 || bg.Ol0 >= 0.95) return false;\n    bg.Om_tot = bg.Om_bc + Om_nu0;\n\n    const double inv_Ol0 = 1.0 / bg.Ol0;\n    bg.base.resize(n_grid);\n    bg.src.resize(n_grid);\n\n    const double* am3 = cache.am3.data();\n    const double* am4 = cache.am4.data();\n    const double* Fnu = cache.F_nu.data();\n    const double* twn = cache.tw_nu.data();\n    double* b_out = bg.base.data();\n    double* s_out = bg.src.data();\n\n    for (int i = 0; i < n_grid; ++i) {\n        const double rm  = bg.Om_bc * am3[i];\n        const double rr  = bg.Om_r_ml * am4[i];\n        const double rnu = bg.Om_nu1_rel0 * am4[i] * Fnu[i];\n        b_out[i] = rm + rr + rnu;\n        s_out[i] = (3.0 * rm + 4.0 * rr + (3.0 + twn[i]) * rnu) * inv_Ol0;\n    }\n    return true;\n}\n\n// L-stable BDF-2 for v\'(N) = src(N) - kap * F(E^2, q, m) * v^(1/m), E^2 = base + Ol0*((1-f_dyn)+v)\ninline double integrate_v_end(const BgGrid& bg, double q, double m, double f_dyn, double kap,\n                              std::vector<double>* v_out = nullptr) {\n    const double dN    = bg.dN;\n    const double Ol0   = bg.Ol0;\n    const double bare  = Ol0 * (1.0 - f_dyn);\n    const double inv_m = 1.0 / m;\n    const bool m_is_one = (m == 1.0);\n    const int n        = bg.n;\n    const double* base = bg.base.data();\n    const double* src  = bg.src.data();\n\n    const double b0 = std::max(base[0] + bare, 1e-12);\n    double FE0, dFE0;\n    user_qm_damping(b0, q, m, FE0, dFE0);\n    const double ratio0 = src[0] / std::max(kap * FE0, 1e-300);\n    double v = m_is_one ? ratio0 : std::pow(ratio0, m);\n    if (!std::isfinite(v) || v > 10.0) v = std::max(f_dyn, 1e-6);\n    if (v < 1e-300) v = 1e-300;\n    for (int it = 0; it < 5; ++it) {\n        const double E2 = b0 + Ol0 * v;\n        if (E2 <= 1e-12) break;\n        user_qm_damping(E2, q, m, FE0, dFE0);\n        const double vp  = m_is_one ? v : std::pow(v, inv_m);\n        const double dvp = m_is_one ? 1.0 : (inv_m * vp / v);\n        const double g   = kap * FE0 * vp - src[0];\n        const double gp  = kap * (Ol0 * dFE0 * vp + FE0 * dvp);\n        if (gp <= 0.0 || !std::isfinite(gp)) break;\n        const double vnew = v - g / gp;\n        v = (vnew > 1e-300) ? vnew : 0.5 * v;\n    }\n\n    if (v_out) {\n        v_out->resize(n);\n        (*v_out)[0] = v;\n    }\n\n    double v_prev = v;\n    for (int i = 0; i < n - 1; ++i) {\n        const double b1      = base[i + 1] + bare;\n        const double s1      = src[i + 1];\n        const double coeff_r = (i == 0) ? dN : (2.0 / 3.0) * dN;\n        const double v_rhs   = (i == 0) ? v  : (4.0 / 3.0) * v - (1.0 / 3.0) * v_prev;\n\n        double v1 = std::max(v, 1e-300);\n        if (b1 > 1e-10) {\n            double Fg, dFg;\n            user_qm_damping(b1, q, m, Fg, dFg);\n            const double ratio_qs = s1 / std::max(kap * Fg, 1e-300);\n            const double v_qs = m_is_one ? ratio_qs : std::pow(ratio_qs, m);\n            if (std::isfinite(v_qs) && v_qs > 1e-300) {\n                const double stiff = m_is_one\n                    ? (coeff_r * kap * Fg)\n                    : (coeff_r * kap * Fg * inv_m * std::pow(v_qs, inv_m - 1.0));\n                if (stiff > 5.0) v1 = v_qs;\n            }\n        }\n        if (b1 + Ol0 * v1 <= 1e-8) {\n            v1 = std::max(v1, (1e-6 - b1) / Ol0);\n        }\n\n        for (int it = 0; it < 14; ++it) {\n            const double E2 = b1 + Ol0 * v1;\n            if (E2 <= 1e-12) {\n                v1 = (1e-6 - b1) / Ol0;\n                continue;\n            }\n            double FE, dFE;\n            user_qm_damping(E2, q, m, FE, dFE);\n            const double vp   = m_is_one ? v1 : std::pow(v1, inv_m);\n            const double dvp  = m_is_one ? 1.0 : (inv_m * vp / v1);\n            const double r1   = s1 - kap * FE * vp;\n            const double g    = v1 - v_rhs - coeff_r * r1;\n            const double dr1  = -kap * (Ol0 * dFE * vp + FE * dvp);\n            const double den  = 1.0 - coeff_r * dr1;\n            if (!std::isfinite(den) || den <= 0.0) return 1e8;\n            const double step = g / den;\n            double vnew = v1 - step;\n            if (vnew <= 0.0 || b1 + Ol0 * vnew <= 1e-12) {\n                vnew = 0.5 * (v1 + std::max(0.0, (1e-8 - b1) / Ol0));\n            }\n            v1 = std::max(vnew, 1e-300);\n            if (std::abs(step) <= 1e-11 * (1e-300 + v1)) break;\n        }\n        v_prev = v;\n        v = v1;\n        if (!std::isfinite(v) || v > 1e8) return 1e8;\n        if (v_out) (*v_out)[i + 1] = v;\n    }\n    return v - f_dyn;\n}\n\ninline bool solve_kappa_brent(const BgGrid& bg, double q, double m, double f_dyn, double& kap_out) {\n    double a = 0.1 / std::max(f_dyn, 0.05);\n    double b = 4.0 / std::max(f_dyn, 0.05);\n    double fa = integrate_v_end(bg, q, m, f_dyn, a);\n    double fb = integrate_v_end(bg, q, m, f_dyn, b);\n\n    for (int k = 0; k < 24 && fa < 0.0; ++k) { a *= 0.25; fa = integrate_v_end(bg, q, m, f_dyn, a); }\n    for (int k = 0; k < 24 && fb > 0.0; ++k) { b *= 3.0;  fb = integrate_v_end(bg, q, m, f_dyn, b); }\n    if (!std::isfinite(fa) || !std::isfinite(fb) || fa * fb > 0.0) return false;\n\n    double c = a, fc = fa;\n    double d = b - a, e = d;\n    for (int iter = 0; iter < 60; ++iter) {\n        if ((fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0)) {\n            c = a; fc = fa; d = e = b - a;\n        }\n        if (std::abs(fc) < std::abs(fb)) {\n            a = b; b = c; c = a;\n            fa = fb; fb = fc; fc = fa;\n        }\n        const double tol = 2e-11 * std::abs(b) + 1e-10;\n        const double xm  = 0.5 * (c - b);\n        if (std::abs(xm) <= tol || fb == 0.0) {\n            kap_out = b;\n            return true;\n        }\n        if (std::abs(e) >= tol && std::abs(fa) > std::abs(fb)) {\n            double s = fb / fa, p, qq;\n            if (a == c) {\n                p = 2.0 * xm * s; qq = 1.0 - s;\n            } else {\n                qq = fa / fc;\n                const double r = fb / fc;\n                p  = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));\n                qq = (qq - 1.0) * (r - 1.0) * (s - 1.0);\n            }\n            if (p > 0.0) qq = -qq;\n            p = std::abs(p);\n            if (2.0 * p < std::min(3.0 * xm * qq - std::abs(tol * qq), std::abs(e * qq))) {\n                e = d; d = p / qq;\n            } else {\n                d = xm; e = d;\n            }\n        } else {\n            d = xm; e = d;\n        }\n        a = b; fa = fb;\n        b += (std::abs(d) > tol) ? d : (xm > 0.0 ? tol : -tol);\n        fb = integrate_v_end(bg, q, m, f_dyn, b);\n    }\n    kap_out = b;\n    return std::abs(fb) < 1e-6;\n}\n\ninline double interp_uniform_N(const BgGrid& bg, const std::vector<double>& y, double N_val) {\n    if (N_val <= bg.N_min) return y.front();\n    if (N_val >= 0.0) return y.back();\n    const double pos = (N_val - bg.N_min) / bg.dN;\n    const int idx = std::min(bg.n - 2, std::max(0, static_cast<int>(pos)));\n    const double frac = pos - idx;\n    return y[idx] + frac * (y[idx + 1] - y[idx]);\n}\n\ninline double neutrino_F_fast(double y) {\n    if (y <= 1e-5) return 1.0;\n    if (y > 200.0) return 0.317322003109 * y * (1.0 + 6.4697 / (y * y));\n    double F = 1.0, tw = 1.0;\n    neutrino_fd(y, F, tw);\n    return F;\n}\n\ninline double compute_rs_Mpc(const BgGrid& bg, const std::vector<double>* u_arr,\n                             double H0, double ombh2, double z_lim) {\n    const double R_coeff = (3.0 * ombh2) / (4.0 * OM_GAMMA_H2);\n    const double N_lo = -20.0;\n    const double N_hi = -std::log(1.0 + z_lim);\n    constexpr int SUBS = 2;\n    const double sub_len = (N_hi - N_lo) / SUBS;\n    double integral = 0.0;\n    for (int s = 0; s < SUBS; ++s) {\n        const double a0 = N_lo + s * sub_len;\n        for (int k = 0; k < GL_N; ++k) {\n            const double Ni  = a0 + sub_len * GL_X[k];\n            const double a   = std::exp(Ni);\n            const double am3 = std::exp(-3.0 * Ni);\n            const double am4 = am3 / a;\n            const double F   = (bg.y0 * a < 1e-4) ? 1.0 : neutrino_F_fast(bg.y0 * a);\n            double E2 = bg.Om_bc * am3 + bg.Om_r_ml * am4 + bg.Om_nu1_rel0 * am4 * F;\n            if (u_arr && Ni >= bg.N_min) E2 += bg.Ol0 * interp_uniform_N(bg, *u_arr, Ni);\n            if (E2 <= 0.0) return 1e-9;\n            const double cs = 1.0 / std::sqrt(3.0 * (1.0 + R_coeff * a));\n            integral += (sub_len * GL_W[k]) * cs / (a * std::sqrt(E2));\n        }\n    }\n    return (C_KMS / H0) * integral;\n}\n\ninline double z_star_hu_sugiyama(double ombh2, double om_m_h2) {\n    const double g1 = (0.0783 * std::pow(ombh2, -0.238)) / (1.0 + 39.5 * std::pow(ombh2, 0.763));\n    const double g2 = 0.560 / (1.0 + 21.1 * std::pow(ombh2, 1.81));\n    return 1048.0 * (1.0 + 0.00124 * std::pow(ombh2, -0.738)) * (1.0 + g1 * std::pow(om_m_h2, g2));\n}\n\ninline double z_drag_eh98(double ombh2, double om_m_h2) {\n    const double b1 = 0.313 * std::pow(om_m_h2, -0.419) * (1.0 + 0.607 * std::pow(om_m_h2, 0.674));\n    const double b2 = 0.238 * std::pow(om_m_h2, 0.223);\n    return 1291.0 * (std::pow(om_m_h2, 0.251) / (1.0 + 0.659 * std::pow(om_m_h2, 0.828))) * (1.0 + b1 * std::pow(ombh2, b2));\n}\n\ninline void build_chi_table(const BgGrid& bg, const std::vector<double>& E_arr,\n                            double H0, std::vector<double>& chi_Mpc) {\n    const int n = bg.n;\n    chi_Mpc.assign(n, 0.0);\n    const double pref = 0.5 * bg.dN * (C_KMS / H0);\n    const double* a_arr = bg.a_ptr->data();\n    for (int i = n - 2; i >= 0; --i) {\n        const double f0 = 1.0 / (a_arr[i + 1] * E_arr[i + 1]);\n        const double f1 = 1.0 / (a_arr[i]     * E_arr[i]);\n        chi_Mpc[i] = chi_Mpc[i + 1] + pref * (f0 + f1);\n    }\n}\n\ninline double compute_chi_z_Mpc(const BgGrid& bg, const std::vector<double>& chi_table,\n                                double H0, double z) {\n    if (z <= 0.0) return 0.0;\n    const double N_z = -std::log(1.0 + z);\n    if (N_z >= bg.N_min) return interp_uniform_N(bg, chi_table, N_z);\n    double chi = chi_table[0];\n    const double N_lo = N_z, N_hi = bg.N_min, len = N_hi - N_lo;\n    double add = 0.0;\n    for (int k = 0; k < GL_N; ++k) {\n        const double Ni  = N_lo + len * GL_X[k];\n        const double a   = std::exp(Ni);\n        const double am3 = std::exp(-3.0 * Ni);\n        const double am4 = am3 / a;\n        const double F   = neutrino_F_fast(bg.y0 * a);\n        const double E2  = bg.Om_bc * am3 + bg.Om_r_ml * am4 + bg.Om_nu1_rel0 * am4 * F;\n        add += (len * GL_W[k]) / (a * std::sqrt(E2));\n    }\n    return chi + (C_KMS / H0) * add;\n}\n\ninline double eval_dataset_chi2(\n    const BgGrid& bg, const std::vector<double>& u_arr, const std::vector<double>& E_arr,\n    double H0, double ombh2, double rd_scale_factor, double rs_star_scale,\n    int use_cmb, const double* cmb_mean, const double* cmb_invcov,\n    int n_bao, const double* bao_z, const int* bao_type, const double* bao_val, const double* bao_invcov,\n    int n_sn, const double* sn_zcmb, const double* sn_zhel, const double* sn_mag,\n    const double* sn_invcov, const double* sn_invcov_ones, double sn_sum_invcov,\n    double* out_info\n) {\n    std::vector<double> chi_table;\n    build_chi_table(bg, E_arr, H0, chi_table);\n\n    const double h  = H0 / 100.0;\n    const double om_m_h2 = bg.Om_tot * h * h;\n\n    double chi2_cmb = 0.0;\n    double R_pred = 0.0, lA_pred = 0.0;\n    if (use_cmb == 1) {\n        const double z_star   = z_star_hu_sugiyama(ombh2, om_m_h2);\n        const double chi_star = compute_chi_z_Mpc(bg, chi_table, H0, z_star);\n        const double rs_star  = rs_star_scale * compute_rs_Mpc(bg, &u_arr, H0, ombh2, z_star);\n        R_pred  = std::sqrt(bg.Om_tot) * (H0 / C_KMS) * chi_star;\n        lA_pred = PI_VAL * chi_star / rs_star;\n        const double d[3] = { R_pred - cmb_mean[0], lA_pred - cmb_mean[1], ombh2 - cmb_mean[2] };\n        for (int i = 0; i < 3; ++i)\n            for (int j = 0; j < 3; ++j)\n                chi2_cmb += d[i] * cmb_invcov[i * 3 + j] * d[j];\n    } else if (use_cmb == 2) {\n        const double db = ombh2 - cmb_mean[2];\n        chi2_cmb = db * db * cmb_invcov[8];\n    }\n\n    double chi2_bao = 0.0;\n    const double z_d = z_drag_eh98(ombh2, om_m_h2);\n    const double rd_Mpc = rd_scale_factor * compute_rs_Mpc(bg, &u_arr, H0, ombh2, z_d);\n    if (n_bao > 0) {\n        std::vector<double> diff(n_bao, 0.0);\n        for (int i = 0; i < n_bao; ++i) {\n            const double z  = bao_z[i];\n            const double DM = compute_chi_z_Mpc(bg, chi_table, H0, z);\n            const double Ez = interp_uniform_N(bg, E_arr, -std::log(1.0 + z));\n            const double DH = (C_KMS / H0) / Ez;\n            double pred = 0.0;\n            if      (bao_type[i] == 0) pred = std::cbrt(z * DM * DM * DH) / rd_Mpc;\n            else if (bao_type[i] == 1) pred = DM / rd_Mpc;\n            else if (bao_type[i] == 2) pred = DH / rd_Mpc;\n            else                       pred = DM / DH;\n            diff[i] = pred - bao_val[i];\n        }\n        for (int i = 0; i < n_bao; ++i) {\n            double row = 0.0;\n            const double* crow = bao_invcov + i * n_bao;\n            for (int j = 0; j < n_bao; ++j) row += crow[j] * diff[j];\n            chi2_bao += diff[i] * row;\n        }\n    }\n\n    double chi2_sn = 0.0;\n    if (n_sn > 0) {\n        std::vector<double> delta(n_sn, 0.0);\n        for (int i = 0; i < n_sn; ++i) {\n            const double dm_i   = compute_chi_z_Mpc(bg, chi_table, H0, sn_zcmb[i]);\n            const double dL_Mpc = (1.0 + sn_zhel[i]) * dm_i;\n            const double mu_th  = 5.0 * std::log10(std::max(dL_Mpc, 1e-12)) + 25.0;\n            delta[i] = sn_mag[i] - mu_th;\n        }\n        const double* d_ptr = delta.data();\n        double quad = 0.0, lin = 0.0;\n        for (int i = 0; i < n_sn; ++i) {\n            const double di = d_ptr[i];\n            lin += di * sn_invcov_ones[i];\n            const double* crow = sn_invcov + static_cast<size_t>(i) * n_sn;\n            double s = 0.5 * crow[i] * di;\n            for (int j = i + 1; j < n_sn; ++j) s += crow[j] * d_ptr[j];\n            quad += 2.0 * di * s;\n        }\n        chi2_sn = quad - (lin * lin) / sn_sum_invcov;\n    }\n\n    if (out_info) {\n        out_info[0] = chi2_cmb;\n        out_info[1] = chi2_bao;\n        out_info[2] = chi2_sn;\n        out_info[3] = rd_Mpc;\n        out_info[4] = R_pred;\n        out_info[5] = lA_pred;\n    }\n    return chi2_cmb + chi2_bao + chi2_sn;\n}\n\n} // namespace vcdm_t\n\n// ============================================================================\n// C-ABI EXPORTS\n// ============================================================================\n\nAPI_EXPORT double eval_torture_chi2(\n    int mode,\n    double H0, double ombh2, double omch2, double p1, double p2, double p3, double mnu_eV,\n    double rd_scale_factor, double rs_star_scale, int n_grid, double N_min,\n    int use_cmb, const double* cmb_mean, const double* cmb_invcov,\n    int n_bao, const double* bao_z, const int* bao_type, const double* bao_val, const double* bao_invcov,\n    int n_sn, const double* sn_zcmb, const double* sn_zhel, const double* sn_mag,\n    const double* sn_invcov, const double* sn_invcov_ones, double sn_sum_invcov,\n    double* out_info\n) {\n    vcdm_t::BgGrid bg;\n    if (!vcdm_t::build_bg_grid(H0, ombh2, omch2, mnu_eV, n_grid, N_min, bg)) return 1e30;\n\n    std::vector<double> u_arr(n_grid, 1.0);\n    std::vector<double> E_arr(n_grid, 1.0);\n    double w0_eff = -1.0;\n    double z_cross = -1.0;\n\n    const double* N_arr = bg.N_ptr->data();\n    const double* a_arr = bg.a_ptr->data();\n\n    if (mode == 0) {\n        const double q     = p1;\n        const double m     = p2;\n        const double f_dyn = p3;\n        if (q <= 1.2 || q >= 12.0 || m <= 0.15 || m >= 8.0 || f_dyn < 0.0 || f_dyn > 2.5) return 1e30;\n        if (f_dyn <= 1e-6) {\n            for (int i = 0; i < n_grid; ++i) {\n                const double E2 = bg.base[i] + bg.Ol0;\n                if (E2 <= 0.0) return 1e30;\n                E_arr[i] = std::sqrt(E2);\n            }\n        } else {\n            double kap = 1.0;\n            if (!vcdm_t::solve_kappa_brent(bg, q, m, f_dyn, kap)) return 1e30;\n            std::vector<double> v_arr;\n            vcdm_t::integrate_v_end(bg, q, m, f_dyn, kap, &v_arr);\n\n            const double bare_frac = 1.0 - f_dyn;\n            const double inv_m     = 1.0 / m;\n            for (int i = 0; i < n_grid; ++i) {\n                u_arr[i] = bare_frac + v_arr[i];\n                const double E2 = bg.base[i] + bg.Ol0 * u_arr[i];\n                if (E2 <= 1e-12 || !std::isfinite(E2)) return 1e30;\n                E_arr[i] = std::sqrt(E2);\n            }\n\n            const double inv_2dN = 0.5 / bg.dN;\n            double prev_wp1 = 0.0;\n            bool have_prev = false;\n            for (int i = 0; i < n_grid; ++i) {\n                double du_dN = 0.0;\n                if (i == n_grid - 1) {\n                    const double E2 = bg.base[i] + bg.Ol0 * u_arr[i];\n                    double FE, dFE;\n                    vcdm_t::user_qm_damping(E2, q, m, FE, dFE);\n                    du_dN = bg.src[i] - kap * FE * ((m == 1.0) ? v_arr[i] : std::pow(v_arr[i], inv_m));\n                } else if (i == 0) {\n                    du_dN = (-3.0 * u_arr[0] + 4.0 * u_arr[1] - u_arr[2]) * inv_2dN;\n                } else {\n                    du_dN = (u_arr[i + 1] - u_arr[i - 1]) * inv_2dN;\n                }\n                if (i == n_grid - 1) {\n                    w0_eff = -1.0 - (1.0 / 3.0) * (du_dN / std::max(u_arr[i], 1e-12));\n                }\n                if (N_arr[i] > -2.4 && u_arr[i] > 1e-4) {\n                    const double wi  = -1.0 - (1.0 / 3.0) * (du_dN / u_arr[i]);\n                    const double wp1 = wi + 1.0;\n                    if (have_prev && prev_wp1 < 0.0 && wp1 >= 0.0) {\n                        const double frac = (-prev_wp1) / ((-prev_wp1) + wp1);\n                        z_cross = std::exp(-(N_arr[i - 1] + frac * bg.dN)) - 1.0;\n                    }\n                    prev_wp1 = wp1;\n                    have_prev = true;\n                }\n            }\n        }\n    } else if (mode == 1) {\n        for (int i = 0; i < n_grid; ++i) {\n            const double E2 = bg.base[i] + bg.Ol0;\n            if (E2 <= 0.0) return 1e30;\n            E_arr[i] = std::sqrt(E2);\n        }\n    } else if (mode == 2) {\n        const double w0 = p1, wa = p2;\n        w0_eff = w0;\n        if (wa != 0.0) {\n            const double a_c = 1.0 + (w0 + 1.0) / wa;\n            if (a_c > 0.05 && a_c < 1.0) z_cross = 1.0 / a_c - 1.0;\n        }\n        for (int i = 0; i < n_grid; ++i) {\n            const double expo = -3.0 * (1.0 + w0 + wa) * N_arr[i] - 3.0 * wa * (1.0 - a_arr[i]);\n            if (expo > 60.0) return 1e30;\n            u_arr[i] = (expo < -70.0) ? 0.0 : std::exp(expo);\n            const double E2 = bg.base[i] + bg.Ol0 * u_arr[i];\n            if (E2 <= 0.0 || !std::isfinite(E2)) return 1e30;\n            E_arr[i] = std::sqrt(E2);\n        }\n    } else if (mode == 3) {\n        const double w0 = p1;\n        w0_eff = w0;\n        for (int i = 0; i < n_grid; ++i) {\n            const double expo = -3.0 * (1.0 + w0) * N_arr[i];\n            if (expo > 60.0) return 1e30;\n            u_arr[i] = (expo < -70.0) ? 0.0 : std::exp(expo);\n            const double E2 = bg.base[i] + bg.Ol0 * u_arr[i];\n            if (E2 <= 0.0 || !std::isfinite(E2)) return 1e30;\n            E_arr[i] = std::sqrt(E2);\n        }\n    } else if (mode == 4) {\n        const double w0 = p1, wa = p2;\n        w0_eff = w0;\n        for (int i = 0; i < n_grid; ++i) {\n            const double z = 1.0 / a_arr[i] - 1.0;\n            const double expo = -3.0 * (1.0 + w0) * N_arr[i] + 1.5 * wa * std::log(1.0 + z * z);\n            if (expo > 60.0) return 1e30;\n            u_arr[i] = (expo < -70.0) ? 0.0 : std::exp(expo);\n            const double E2 = bg.base[i] + bg.Ol0 * u_arr[i];\n            if (E2 <= 0.0 || !std::isfinite(E2)) return 1e30;\n            E_arr[i] = std::sqrt(E2);\n        }\n        if (wa != 0.0) {\n            const double A = wa + (w0 + 1.0), B = wa, C = w0 + 1.0;\n            const double disc = B * B - 4.0 * A * C;\n            if (disc >= 0.0 && std::abs(A) > 1e-12) {\n                const double z1 = (-B + std::sqrt(disc)) / (2.0 * A);\n                const double z2 = (-B - std::sqrt(disc)) / (2.0 * A);\n                if (z1 > 0.0 && z1 < 10.0) z_cross = z1;\n                if (z2 > 0.0 && z2 < 10.0 && (z_cross < 0.0 || z2 < z_cross)) z_cross = z2;\n            }\n        }\n    } else {\n        return 1e30;\n    }\n\n    double info6[6] = {0};\n    const double chi2_tot = vcdm_t::eval_dataset_chi2(\n        bg, u_arr, E_arr, H0, ombh2, rd_scale_factor, rs_star_scale,\n        use_cmb, cmb_mean, cmb_invcov,\n        n_bao, bao_z, bao_type, bao_val, bao_invcov,\n        n_sn, sn_zcmb, sn_zhel, sn_mag, sn_invcov, sn_invcov_ones, sn_sum_invcov,\n        info6\n    );\n    if (out_info) {\n        for (int i = 0; i < 6; ++i) out_info[i] = info6[i];\n        out_info[6] = w0_eff;\n        out_info[7] = z_cross;\n    }\n    return chi2_tot;\n}\n\nAPI_EXPORT int run_torture_mcmc(\n    int mcmc_kind, int n_steps, int burn_adapt, uint64_t seed,\n    const double* init_p, const double* step_scale,\n    const double* p_min, const double* p_max,\n    double mnu_eV, double rd_scale_factor, double rs_star_scale, int n_grid, double N_min,\n    int use_cmb, const double* cmb_mean, const double* cmb_invcov,\n    int n_bao, const double* bao_z, const int* bao_type, const double* bao_val, const double* bao_invcov,\n    int n_sn, const double* sn_zcmb, const double* sn_zhel, const double* sn_mag,\n    const double* sn_invcov, const double* sn_invcov_ones, double sn_sum_invcov,\n    double* chain_out,\n    double* acc_rate_out\n) {\n    if (n_steps <= 0 || !init_p || !chain_out) return -1;\n    const int dim = (mcmc_kind == 1) ? 5 : 4;\n    std::mt19937_64 rng(seed);\n    std::normal_distribution<double> norm01(0.0, 1.0);\n    std::uniform_real_distribution<double> unif01(0.0, 1.0);\n\n    auto eval_vec = [&](const double* x, double* info8) -> double {\n        double q = 4.0, m = 1.0, fd = 1.0;\n        if (mcmc_kind == 0)      { q = x[3]; m = 1.0;  fd = 1.0; }\n        else if (mcmc_kind == 1) { q = x[3]; m = x[4]; fd = 1.0; }\n        else                     { q = 4.0;  m = 1.0;  fd = x[3]; }\n        return eval_torture_chi2(\n            0, x[0], x[1], x[2], q, m, fd, mnu_eV, rd_scale_factor, rs_star_scale, n_grid, N_min,\n            use_cmb, cmb_mean, cmb_invcov,\n            n_bao, bao_z, bao_type, bao_val, bao_invcov,\n            n_sn, sn_zcmb, sn_zhel, sn_mag, sn_invcov, sn_invcov_ones, sn_sum_invcov,\n            info8\n        );\n    };\n\n    double cur[5] = {0};\n    for (int i = 0; i < dim; ++i) cur[i] = init_p[i];\n    double info[8] = {0};\n    double cur_chi2 = eval_vec(cur, info);\n    if (cur_chi2 >= 1e29) return -2;\n    double cur_w0 = info[6], cur_zc = info[7];\n\n    double L[5][5] = {{0}};\n    for (int i = 0; i < dim; ++i) L[i][i] = step_scale[i];\n\n    double mean[5] = {0};\n    for (int i = 0; i < dim; ++i) mean[i] = cur[i];\n    double cov_sum[5][5] = {{0}};\n    int n_acc = 0;\n    int adapt_count = 1;\n    const double scale_opt = 2.38 / std::sqrt(static_cast<double>(dim));\n\n    for (int step = 0; step < n_steps; ++step) {\n        double z[5] = {0};\n        for (int i = 0; i < dim; ++i) z[i] = norm01(rng);\n        double prop[5] = {0};\n        bool in_bounds = true;\n        for (int i = 0; i < dim; ++i) {\n            double delta = 0.0;\n            for (int j = 0; j <= i; ++j) delta += L[i][j] * z[j];\n            prop[i] = cur[i] + delta;\n            if (prop[i] < p_min[i] || prop[i] > p_max[i]) in_bounds = false;\n        }\n\n        if (in_bounds) {\n            double pinfo[8] = {0};\n            const double p_chi2 = eval_vec(prop, pinfo);\n            const double dlogp  = -0.5 * (p_chi2 - cur_chi2);\n            if (p_chi2 < 1e29 && (dlogp >= 0.0 || std::log(std::max(unif01(rng), 1e-300)) < dlogp)) {\n                for (int i = 0; i < dim; ++i) cur[i] = prop[i];\n                cur_chi2 = p_chi2;\n                cur_w0   = pinfo[6];\n                cur_zc   = pinfo[7];\n                ++n_acc;\n            }\n        }\n\n        double* row = chain_out + static_cast<size_t>(step) * 8;\n        row[0] = cur[0]; row[1] = cur[1]; row[2] = cur[2];\n        row[3] = cur[3];\n        row[4] = (dim == 5) ? cur[4] : 0.0;\n        row[5] = cur_chi2;\n        row[6] = cur_w0;\n        row[7] = cur_zc;\n\n        if (step < burn_adapt) {\n            ++adapt_count;\n            double d_old[5], d_new[5];\n            for (int i = 0; i < dim; ++i) {\n                d_old[i] = cur[i] - mean[i];\n                mean[i] += d_old[i] / adapt_count;\n                d_new[i] = cur[i] - mean[i];\n            }\n            for (int i = 0; i < dim; ++i)\n                for (int j = 0; j <= i; ++j)\n                    cov_sum[i][j] += d_old[i] * d_new[j];\n\n            if (step > 300 && (step % 300 == 0 || step == burn_adapt - 1)) {\n                double C[5][5] = {{0}};\n                for (int i = 0; i < dim; ++i) {\n                    for (int j = 0; j <= i; ++j) {\n                        C[i][j] = (scale_opt * scale_opt) * (cov_sum[i][j] / (adapt_count - 1));\n                        C[j][i] = C[i][j];\n                    }\n                    C[i][i] += 1e-6 * step_scale[i] * step_scale[i];\n                }\n                double Lnew[5][5] = {{0}};\n                bool ok = true;\n                for (int i = 0; i < dim; ++i) {\n                    for (int j = 0; j <= i; ++j) {\n                        double s = C[i][j];\n                        for (int k = 0; k < j; ++k) s -= Lnew[i][k] * Lnew[j][k];\n                        if (i == j) {\n                            if (s <= 0.0) { ok = false; break; }\n                            Lnew[i][j] = std::sqrt(s);\n                        } else {\n                            Lnew[i][j] = s / Lnew[j][j];\n                        }\n                    }\n                    if (!ok) break;\n                }\n                if (ok) {\n                    for (int i = 0; i < dim; ++i)\n                        for (int j = 0; j < dim; ++j)\n                            L[i][j] = Lnew[i][j];\n                }\n            }\n        }\n    }\n\n    if (acc_rate_out) *acc_rate_out = static_cast<double>(n_acc) / static_cast<double>(n_steps);\n    return 0;\n}\n'

C_KMS = 299792.458
T_CMB = 2.7255
DEFAULT_RD_SCALE = 0.975810
DEFAULT_RS_STAR_SCALE = 1.001226

# Planck 2018 TT,TE,EE+lowE+lensing distance priors (Chen, Huang, Wang 2019, JCAP 02, 048)
PLANCK18_CMB_MEAN = np.array([1.7502, 301.471, 0.02236], dtype=np.float64)
_P18_SIGMA = np.array([0.0046, 0.090, 0.00015], dtype=np.float64)
_P18_CORR = np.array(
    [
        [1.00, 0.46, -0.66],
        [0.46, 1.00, -0.33],
        [-0.66, -0.33, 1.00],
    ],
    dtype=np.float64,
)
PLANCK18_CMB_COV = np.outer(_P18_SIGMA, _P18_SIGMA) * _P18_CORR
PLANCK18_CMB_INVCOV = np.linalg.inv(PLANCK18_CMB_COV)

# Standard DESI DR2 BBN prior (Schoeneberg 2024): ombh2 = 0.02218 +- 0.00055
BBN_OMBH2_MEAN = 0.02218
BBN_OMBH2_SIGMA = 0.00055
BBN_CMB_MEAN = np.array([0.0, 0.0, BBN_OMBH2_MEAN], dtype=np.float64)
BBN_CMB_INVCOV = np.diag([0.0, 0.0, 1.0 / (BBN_OMBH2_SIGMA ** 2)]).astype(np.float64)


def trapezoid_integral(y: np.ndarray, x: np.ndarray) -> float:
    """Cross-version trapezoidal integrator (NumPy 1.x and 2.x)."""
    if not isinstance(y, np.ndarray) or not isinstance(x, np.ndarray):
        raise TypeError("y and x must be numpy.ndarray")
    if y.ndim != 1 or x.ndim != 1 or y.size != x.size:
        raise ValueError("y and x must be 1D arrays of identical length")
    if y.size < 2:
        raise ValueError("y and x must contain at least 2 points")
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(x))):
        raise ValueError("y and x must contain only finite values")
    if hasattr(np, "trapezoid"):
        return float(np.trapezoid(y, x))
    return float(0.5 * np.sum((y[:-1] + y[1:]) * np.diff(x)))


def _validate_real(name: str, val: Any, lo: float, hi: float) -> float:
    if isinstance(val, bool) or not isinstance(val, (int, float, np.floating, np.integer)):
        raise TypeError(f"{name} must be real, got {type(val).__name__}")
    fv = float(val)
    if not math.isfinite(fv) or fv < lo or fv > hi:
        raise ValueError(f"{name}={val} out of valid range [{lo}, {hi}]")
    return fv


def ensure_cpp_source(cpp_path: Path, force: bool = False) -> Path:
    if force or not cpp_path.exists():
        cpp_path.write_text(DEFAULT_CPP_SOURCE, encoding="utf-8")
        print(f"[C++] Wrote source: {cpp_path}")
    return cpp_path


def find_cpp_compiler(preferred: Optional[str] = None) -> Tuple[Optional[str], Optional[str]]:
    order: List[str] = []
    if preferred:
        order.append(preferred)
    if platform.system() == "Windows":
        order.extend(["g++", "clang++", "cl"])
    else:
        order.extend(["g++", "clang++"])
    for cand in order:
        exe = shutil.which(cand)
        if exe:
            stem = Path(exe).stem.lower()
            if stem == "cl":
                return ("msvc", exe)
            if "clang" in stem:
                return ("clang", exe)
            return ("gcc", exe)
    return (None, None)


def compile_and_load_torture_cpp(
    cpp_path: Path, build_dir: Path, compiler_pref: Optional[str] = None
) -> ctypes.CDLL:
    if not cpp_path.exists():
        raise FileNotFoundError(f"C++ file not found: {cpp_path}")
    h12 = hashlib.sha256(cpp_path.read_bytes()).hexdigest()[:12]
    build_dir.mkdir(parents=True, exist_ok=True)
    ext = ".dll" if platform.system() == "Windows" else ".so"
    out_lib = build_dir / f"{cpp_path.stem}_{h12}{ext}"

    if not out_lib.exists():
        kind, exe = find_cpp_compiler(compiler_pref)
        if kind is None or exe is None:
            raise RuntimeError(
                "C++ compiler (cl / g++ / clang++) not found in PATH.\n"
                "For Visual Studio 2022 run in this cmd window:\n"
                '  call "C:\\Program Files\\Microsoft Visual Studio\\2022\\Community\\VC\\Auxiliary\\Build\\vcvars64.bat"'
            )
        print(f"[C++] Compiling {cpp_path.name} with {kind} ({exe}) -> {out_lib.name} ...")
        t0 = time.perf_counter()
        if kind in ("gcc", "clang"):
            cmd = [exe, "-O3", "-shared", "-std=c++17", str(cpp_path), "-o", str(out_lib)]
            if platform.system() != "Windows":
                cmd.insert(3, "-fPIC")
            elif kind == "gcc":
                cmd.extend(["-static-libgcc", "-static-libstdc++"])
        else:
            obj = build_dir / f"{cpp_path.stem}_{h12}.obj"
            cmd = [exe, "/nologo", "/O2", "/std:c++17", "/EHsc", "/LD", f"/Fo:{obj}", str(cpp_path), f"/Fe:{out_lib}"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(f"C++ compile failed (RC={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")
        print(f"[C++] Build succeeded in {time.perf_counter() - t0:.2f} s")

    lib = ctypes.CDLL(str(out_lib.resolve()))
    dbl_p = ctypes.POINTER(ctypes.c_double)
    int_p = ctypes.POINTER(ctypes.c_int)

    lib.eval_torture_chi2.argtypes = [
        ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, dbl_p, dbl_p,
        ctypes.c_int, dbl_p, int_p, dbl_p, dbl_p,
        ctypes.c_int, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, ctypes.c_double,
        dbl_p,
    ]
    lib.eval_torture_chi2.restype = ctypes.c_double

    lib.run_torture_mcmc.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
        dbl_p, dbl_p, dbl_p, dbl_p,
        ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double,
        ctypes.c_int, dbl_p, dbl_p,
        ctypes.c_int, dbl_p, int_p, dbl_p, dbl_p,
        ctypes.c_int, dbl_p, dbl_p, dbl_p, dbl_p, dbl_p, ctypes.c_double,
        dbl_p, dbl_p,
    ]
    lib.run_torture_mcmc.restype = ctypes.c_int
    return lib


def calibrate_sound_horizon_to_camb(lib: ctypes.CDLL, mnu_eV: float = 0.06) -> Tuple[float, float, str]:
    try:
        import camb  # type: ignore
        H0, ombh2, omch2 = 67.36, 0.02237, 0.1200
        pars = camb.set_params(
            H0=H0, ombh2=ombh2, omch2=omch2, mnu=mnu_eV, num_massive_neutrinos=1,
            nnu=3.044, omk=0.0, TCMB=T_CMB,
        )
        res = camb.get_background(pars)
        der = res.get_derived_params()
        rd_camb = float(der["rdrag"])
        rstar_camb = float(der["rstar"])
        zstar_camb = float(der["zstar"])
        chi_star_camb = float(res.comoving_radial_distance(zstar_camb))
        lA_camb = math.pi * chi_star_camb / rstar_camb

        cmb_m = np.array([1.7502, 301.471, 0.02236], dtype=np.float64)
        cmb_ic = np.eye(3, dtype=np.float64)
        info = np.zeros(8, dtype=np.float64)
        dbl_p = ctypes.POINTER(ctypes.c_double)
        lib.eval_torture_chi2(
            1, H0, ombh2, omch2, 0.0, 0.0, 0.0, mnu_eV,
            1.0, 1.0, 601, -9.0,
            1, cmb_m.ctypes.data_as(dbl_p), cmb_ic.ctypes.data_as(dbl_p),
            0, None, None, None, None,
            0, None, None, None, None, None, 1.0,
            info.ctypes.data_as(dbl_p),
        )
        rd_scale = rd_camb / float(info[3])
        rs_scale = float(info[5]) / lA_camb
        return rd_scale, rs_scale, f"CAMB auto-cal (r_d={rd_camb:.3f} Mpc, rd_s={rd_scale:.6f}, rs*_s={rs_scale:.6f})"
    except Exception as exc:
        return DEFAULT_RD_SCALE, DEFAULT_RS_STAR_SCALE, f"default pre-cal ({type(exc).__name__})"


class DatasetBundle:
    """Contiguous data arrays container (CMB/BBN + BAO + SN) for the C++ kernel."""

    def __init__(
        self,
        name: str,
        use_cmb: int,
        cmb_mean: Optional[np.ndarray],
        cmb_invcov: Optional[np.ndarray],
        bao_z: np.ndarray,
        bao_type: np.ndarray,
        bao_val: np.ndarray,
        bao_invcov: np.ndarray,
        sn_zcmb: np.ndarray,
        sn_zhel: np.ndarray,
        sn_mag: np.ndarray,
        sn_invcov: np.ndarray,
    ) -> None:
        if use_cmb not in (0, 1, 2):
            raise ValueError(f"use_cmb must be 0, 1, or 2, got {use_cmb}")
        self.name = str(name)
        self.use_cmb = int(use_cmb)
        self.cmb_mean = np.ascontiguousarray(
            np.zeros(3, dtype=np.float64) if cmb_mean is None else np.array(cmb_mean, dtype=np.float64)
        )
        self.cmb_invcov = np.ascontiguousarray(
            np.eye(3, dtype=np.float64) if cmb_invcov is None else np.array(cmb_invcov, dtype=np.float64)
        )
        self.bao_z = np.ascontiguousarray(bao_z, dtype=np.float64)
        self.bao_type = np.ascontiguousarray(bao_type, dtype=np.int32)
        self.bao_val = np.ascontiguousarray(bao_val, dtype=np.float64)
        self.bao_invcov = np.ascontiguousarray(bao_invcov, dtype=np.float64)
        self.n_bao = int(self.bao_z.size)
        if self.n_bao > 0 and self.bao_invcov.shape != (self.n_bao, self.n_bao):
            raise ValueError("Inconsistent BAO invcov shape")

        self.sn_zcmb = np.ascontiguousarray(sn_zcmb, dtype=np.float64)
        self.sn_zhel = np.ascontiguousarray(sn_zhel, dtype=np.float64)
        self.sn_mag = np.ascontiguousarray(sn_mag, dtype=np.float64)
        self.sn_invcov = np.ascontiguousarray(sn_invcov, dtype=np.float64)
        self.n_sn = int(self.sn_zcmb.size)
        self.sn_already_marginalized = False
        if self.n_sn > 0:
            if self.sn_invcov.shape != (self.n_sn, self.n_sn):
                raise ValueError("Inconsistent SN invcov shape")
            row_sums = np.sum(self.sn_invcov, axis=1)
            total_sum = float(np.sum(row_sums))
            abs_scale = float(np.sum(np.abs(self.sn_invcov)))
            if abs_scale > 0.0 and abs(total_sum) <= 1e-6 * abs_scale:
                self.sn_already_marginalized = True
                self.sn_invcov_ones = np.zeros(self.n_sn, dtype=np.float64)
                self.sn_sum_invcov = 1.0
            elif total_sum > 0.0:
                self.sn_already_marginalized = False
                self.sn_invcov_ones = np.ascontiguousarray(row_sums, dtype=np.float64)
                self.sn_sum_invcov = total_sum
            else:
                raise ValueError(f"Invalid SN invcov sum={total_sum:.3e}")
        else:
            self.sn_invcov_ones = np.zeros(1, dtype=np.float64)
            self.sn_sum_invcov = 1.0

        n_cmb_pts = 3 if self.use_cmb == 1 else (1 if self.use_cmb == 2 else 0)
        self.n_data = n_cmb_pts + self.n_bao + self.n_sn

    def clone_with_bbn_only(self) -> "DatasetBundle":
        return DatasetBundle(
            name=f"BBN_ONLY_{self.name}", use_cmb=2,
            cmb_mean=BBN_CMB_MEAN, cmb_invcov=BBN_CMB_INVCOV,
            bao_z=self.bao_z.copy(), bao_type=self.bao_type.copy(),
            bao_val=self.bao_val.copy(), bao_invcov=self.bao_invcov.copy(),
            sn_zcmb=self.sn_zcmb.copy(), sn_zhel=self.sn_zhel.copy(),
            sn_mag=self.sn_mag.copy(), sn_invcov=self.sn_invcov.copy(),
        )

    def clone_dropping_bao_z(self, z_drop: float, z_tol: float = 0.015) -> Tuple["DatasetBundle", int]:
        if self.n_bao == 0:
            raise ValueError("Cannot drop BAO bin from dataset with n_bao=0")
        keep = np.abs(self.bao_z - z_drop) > z_tol
        n_dropped = int(np.sum(~keep))
        if n_dropped == 0 or int(np.sum(keep)) < 2:
            raise ValueError(f"Invalid drop mask for z={z_drop}: dropped={n_dropped}")
        cov_full = np.linalg.inv(self.bao_invcov)
        sub_cov = cov_full[np.ix_(keep, keep)]
        sub_invcov = np.linalg.inv(sub_cov)
        sub_invcov = 0.5 * (sub_invcov + sub_invcov.T)
        return (
            DatasetBundle(
                name=f"{self.name}_drop_z{z_drop:.3f}",
                use_cmb=self.use_cmb,
                cmb_mean=self.cmb_mean.copy(), cmb_invcov=self.cmb_invcov.copy(),
                bao_z=self.bao_z[keep].copy(), bao_type=self.bao_type[keep].copy(),
                bao_val=self.bao_val[keep].copy(), bao_invcov=sub_invcov,
                sn_zcmb=self.sn_zcmb.copy(), sn_zhel=self.sn_zhel.copy(),
                sn_mag=self.sn_mag.copy(), sn_invcov=self.sn_invcov.copy(),
            ),
            n_dropped,
        )

    def cpp_pointers(self) -> Tuple[Any, ...]:
        dbl_p = ctypes.POINTER(ctypes.c_double)
        int_p = ctypes.POINTER(ctypes.c_int)
        return (
            self.use_cmb,
            self.cmb_mean.ctypes.data_as(dbl_p),
            self.cmb_invcov.ctypes.data_as(dbl_p),
            self.n_bao,
            self.bao_z.ctypes.data_as(dbl_p) if self.n_bao > 0 else None,
            self.bao_type.ctypes.data_as(int_p) if self.n_bao > 0 else None,
            self.bao_val.ctypes.data_as(dbl_p) if self.n_bao > 0 else None,
            self.bao_invcov.ctypes.data_as(dbl_p) if self.n_bao > 0 else None,
            self.n_sn,
            self.sn_zcmb.ctypes.data_as(dbl_p) if self.n_sn > 0 else None,
            self.sn_zhel.ctypes.data_as(dbl_p) if self.n_sn > 0 else None,
            self.sn_mag.ctypes.data_as(dbl_p) if self.n_sn > 0 else None,
            self.sn_invcov.ctypes.data_as(dbl_p) if self.n_sn > 0 else None,
            self.sn_invcov_ones.ctypes.data_as(dbl_p) if self.n_sn > 0 else None,
            self.sn_sum_invcov,
        )


def _map_bao_code(qname: str) -> int:
    qn = str(qname).strip().lower()
    if "dv_over_rs" in qn or "dv/rs" in qn or "dv_over_rd" in qn:
        return 0
    if "dm_over_rs" in qn or "dm/rs" in qn or "dm_over_rd" in qn:
        return 1
    if "dh_over_rs" in qn or "dh/rs" in qn or "dh_over_rd" in qn:
        return 2
    if "dm_over_dh" in qn or "dm/dh" in qn or "f_ap" in qn:
        return 3
    raise ValueError(f"Unsupported BAO observable: {qname!r}")


def _extract_bao_columns(df: Any) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    cols_lower = {str(c).strip().lower(): c for c in df.columns}
    z_col = next((cols_lower[k] for k in ("z", "redshift") if k in cols_lower), df.columns[0])
    val_col = next((cols_lower[k] for k in ("value", "values", "val", "obs_val", "data", "mean") if k in cols_lower), df.columns[1])
    obs_col = next(
        (cols_lower[k] for k in ("observable", "observables", "quantity", "type", "obs", "kind", "name") if k in cols_lower),
        None,
    )
    if obs_col is None:
        for c in df.columns:
            if c not in (z_col, val_col):
                vc = df[c].values
                if len(vc) > 0 and isinstance(vc[0], str):
                    obs_col = c
                    break
    if obs_col is None:
        obs_col = df.columns[2]
    return (
        np.asarray(df[z_col].values, dtype=np.float64),
        np.asarray(df[val_col].values, dtype=np.float64),
        np.asarray([_map_bao_code(q) for q in df[obs_col].values], dtype=np.int32),
    )


def load_real_cobaya_dataset(packages_path: str, sn_name: str, use_cmb: int = 1) -> DatasetBundle:
    from cobaya.component import get_component_class  # type: ignore

    pkg = str(Path(packages_path).resolve())
    bao_cls = get_component_class("bao.desi_dr2", kind="likelihood")
    bao_like = bao_cls(packages_path=pkg)
    bao_z, bao_val, bao_type = _extract_bao_columns(bao_like.data)
    if hasattr(bao_like, "invcov") and bao_like.invcov is not None:
        bao_invcov = np.asarray(bao_like.invcov, dtype=np.float64)
    else:
        bao_invcov = np.linalg.inv(np.asarray(bao_like.cov, dtype=np.float64))
    bao_invcov = 0.5 * (bao_invcov + bao_invcov.T)

    sn_key = str(sn_name).strip().lower()
    sn_like_ref: Any = None
    if sn_key in ("none", "no", ""):
        sn_zcmb = np.zeros(0, dtype=np.float64)
        sn_zhel = np.zeros(0, dtype=np.float64)
        sn_mag = np.zeros(0, dtype=np.float64)
        sn_invcov = np.zeros((0, 0), dtype=np.float64)
        sn_tag = "none"
    else:
        sn_map = {
            "pantheonplus": "sn.pantheonplus",
            "desdovekie": "sn.desdovekie",
            "desy5": "sn.desy5",
            "union3": "sn.union3",
        }
        if sn_key not in sn_map:
            raise ValueError(f"Unknown SN catalog: {sn_name}")
        sn_cls = get_component_class(sn_map[sn_key], kind="likelihood")
        sn_like = sn_cls(packages_path=pkg)
        sn_like_ref = sn_like
        sn_zcmb = np.asarray(getattr(sn_like, "zcmb"), dtype=np.float64)
        sn_zhel = np.asarray(getattr(sn_like, "zhel", sn_zcmb), dtype=np.float64)
        if hasattr(sn_like, "mag"):
            sn_mag = np.asarray(sn_like.mag, dtype=np.float64)
        elif hasattr(sn_like, "mags"):
            sn_mag = np.asarray(sn_like.mags, dtype=np.float64)
        elif hasattr(sn_like, "mb"):
            sn_mag = np.asarray(sn_like.mb, dtype=np.float64)
        else:
            raise AttributeError(f"No magnitude vector on {sn_map[sn_key]}")
        if hasattr(sn_like, "invcov") and sn_like.invcov is not None:
            sn_invcov = np.asarray(sn_like.invcov, dtype=np.float64)
        elif hasattr(sn_like, "covs") and "mag" in sn_like.covs:
            cov_m = np.asarray(sn_like.covs["mag"], dtype=np.float64).copy()
            pre_v = getattr(sn_like, "pre_vars", 0.0)
            if np.ndim(pre_v) == 1:
                cov_m[np.diag_indices_from(cov_m)] += pre_v
            sn_invcov = np.linalg.inv(cov_m)
        else:
            raise AttributeError(f"No invcov/covs on {sn_map[sn_key]}")
        sn_invcov = 0.5 * (sn_invcov + sn_invcov.T)
        sn_tag = sn_key

    cmb_m = PLANCK18_CMB_MEAN if use_cmb == 1 else (BBN_CMB_MEAN if use_cmb == 2 else None)
    cmb_ic = PLANCK18_CMB_INVCOV if use_cmb == 1 else (BBN_CMB_INVCOV if use_cmb == 2 else None)
    bundle = DatasetBundle(
        name=sn_tag, use_cmb=use_cmb, cmb_mean=cmb_m, cmb_invcov=cmb_ic,
        bao_z=bao_z, bao_type=bao_type, bao_val=bao_val, bao_invcov=bao_invcov,
        sn_zcmb=sn_zcmb, sn_zhel=sn_zhel, sn_mag=sn_mag, sn_invcov=sn_invcov,
    )
    if bundle.n_sn > 0 and sn_like_ref is not None and hasattr(sn_like_ref, "alpha_beta_logp"):
        try:
            test_mu = 5.0 * np.log10((1.0 + sn_zhel) * (4200.0 * sn_zcmb)) + 25.0
            c_ref = -2.0 * float(sn_like_ref.alpha_beta_logp(test_mu))
            d = sn_mag - test_mu
            c_our = float(d @ bundle.sn_invcov @ d) - (float(d @ bundle.sn_invcov_ones) ** 2) / bundle.sn_sum_invcov
            print(f"  [DATA] sn.{sn_tag}: N={bundle.n_sn}, pre_marg={bundle.sn_already_marginalized}, |Δ_Cobaya|={abs(c_our - c_ref):.2e}")
        except Exception:
            print(f"  [DATA] sn.{sn_tag}: N={bundle.n_sn}, pre_marg={bundle.sn_already_marginalized}")
    elif bundle.n_sn == 0:
        print(f"  [DATA] bao.desi_dr2 ({bundle.n_bao} points), no SN Ia")
    return bundle


def eval_chi2(
    lib: ctypes.CDLL, ds: DatasetBundle, mode: int,
    H0: float, ombh2: float, omch2: float,
    p1: float = 0.0, p2: float = 0.0, p3: float = 1.0,
    mnu_eV: float = 0.06, rd_scale: float = DEFAULT_RD_SCALE,
    rs_scale: float = DEFAULT_RS_STAR_SCALE, n_grid: int = 451,
) -> Tuple[float, np.ndarray]:
    info = np.zeros(8, dtype=np.float64)
    dbl_p = ctypes.POINTER(ctypes.c_double)
    c2 = float(lib.eval_torture_chi2(
        int(mode), float(H0), float(ombh2), float(omch2),
        float(p1), float(p2), float(p3), float(mnu_eV),
        float(rd_scale), float(rs_scale), int(n_grid), -9.0,
        *ds.cpp_pointers(),
        info.ctypes.data_as(dbl_p),
    ))
    return c2, info


def fit_multistart(
    lib: ctypes.CDLL, ds: DatasetBundle, model_name: str,
    fixed_q: Optional[float] = None, fixed_m: Optional[float] = None, fixed_fdyn: Optional[float] = None,
    mnu_eV: float = 0.06, rd_scale: float = DEFAULT_RD_SCALE,
    rs_scale: float = DEFAULT_RS_STAR_SCALE, n_grid: int = 451,
) -> Dict[str, Any]:
    """Multi-start optimization (8-start Powell + Nelder-Mead for 5D models CPL/BA/qm)."""
    if model_name == "lcdm":
        starts = [np.array([68.0, 0.02235, 0.1195])]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 1, x[0], x[1], x[2], 0.0, 0.0, 0.0, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name == "wcdm":
        starts = [
            np.array([67.5, 0.02235, 0.1195, -0.95]),
            np.array([66.0, 0.02235, 0.1200, -0.85]),
        ]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20), (-2.2, -0.2)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 3, x[0], x[1], x[2], x[3], 0.0, 0.0, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name in ("cpl", "ba"):
        mcode = 2 if model_name == "cpl" else 4
        starts = [
            np.array([67.5, 0.02235, 0.1195, -0.85, -0.55]),
            np.array([66.5, 0.02230, 0.1200, -0.75, -0.95]),
            np.array([65.5, 0.02230, 0.1205, -0.60, -1.35]),
            np.array([64.5, 0.02230, 0.1205, -0.45, -1.75]),
            np.array([68.0, 0.02235, 0.1190, -0.92, -0.30]),
            np.array([68.5, 0.02235, 0.1185, -1.00,  0.00]),
            np.array([67.0, 0.02230, 0.1195, -0.70, -1.10]),
            np.array([66.0, 0.02225, 0.1200, -0.80, -0.70]),
        ]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20), (-2.2, -0.05), (-3.5, 2.0)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            if mcode == 2 and x[3] + x[4] > -0.05:
                return 1e25, np.zeros(8)
            return eval_chi2(lib, ds, mcode, x[0], x[1], x[2], x[3], x[4], 0.0, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name == "vcdm_fixed":
        qv = 4.0 if fixed_q is None else float(fixed_q)
        mv = 1.0 if fixed_m is None else float(fixed_m)
        fv = 1.0 if fixed_fdyn is None else float(fixed_fdyn)
        starts = [np.array([67.4, 0.02230, 0.1193])]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 0, x[0], x[1], x[2], qv, mv, fv, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name == "vcdm_q":
        mv = 1.0 if fixed_m is None else float(fixed_m)
        fv = 1.0 if fixed_fdyn is None else float(fixed_fdyn)
        starts = [
            np.array([67.4, 0.02230, 0.1193, 4.0]),
            np.array([66.2, 0.02230, 0.1198, 3.5]),
            np.array([68.5, 0.02230, 0.1188, 4.5]),
        ]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20), (1.8, 8.5)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 0, x[0], x[1], x[2], x[3], mv, fv, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name == "vcdm_qm":
        starts = [
            np.array([67.4, 0.02230, 0.1193, 4.0, 1.0]),
            np.array([67.2, 0.02230, 0.1193, 4.8, 1.8]),
            np.array([66.5, 0.02230, 0.1198, 4.0, 1.8]),
            np.array([68.0, 0.02230, 0.1190, 3.6, 0.7]),
        ]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20), (2.0, 6.5), (0.25, 3.5)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 0, x[0], x[1], x[2], x[3], x[4], 1.0, mnu_eV, rd_scale, rs_scale, n_grid)

    elif model_name == "vcdm_fdyn":
        starts = [
            np.array([67.4, 0.02230, 0.1193, 1.0]),
            np.array([67.8, 0.02235, 0.1195, 0.4]),
            np.array([67.2, 0.02230, 0.1193, 1.4]),
        ]
        bounds = [(45.0, 95.0), (0.017, 0.028), (0.06, 0.20), (0.0, 1.8)]

        def eval_x(x: np.ndarray) -> Tuple[float, np.ndarray]:
            return eval_chi2(lib, ds, 0, x[0], x[1], x[2], 4.0, 1.0, x[3], mnu_eV, rd_scale, rs_scale, n_grid)

    else:
        raise ValueError(f"Unknown model_name={model_name}")

    def obj(x: np.ndarray) -> float:
        for i, (lo, hi) in enumerate(bounds):
            if x[i] < lo or x[i] > hi:
                return 1e25
        return eval_x(x)[0]

    best_c2 = 1e30
    best_x = starts[0].copy()
    best_info = np.zeros(8)

    if len(bounds) >= 5:
        cands: List[Tuple[float, np.ndarray]] = []
        for x0 in starts:
            r1 = minimize(obj, x0, method="Powell", bounds=bounds, options={"xtol": 5e-4, "ftol": 5e-4, "maxiter": 180})
            cands.append((float(r1.fun), r1.x.copy()))
        cands.sort(key=lambda t: t[0])
        for _, xc0 in cands[:2]:
            r2 = minimize(obj, xc0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 650})
            c2, info = eval_x(r2.x)
            if c2 < best_c2:
                best_c2 = c2
                best_x = r2.x.copy()
                best_info = info.copy()
    else:
        for x0 in starts:
            r2 = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 550})
            c2, info = eval_x(r2.x)
            if c2 < best_c2:
                best_c2 = c2
                best_x = r2.x.copy()
                best_info = info.copy()

    return {"chi2": float(best_c2), "x": best_x, "info": best_info}


def compute_gelman_rubin_r1(chains_list: Sequence[np.ndarray]) -> float:
    n = min(c.shape[0] for c in chains_list)
    d = chains_list[0].shape[1]
    arr = np.stack([c[:n, :] for c in chains_list], axis=0)
    means = np.mean(arr, axis=1)
    W = np.mean(np.var(arr, axis=1, ddof=1), axis=0)
    B_over_n = np.var(means, axis=0, ddof=1)
    r1 = [math.sqrt(max(((n - 1.0) / n) * W[j] + B_over_n[j], W[j]) / W[j]) - 1.0 for j in range(d) if W[j] > 0.0]
    return float(max(r1)) if r1 else 0.0


def estimate_ess_1d(x: np.ndarray) -> float:
    xc = x - np.mean(x)
    var = float(np.dot(xc, xc) / x.size)
    if var <= 0.0 or x.size < 20:
        return 1.0
    n = x.size
    max_lag = min(n // 4, 2000)
    fft_n = 1 << (2 * n - 1).bit_length()
    f = np.fft.rfft(xc, n=fft_n)
    acf = np.fft.irfft(f * np.conj(f), n=fft_n)[:max_lag] / (n * var)
    tau = 1.0
    for k in range(1, max_lag - 1, 2):
        pair = float(acf[k] + acf[k + 1])
        if pair <= 0.0:
            break
        tau += 2.0 * pair
    return float(n / max(tau, 1.0))


def run_cpp_mcmc(
    lib: ctypes.CDLL, ds: DatasetBundle, mcmc_kind: int,
    x_center: np.ndarray, step_scale: np.ndarray, p_min: np.ndarray, p_max: np.ndarray,
    n_chains: int, steps_per_chain: int,
    mnu_eV: float, rd_scale: float, rs_scale: float, n_grid: int,
) -> Dict[str, Any]:
    dim = 5 if mcmc_kind == 1 else 4
    burn = max(600, steps_per_chain // 4)
    dbl_p = ctypes.POINTER(ctypes.c_double)
    rng = np.random.default_rng(20261223 + 37 * mcmc_kind)

    chains: List[np.ndarray] = []
    accs: List[float] = []
    for ci in range(n_chains):
        init_p = np.clip(
            x_center[:dim] + rng.normal(0.0, 0.35 * step_scale[:dim]),
            p_min[:dim] + 1e-4 * (p_max[:dim] - p_min[:dim]),
            p_max[:dim] - 1e-4 * (p_max[:dim] - p_min[:dim]),
        ).astype(np.float64)
        buf = np.empty((steps_per_chain, 8), dtype=np.float64)
        acc = ctypes.c_double(0.0)
        rc = int(lib.run_torture_mcmc(
            int(mcmc_kind), int(steps_per_chain), int(burn), ctypes.c_uint64(20261223 + 1009 * ci + 97 * mcmc_kind),
            init_p.ctypes.data_as(dbl_p),
            np.ascontiguousarray(step_scale[:dim], dtype=np.float64).ctypes.data_as(dbl_p),
            np.ascontiguousarray(p_min[:dim], dtype=np.float64).ctypes.data_as(dbl_p),
            np.ascontiguousarray(p_max[:dim], dtype=np.float64).ctypes.data_as(dbl_p),
            float(mnu_eV), float(rd_scale), float(rs_scale), int(n_grid), -9.0,
            *ds.cpp_pointers(),
            buf.ctypes.data_as(dbl_p),
            ctypes.byref(acc),
        ))
        if rc != 0:
            raise RuntimeError(f"run_torture_mcmc(kind={mcmc_kind}, chain={ci}) failed RC={rc}")
        chains.append(buf[burn:, :])
        accs.append(float(acc.value))

    r1 = compute_gelman_rubin_r1([c[:, :dim] for c in chains])
    post = np.vstack(chains)
    ess_p3 = sum(estimate_ess_1d(c[:, 3]) for c in chains)
    ess_p4 = sum(estimate_ess_1d(c[:, 4]) for c in chains) if dim == 5 else 0.0
    return {"post": post, "r_minus_1": r1, "acc": float(np.mean(accs)), "ess_p3": ess_p3, "ess_p4": ess_p4}


def run_all_strikes(
    lib: ctypes.CDLL,
    datasets_by_sn: Dict[str, DatasetBundle],
    primary_sn: str,
    strikes: Sequence[int],
    out_dir: Path,
    rd_scale: float,
    rs_scale: float,
    cal_note: str,
    n_grid: int = 451,
    steps_1d: int = 7000,
    steps_2d: int = 12000,
) -> Dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    t_all = time.perf_counter()
    ds_main = datasets_by_sn[primary_sn]
    results: Dict[str, Any] = {"primary_sn": primary_sn, "strikes": {}}
    report: List[str] = []

    report.append("=" * 116)
    report.append(f"5-STRIKE TORTURE TEST FOR VCDM-M2 (q=4, m=1, f_dyn=1) | PRIMARY SN CATALOG: {primary_sn}")
    report.append(f"Date: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')} | C++17 | {cal_note}")
    report.append("=" * 116)

    # STRIKE 1
    s1_res: Dict[str, Any] = {}
    if 1 in strikes:
        print("\n>>> [STRIKE 1/5] 5-catalog SN matrix + 8-start Strong Rivals (LCDM, wCDM, CPL, BA, VCDM)...")
        report.append("")
        report.append("STRIKE 1. FULL 5-CATALOG SN MATRIX + 8-START OPTIMIZATION OF STRONG RIVALS")
        report.append("-" * 116)
        report.append(f"  {'Dataset':13s} | {'N':>4s} | {'q (MCMC ±1σ)':>13s} | {'|q-4|':>5s} | "
                      f"{'Δχ²(M2)':>8s} | {'Δχ²(Mq)':>8s} | {'Δχ²(wCDM)':>9s} | {'Δχ²(CPL)':>8s} | {'Δχ²(BA)':>8s} | "
                      f"{'ΔBIC(M2-CPL)':>12s} | {'Verdict':>9s}")
        report.append("  " + "-" * 112)

        for sn_key, ds in datasets_by_sn.items():
            ln_n = math.log(max(ds.n_data, 1))
            f_l = fit_multistart(lib, ds, "lcdm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            f_w = fit_multistart(lib, ds, "wcdm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            f_m2 = fit_multistart(lib, ds, "vcdm_fixed", fixed_q=4.0, fixed_m=1.0, fixed_fdyn=1.0, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            f_mq = fit_multistart(lib, ds, "vcdm_q", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            f_cpl = fit_multistart(lib, ds, "cpl", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            f_ba = fit_multistart(lib, ds, "ba", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)

            mc = run_cpp_mcmc(
                lib, ds, mcmc_kind=0,
                x_center=f_mq["x"], step_scale=np.array([0.35, 0.00012, 0.0012, 0.25]),
                p_min=np.array([50.0, 0.018, 0.07, 1.8]), p_max=np.array([85.0, 0.027, 0.17, 8.5]),
                n_chains=4, steps_per_chain=steps_1d, mnu_eV=0.06, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid,
            )
            qs = mc["post"][:, 3]
            qm, qsd = float(np.mean(qs)), float(np.std(qs, ddof=1))
            z4 = abs(qm - 4.0) / max(qsd, 1e-9)
            z3 = abs(qm - 3.0) / max(qsd, 1e-9)

            dc_m2 = f_m2["chi2"] - f_l["chi2"]
            dc_mq = f_mq["chi2"] - f_l["chi2"]
            dc_w = f_w["chi2"] - f_l["chi2"]
            dc_cpl = f_cpl["chi2"] - f_l["chi2"]
            dc_ba = f_ba["chi2"] - f_l["chi2"]
            dbic_m2_vs_cpl = dc_m2 - (dc_cpl + 2.0 * ln_n)
            v1 = "PASS" if (z4 <= 1.5 and z3 >= 2.0) else ("FAIL" if z4 > 2.0 else "BORDER")

            s1_res[sn_key] = {
                "n_data": ds.n_data, "ln_n": ln_n,
                "q_mean": qm, "q_std": qsd, "q_map": float(f_mq["x"][3]),
                "z4": z4, "z3": z3, "r1": mc["r_minus_1"], "ess": mc["ess_p3"],
                "fit_lcdm": f_l, "fit_wcdm": f_w, "fit_m2": f_m2, "fit_mq": f_mq,
                "fit_cpl": f_cpl, "fit_ba": f_ba,
                "dc_m2": dc_m2, "dc_mq": dc_mq, "dc_w": dc_w, "dc_cpl": dc_cpl, "dc_ba": dc_ba,
                "dbic_m2_vs_cpl": dbic_m2_vs_cpl, "verdict": v1,
            }
            report.append(
                f"  {sn_key:13s} | {ds.n_data:4d} | {qm:5.3f} ± {qsd:5.3f} | {z4:4.2f}σ | "
                f"{dc_m2:+8.3f} | {dc_mq:+8.3f} | {dc_w:+9.3f} | {dc_cpl:+8.3f} | {dc_ba:+8.3f} | "
                f"{dbic_m2_vs_cpl:+12.2f} | {v1:>9s}"
            )
            print(f"    [{sn_key:12s}] q = {qm:.3f}±{qsd:.3f} ({z4:.2f}σ from 4) | "
                  f"Δχ²: M2={dc_m2:+.2f}, CPL={dc_cpl:+.2f}, BA={dc_ba:+.2f} | R-1={mc['r_minus_1']:.4f}")
        results["strikes"][1] = s1_res

    # STRIKE 2
    if 2 in strikes:
        print(f"\n>>> [STRIKE 2/5] 2D (q, m) stress test on {primary_sn} (5D adaptive C++ MCMC)...")
        f_qm = fit_multistart(lib, ds_main, "vcdm_qm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
        int_nodes = {}
        for (qi, mi) in [(3.0, 1.0), (4.0, 1.0), (5.0, 1.0), (4.0, 2.0), (5.0, 2.0), (3.0, 2.0)]:
            fn = fit_multistart(lib, ds_main, "vcdm_fixed", fixed_q=qi, fixed_m=mi, fixed_fdyn=1.0, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            int_nodes[(qi, mi)] = fn["chi2"]

        mc2 = run_cpp_mcmc(
            lib, ds_main, mcmc_kind=1,
            x_center=f_qm["x"], step_scale=np.array([0.35, 0.00012, 0.0012, 0.35, 0.35]),
            p_min=np.array([50.0, 0.018, 0.07, 2.0, 0.25]), p_max=np.array([85.0, 0.027, 0.17, 6.5, 3.5]),
            n_chains=4, steps_per_chain=steps_2d, mnu_eV=0.06, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid,
        )
        q2, m2 = mc2["post"][:, 3], mc2["post"][:, 4]
        corr_qm = float(np.corrcoef(q2, m2)[0, 1])
        mu_2d = np.array([float(np.mean(q2)), float(np.mean(m2))])
        dc2_41_vs_2d = int_nodes[(4.0, 1.0)] - f_qm["chi2"]
        dc2_52_vs_41 = int_nodes[(5.0, 2.0)] - int_nodes[(4.0, 1.0)]
        dc2_42_vs_41 = int_nodes[(4.0, 2.0)] - int_nodes[(4.0, 1.0)]

        if dc2_41_vs_2d > 6.18:
            v2 = f"FAIL ((4,1) outside 2σ 2D contour: Δχ²={dc2_41_vs_2d:+.2f})"
        elif abs(corr_qm) > 0.85 and abs(dc2_52_vs_41) < 2.0:
            v2 = f"DEGENERATE (strong ridge corr(q,m)={corr_qm:+.2f}: (5,2) nearly indistinguishable from (4,1), Δχ²={dc2_52_vs_41:+.2f})"
        else:
            v2 = f"PASS ((4,1) inside 2D contour, Δχ²(2D)={dc2_41_vs_2d:+.2f}, (5,2) worse by {dc2_52_vs_41:+.2f})"

        s2_res = {
            "fit_qm": f_qm, "int_nodes": int_nodes, "mc": mc2,
            "q_mean": float(mu_2d[0]), "q_std": float(np.std(q2, ddof=1)),
            "m_mean": float(mu_2d[1]), "m_std": float(np.std(m2, ddof=1)),
            "corr_qm": corr_qm, "dc2_41_vs_2d": dc2_41_vs_2d,
            "dc2_52_vs_41": dc2_52_vs_41, "dc2_42_vs_41": dc2_42_vs_41, "verdict": v2,
        }
        results["strikes"][2] = s2_res
        report.append("")
        report.append(f"STRIKE 2. 2D EXPONENT TEST (q, m) IN Omega_DE ~ R_H^(q-1)*(dR_H/dt)^m ({primary_sn})")
        report.append("-" * 116)
        report.append(f"  5D MCMC convergence: R-1 = {mc2['r_minus_1']:.4f} | N_eff(q)={mc2['ess_p3']:.0f}, N_eff(m)={mc2['ess_p4']:.0f} | acc={100*mc2['acc']:.1f}%")
        report.append(f"  Posterior: q = {s2_res['q_mean']:.3f} ± {s2_res['q_std']:.3f} | m = {s2_res['m_mean']:.3f} ± {s2_res['m_std']:.3f} | corr(q, m) = {corr_qm:+.3f}")
        report.append(f"  2D MAP: (q={f_qm['x'][3]:.3f}, m={f_qm['x'][4]:.3f}), χ²={f_qm['chi2']:.3f} | Δχ²((4,1) − 2D MAP) = {dc2_41_vs_2d:+.3f}")
        report.append(f"  Integer nodes Δχ² relative to (4, 1): "
                      f"(3,1)={int_nodes[(3.0,1.0)]-int_nodes[(4.0,1.0)]:+.2f} | "
                      f"(5,1)={int_nodes[(5.0,1.0)]-int_nodes[(4.0,1.0)]:+.2f} | "
                      f"(4,2)={dc2_42_vs_41:+.2f} | (5,2)={dc2_52_vs_41:+.2f} | (3,2)={int_nodes[(3.0,2.0)]-int_nodes[(4.0,1.0)]:+.2f}")
        report.append(f"  >>> STRIKE 2 VERDICT: {v2}")
        print(f"    2D (q,m): q={s2_res['q_mean']:.2f}±{s2_res['q_std']:.2f}, m={s2_res['m_mean']:.2f}±{s2_res['m_std']:.2f}, "
              f"corr={corr_qm:+.3f}, Δχ²(5,2 vs 4,1)={dc2_52_vs_41:+.2f}")

    # STRIKE 3
    if 3 in strikes:
        print(f"\n>>> [STRIKE 3/5] Bare cosmological constant Λ₀ test (f_dyn in [0, 1.8]) on {primary_sn}...")
        f_grid = np.linspace(0.0, 1.8, 19)
        prof_f = np.empty_like(f_grid)
        x_warm = np.array([67.8, 0.02235, 0.1195], dtype=np.float64)
        for i, fv in enumerate(f_grid):
            def _obj_f(x: np.ndarray, _fv: float = float(fv)) -> float:
                if x[0] < 45.0 or x[0] > 95.0 or x[1] < 0.017 or x[1] > 0.028 or x[2] < 0.06 or x[2] > 0.20:
                    return 1e25
                return eval_chi2(lib, ds_main, 0, x[0], x[1], x[2], 4.0, 1.0, _fv, 0.06, rd_scale, rs_scale, n_grid)[0]
            rf = minimize(_obj_f, x_warm, method="Nelder-Mead", options={"xatol": 2e-4, "fatol": 2e-4, "maxiter": 350})
            x_warm = rf.x.copy()
            prof_f[i] = float(rf.fun)

        f_fd = fit_multistart(lib, ds_main, "vcdm_fdyn", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
        c2_f0 = float(prof_f[0])
        c2_f05 = float(np.interp(0.5, f_grid, prof_f))
        c2_f10 = float(np.interp(1.0, f_grid, prof_f))
        c2_f15 = float(np.interp(1.5, f_grid, prof_f))
        c2_min = min(float(np.min(prof_f)), f_fd["chi2"])

        mc3 = run_cpp_mcmc(
            lib, ds_main, mcmc_kind=2,
            x_center=np.array([f_fd["x"][0], f_fd["x"][1], f_fd["x"][2], np.clip(f_fd["x"][3], 0.1, 1.7)]),
            step_scale=np.array([0.35, 0.00012, 0.0012, 0.25]),
            p_min=np.array([50.0, 0.018, 0.07, 0.0]), p_max=np.array([85.0, 0.027, 0.17, 1.8]),
            n_chains=4, steps_per_chain=steps_1d, mnu_eV=0.06, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid,
        )
        fs = mc3["post"][:, 3]
        fm, fsd = float(np.mean(fs)), float(np.std(fs, ddof=1))
        fp16, fp50, fp84 = [float(v) for v in np.percentile(fs, [15.865, 50.0, 84.135])]
        frac_lt_01 = float(np.mean(fs < 0.10))

        dc_0_vs_1 = c2_f0 - c2_f10
        dc_05_vs_1 = c2_f05 - c2_f10
        dc_15_vs_1 = c2_f15 - c2_f10
        dc_1_vs_min = c2_f10 - c2_min

        if dc_1_vs_min > 4.0:
            v3 = f"FAIL (pure VCDM-M2 f_dyn=1 excluded >2σ: Δχ²={dc_1_vs_min:+.2f})"
        elif dc_0_vs_1 < 4.0:
            v3 = f"WEAK (ΛCDM f=0 not excluded at 2σ: Δχ²(f=0 vs 1)={dc_0_vs_1:+.2f})"
        elif abs(dc_05_vs_1) < 1.5 and abs(dc_15_vs_1) < 1.5:
            v3 = f"DEGENERATE (ΛCDM f=0 disfavored Δχ²={dc_0_vs_1:+.2f}, but flat Λ₀ plateau: f=0.5 mix and f=1.5 AdS within ~1σ)"
        else:
            v3 = f"PASS (f_dyn=1 near minimum, ΛCDM excluded by Δχ²={dc_0_vs_1:+.2f})"

        s3_res = {
            "f_grid": f_grid, "prof_f": prof_f, "fit_fd": f_fd, "mc": mc3,
            "f_mean": fm, "f_std": fsd, "f_p16": fp16, "f_p50": fp50, "f_p84": fp84,
            "dc_0_vs_1": dc_0_vs_1, "dc_05_vs_1": dc_05_vs_1, "dc_15_vs_1": dc_15_vs_1,
            "dc_1_vs_min": dc_1_vs_min, "frac_lt_01": frac_lt_01, "verdict": v3,
        }
        results["strikes"][3] = s3_res
        report.append("")
        report.append(f"STRIKE 3. BARE COSMOLOGICAL CONSTANT Λ₀ TEST: MIXTURE Λ₀ + VCDM-M2 ({primary_sn}, f_dyn in [0, 1.8])")
        report.append("-" * 116)
        report.append(f"  4D MCMC convergence: R-1 = {mc3['r_minus_1']:.4f} | N_eff(f_dyn)={mc3['ess_p3']:.0f}")
        report.append(f"  f_dyn (mean ± 1σ) = {fm:.3f} ± {fsd:.3f} | median [68%] = {fp50:.3f} [{fp16:.3f}, {fp84:.3f}] | P(f<0.1)={100*frac_lt_01:.2f}%")
        report.append(f"  Profile Δχ² relative to f_dyn=1.0 (pure VCDM-M2, Λ₀=0):")
        report.append(f"    f=0.0 (ΛCDM): {dc_0_vs_1:+.2f} | f=0.5 (50/50 Λ₀): {dc_05_vs_1:+.2f} | "
                      f"f=1.0 (Λ₀=0): +0.00 | f=1.5 (AdS Λ₀<0): {dc_15_vs_1:+.2f} | best f={f_fd['x'][3]:.2f}: {-dc_1_vs_min:+.2f}")
        report.append(f"  >>> STRIKE 3 VERDICT: {v3}")
        print(f"    f_dyn={fm:.3f}±{fsd:.3f} | Δχ² vs f=1: ΛCDM(0)={dc_0_vs_1:+.2f}, mix(0.5)={dc_05_vs_1:+.2f}, AdS(1.5)={dc_15_vs_1:+.2f}")

    # STRIKE 4
    if 4 in strikes:
        print(f"\n>>> [STRIKE 4/5] DESI DR2 Jackknife (Leave-One-z-Bin-Out) on {primary_sn}...")
        z_sorted = np.sort(ds_main.bao_z)
        z_bins: List[float] = []
        for zv in z_sorted:
            if not z_bins or abs(float(zv) - z_bins[-1]) > 0.015:
                z_bins.append(float(zv))

        base_m2_dc = s1_res[primary_sn]["dc_m2"] if primary_sn in s1_res else (
            fit_multistart(lib, ds_main, "vcdm_fixed", fixed_q=4.0, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)["chi2"]
            - fit_multistart(lib, ds_main, "lcdm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)["chi2"]
        )
        base_q_map = s1_res[primary_sn]["q_map"] if primary_sn in s1_res else float(
            fit_multistart(lib, ds_main, "vcdm_q", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)["x"][3]
        )

        report.append("")
        report.append(f"STRIKE 4. DESI DR2 JACKKNIFE: LEAVE-ONE-z-BIN-OUT (EXACT COVARIANCE MARGINALIZATION, {primary_sn})")
        report.append("-" * 116)
        report.append(f"  Baseline (all {len(z_bins)} bins): q_MAP = {base_q_map:.3f}, Δχ²(VCDM-M2 vs ΛCDM) = {base_m2_dc:+.3f}")
        report.append(f"  {'Dropped bin z':>14s} | {'Dropped pts':>12s} | {'q_MAP':>7s} | {'Δq_MAP':>8s} | {'Δχ²(M2 vs Λ)':>13s} | {'Signal loss':>15s}")
        report.append("  " + "-" * 85)

        s4_rows: List[Dict[str, Any]] = []
        max_dq = 0.0
        min_signal_dc = 0.0
        worst_bin = -1.0
        for zb in z_bins:
            ds_sub, n_drop = ds_main.clone_dropping_bao_z(zb, z_tol=0.015)
            fl = fit_multistart(lib, ds_sub, "lcdm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            fm2 = fit_multistart(lib, ds_sub, "vcdm_fixed", fixed_q=4.0, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            fmq = fit_multistart(lib, ds_sub, "vcdm_q", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            dc_sub = fm2["chi2"] - fl["chi2"]
            qm_sub = float(fmq["x"][3])
            dq = qm_sub - base_q_map
            loss_pct = 100.0 * (1.0 - dc_sub / base_m2_dc) if base_m2_dc < -1e-6 else 0.0
            if abs(dq) > abs(max_dq):
                max_dq = dq
                worst_bin = zb
            if dc_sub > min_signal_dc or min_signal_dc == 0.0:
                min_signal_dc = dc_sub
            s4_rows.append({"z_drop": zb, "n_drop": n_drop, "q_map": qm_sub, "dq": dq, "dc_m2": dc_sub, "loss_pct": loss_pct})
            report.append(f"  z = {zb:6.3f}     | {n_drop:12d} | {qm_sub:7.3f} | {dq:+8.3f} | {dc_sub:+13.3f} | {loss_pct:+14.1f}%")
            print(f"    drop z={zb:.3f} (-{n_drop} pts): q_MAP={qm_sub:.3f} (Δq={dq:+.3f}), Δχ²(M2)={dc_sub:+.2f}")

        if abs(max_dq) > 0.35 or (base_m2_dc < -2.0 and min_signal_dc > 0.5 * base_m2_dc):
            v4 = f"FRAGILE (strong dependence on z={worst_bin:.3f}: max|Δq|={abs(max_dq):.3f}, weakest Δχ²={min_signal_dc:+.2f})"
        else:
            v4 = f"PASS (robust across all {len(z_bins)} bins: max|Δq|={abs(max_dq):.3f}, Δχ² stays <= {min_signal_dc:+.2f})"
        report.append(f"  >>> STRIKE 4 VERDICT: {v4}")
        results["strikes"][4] = {"rows": s4_rows, "base_q": base_q_map, "base_dc": base_m2_dc, "verdict": v4}

    # STRIKE 5
    if 5 in strikes:
        print(f"\n>>> [STRIKE 5/5] Late Universe WITHOUT Planck CMB (DESI DR2 + SN + BBN ombh2 only)...")
        report.append("")
        report.append("STRIKE 5. LATE UNIVERSE WITHOUT PLANCK CMB (DESI DR2 + SN + BBN ombh2 = 0.02218 ± 0.00055 ONLY)")
        report.append("-" * 116)
        report.append(f"  {'Dataset (no CMB)':18s} | {'q_MAP':>7s} | {'q (MCMC ±1σ)':>14s} | {'|q-4|':>6s} | {'Δχ²(M2 vs Λ)':>13s} | {'Δχ²(Mq vs Λ)':>13s} | {'H0(M2)':>7s}")
        report.append("  " + "-" * 100)

        s5_res: Dict[str, Any] = {}
        q_prof_grid = np.linspace(2.2, 6.2, 21)
        for sn_key, ds in datasets_by_sn.items():
            ds_bbn = ds.clone_with_bbn_only()
            fl = fit_multistart(lib, ds_bbn, "lcdm", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            fm2 = fit_multistart(lib, ds_bbn, "vcdm_fixed", fixed_q=4.0, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            fmq = fit_multistart(lib, ds_bbn, "vcdm_q", rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid)
            mc5 = run_cpp_mcmc(
                lib, ds_bbn, mcmc_kind=0,
                x_center=fmq["x"], step_scale=np.array([0.80, 0.00045, 0.0040, 0.45]),
                p_min=np.array([50.0, 0.018, 0.06, 1.8]), p_max=np.array([85.0, 0.027, 0.19, 8.5]),
                n_chains=4, steps_per_chain=steps_1d, mnu_eV=0.06, rd_scale=rd_scale, rs_scale=rs_scale, n_grid=n_grid,
            )
            qs5 = mc5["post"][:, 3]
            qm5, qsd5 = float(np.mean(qs5)), float(np.std(qs5, ddof=1))
            z4_5 = abs(qm5 - 4.0) / max(qsd5, 1e-9)
            dc_m2_5 = fm2["chi2"] - fl["chi2"]
            dc_mq_5 = fmq["chi2"] - fl["chi2"]

            prof5 = None
            if sn_key == primary_sn:
                prof5 = np.empty_like(q_prof_grid)
                xw5 = fm2["x"].copy()
                for iq, qv in enumerate(q_prof_grid):
                    def _obj_q5(x: np.ndarray, _qv: float = float(qv)) -> float:
                        if x[0] < 45.0 or x[0] > 95.0 or x[1] < 0.017 or x[1] > 0.028 or x[2] < 0.06 or x[2] > 0.20:
                            return 1e25
                        return eval_chi2(lib, ds_bbn, 0, x[0], x[1], x[2], _qv, 1.0, 1.0, 0.06, rd_scale, rs_scale, n_grid)[0]
                    r5p = minimize(_obj_q5, xw5, method="Nelder-Mead", options={"xatol": 2e-4, "fatol": 2e-4, "maxiter": 350})
                    xw5 = r5p.x.copy()
                    prof5[iq] = float(r5p.fun)

            s5_res[sn_key] = {
                "q_map": float(fmq["x"][3]), "q_mean": qm5, "q_std": qsd5, "z4": z4_5,
                "dc_m2": dc_m2_5, "dc_mq": dc_mq_5, "H0_m2": float(fm2["x"][0]),
                "r1": mc5["r_minus_1"], "q_prof_grid": q_prof_grid, "prof_chi2": prof5,
            }
            report.append(
                f"  {sn_key:18s} | {float(fmq['x'][3]):7.3f} | {qm5:5.3f} ± {qsd5:6.3f} | {z4_5:5.2f}σ | "
                f"{dc_m2_5:+13.3f} | {dc_mq_5:+13.3f} | {float(fm2['x'][0]):7.2f}"
            )
            print(f"    [NO-CMB {sn_key:11s}] q={qm5:.2f}±{qsd5:.2f} ({z4_5:.2f}σ from 4), Δχ²(M2)={dc_m2_5:+.2f}")

        r5m = s5_res[primary_sn]
        if r5m["q_std"] > 1.3:
            v5 = f"WEAK/UNCONSTRAINED (without Planck σ_q={r5m['q_std']:.2f} > 1.3)"
        elif r5m["z4"] > 2.0:
            v5 = f"FAIL (without Planck q shifts by {r5m['z4']:.2f}σ from 4.0 -> q={r5m['q_mean']:.2f}±{r5m['q_std']:.2f})"
        else:
            v5 = f"PASS (without Planck, late-time geometry yields q={r5m['q_mean']:.2f}±{r5m['q_std']:.2f}, Δχ²(M2)={r5m['dc_m2']:+.2f})"
        report.append(f"  >>> STRIKE 5 VERDICT ({primary_sn}): {v5}")
        results["strikes"][5] = {"by_sn": s5_res, "verdict": v5}

    elapsed = time.perf_counter() - t_all
    report.append("")
    report.append("=" * 116)
    report.append(f"5-STRIKE TORTURE TEST completed in {elapsed:.1f} s.")
    report.append("=" * 116)

    rep_text = "\n".join(report)
    rep_path = out_dir / f"torture_report_{primary_sn}.txt"
    rep_path.write_text(rep_text, encoding="utf-8")
    print("\n" + rep_text)
    print(f"[OK] Report saved: {rep_path}")

    png_path = out_dir / f"torture_dashboard_{primary_sn}.png"
    _plot_torture_dashboard(png_path, primary_sn, results)
    print(f"[OK] 6-panel dashboard saved: {png_path}")

    results["report_path"] = str(rep_path)
    results["png_path"] = str(png_path)
    return results


def _plot_torture_dashboard(png_path: Path, primary_sn: str, results: Dict[str, Any]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sn_disp = {"none": "No SN (CMB+BAO)", "pantheonplus": "Pantheon+", "desdovekie": "DES-Dovekie", "desy5": "DESY5", "union3": "Union3"}
    primary_disp = sn_disp.get(primary_sn, primary_sn)
    fig, axes = plt.subplots(2, 3, figsize=(17.5, 10.2), dpi=200)
    fig.suptitle(rf"Five-Part Background Robustness Test for VCDM-M2 ($q=4,\; m=1,\; f_{{\mathrm{{dyn}}}}=1$) — Primary Catalog: {primary_disp}",
                 fontsize=13, fontweight="bold")
    st = results["strikes"]

    ax = axes[0, 0]
    if 1 in st and st[1]:
        names = list(st[1].keys())
        y_pos = np.arange(len(names))
        q_m = [st[1][k]["q_mean"] for k in names]
        q_s = [st[1][k]["q_std"] for k in names]
        ax.errorbar(q_m, y_pos, xerr=q_s, fmt="o", color="#1f4e79", ecolor="#2e86c1", capsize=4, lw=2.0, ms=7)
        ax.axvline(4.0, color="#1e8449", ls="--", lw=1.8, label=r"$q = 4$ (VCDM-M2)")
        ax.axvline(3.0, color="#c0392b", ls=":", lw=1.3, label=r"$q = 3$")
        ax.axvline(5.0, color="#8e44ad", ls=":", lw=1.3, label=r"$q = 5$")
        ax.set_yticks(y_pos)
        ax.set_yticklabels([sn_disp.get(n, n) for n in names], fontsize=9.2)
        ax.set_xlabel(r"Dimension exponent $q$ (mean $\pm 1\sigma$)")
        ax.set_title(r"Test 1: Stability of $q$ Across 5 SN Catalogs")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    ax = axes[0, 1]
    if 2 in st:
        post2 = st[2]["mc"]["post"]
        q2, m2 = post2[:, 3], post2[:, 4]
        stride = max(1, q2.size // 4500)
        ax.scatter(q2[::stride], m2[::stride], s=5, alpha=0.22, color="#2e86c1")
        ax.scatter([4.0], [1.0], color="#1e8449", s=110, marker="*", zorder=6, label="(4, 1) VCDM-M2")
        ax.scatter([5.0], [2.0], color="#8e44ad", s=65, marker="s", zorder=6, label="(5, 2)")
        ax.scatter([4.0], [2.0], color="#d35400", s=65, marker="^", zorder=6, label="(4, 2)")
        ax.scatter([3.0], [1.0], color="#c0392b", s=65, marker="x", zorder=6, label="(3, 1)")
        ax.set_xlabel(r"Dimension exponent $q$")
        ax.set_ylabel(r"Horizon-rate exponent $m$")
        ax.set_title(rf"Test 2: 2D $(q, m)$ Degeneracy Ridge ($\rho = {st[2]['corr_qm']:+.2f}$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, loc="upper left")

    ax = axes[0, 2]
    if 3 in st:
        fg, pf = st[3]["f_grid"], st[3]["prof_f"]
        dc = pf - float(np.min(pf))
        ax.plot(fg, dc, color="#1f4e79", lw=2.3, label=r"Profile $\Delta\chi^2(f_{\mathrm{dyn}})$")
        ax.axvline(0.0, color="black", ls=":", lw=1.4, label=r"$f_{\mathrm{dyn}}=0$ ($\Lambda$CDM)")
        ax.axvline(1.0, color="#1e8449", ls="--", lw=1.8, label=r"$f_{\mathrm{dyn}}=1$ (pure VCDM-M2, $\Lambda_0=0$)")
        ax.axhline(1.0, color="gray", ls=":", lw=1.0)
        ax.axhline(4.0, color="gray", ls="-.", lw=1.0)
        ax.set_ylim(-0.3, min(20.0, max(6.0, float(np.max(dc)) * 1.1)))
        ax.set_xlabel(r"Dynamic VCDM-M2 fraction $f_{\mathrm{dyn}}$ ($\Omega_{\Lambda 0}/\Omega_{\mathrm{DE},0} = 1 - f_{\mathrm{dyn}}$)")
        ax.set_ylabel(r"$\Delta\chi^2 = \chi^2(f_{\mathrm{dyn}}) - \chi^2_{\min}$")
        ax.set_title(rf"Test 3: Bare $\Lambda_0$ Test ($f_{{\mathrm{{dyn}}}} = {st[3]['f_mean']:.3f} \pm {st[3]['f_std']:.3f}$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    ax = axes[1, 0]
    if 4 in st and st[4]["rows"]:
        rows = st[4]["rows"]
        lbls = [f"w/o {r['z_drop']:.2f}" for r in rows]
        xp = np.arange(len(rows))
        qm_j = [r["q_map"] for r in rows]
        ax.bar(xp, qm_j, color="#5499c7", edgecolor="#1b4f72", alpha=0.8)
        ax.axhline(4.0, color="#1e8449", ls="--", lw=1.6, label=r"$q = 4.0$")
        ax.axhline(st[4]["base_q"], color="#d35400", ls="-", lw=1.5, label=rf"Baseline ($q = {st[4]['base_q']:.2f}$)")
        ax.set_xticks(xp)
        ax.set_xticklabels(lbls, rotation=25, fontsize=8.4)
        ax.set_ylim(max(2.5, min(qm_j) - 0.4), max(qm_j) + 0.4)
        ax.set_xlabel(r"Dropped DESI DR2 bin $z_{\mathrm{eff}}$")
        ax.set_ylabel(r"$q_{\mathrm{MAP}}$ after dropping bin")
        ax.set_title("Test 4: DESI DR2 Jackknife (Leave-One-Bin-Out)")
        ax.grid(alpha=0.25, axis="y")
        ax.legend(fontsize=8)

    ax = axes[1, 1]
    if 5 in st and primary_sn in st[5]["by_sn"] and st[5]["by_sn"][primary_sn]["prof_chi2"] is not None:
        r5 = st[5]["by_sn"][primary_sn]
        qg = r5["q_prof_grid"]
        dc5 = r5["prof_chi2"] - float(np.min(r5["prof_chi2"]))
        ax.plot(qg, dc5, color="#8e44ad", lw=2.3, label=f"NO-CMB (DESI+{primary_disp}+BBN)")
        ax.axvline(4.0, color="#1e8449", ls="--", lw=1.6, label=r"$q = 4.0$")
        ax.axhline(1.0, color="gray", ls=":", lw=1.0)
        ax.axhline(4.0, color="gray", ls="-.", lw=1.0)
        ax.set_ylim(-0.3, min(18.0, max(6.0, float(np.percentile(dc5, 85)))))
        ax.set_xlabel(r"Dimension exponent $q$")
        ax.set_ylabel(r"$\Delta\chi^2$ (no Planck CMB)")
        ax.set_title(rf"Test 5: Late Universe Without CMB ($q = {r5['q_mean']:.2f} \pm {r5['q_std']:.2f}$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8)

    ax = axes[1, 2]
    if 1 in st and primary_sn in st[1]:
        r1 = st[1][primary_sn]
        ln_n = r1["ln_n"]
        m_lbls = [r"$\Lambda$CDM", "VCDM-M2\n($q=4$)", "VCDM-Mq\n(free $q$)", "wCDM", "CPL\n(8-start)", "BA\n(8-start)"]
        dbics = [
            0.0,
            r1["dc_m2"],
            r1["dc_mq"] + ln_n,
            r1["dc_w"] + ln_n,
            r1["dc_cpl"] + 2.0 * ln_n,
            r1["dc_ba"] + 2.0 * ln_n,
        ]
        cols = ["#7f8c8d", "#1e8449", "#2e86c1", "#f39c12", "#c0392b", "#8e44ad"]
        xp = np.arange(len(m_lbls))
        ax.bar(xp, dbics, color=cols, alpha=0.85, edgecolor="black", lw=0.6)
        ax.axhline(0.0, color="black", lw=1.0)
        ax.set_xticks(xp)
        ax.set_xticklabels(m_lbls, fontsize=8.5)
        ax.set_ylabel(r"$\Delta$BIC vs $\Lambda$CDM (lower = better)")
        ax.set_title(rf"Test 1b: $\Delta\mathrm{{BIC}}$ vs Strong Rivals ({primary_disp})")
        ax.grid(alpha=0.25, axis="y")

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(str(png_path), dpi=200)
    plt.close(fig)


def build_mock_dataset(lib: ctypes.CDLL, name: str = "mock_q4", q_true: float = 4.0) -> DatasetBundle:
    H0_t, ombh2_t, omch2_t = 67.34, 0.02225, 0.1190
    tmp_m = np.array([1.75, 301.5, ombh2_t], dtype=np.float64)
    tmp_ic = np.eye(3, dtype=np.float64)
    info = np.zeros(8, dtype=np.float64)
    dbl_p = ctypes.POINTER(ctypes.c_double)
    int_p = ctypes.POINTER(ctypes.c_int)
    lib.eval_torture_chi2(
        0, H0_t, ombh2_t, omch2_t, q_true, 1.0, 1.0, 0.06,
        DEFAULT_RD_SCALE, DEFAULT_RS_STAR_SCALE, 451, -9.0,
        1, tmp_m.ctypes.data_as(dbl_p), tmp_ic.ctypes.data_as(dbl_p),
        0, None, None, None, None, 0, None, None, None, None, None, 1.0,
        info.ctypes.data_as(dbl_p),
    )
    rd_t, R_t, lA_t = float(info[3]), float(info[4]), float(info[5])

    bao_specs = [
        (0.295, 0, 0.011),
        (0.510, 1, 0.011), (0.510, 2, 0.018),
        (0.706, 1, 0.010), (0.706, 2, 0.015),
        (0.934, 1, 0.008), (0.934, 2, 0.012),
        (1.321, 1, 0.012), (1.321, 2, 0.018),
        (1.484, 1, 0.022), (1.484, 2, 0.032),
        (2.330, 1, 0.015), (2.330, 2, 0.016),
    ]
    bao_z = np.array([s[0] for s in bao_specs], dtype=np.float64)
    bao_tp = np.array([s[1] for s in bao_specs], dtype=np.int32)
    bao_val = np.zeros(len(bao_specs), dtype=np.float64)
    bao_sig = np.zeros(len(bao_specs), dtype=np.float64)
    for i, (z, tp, rel_s) in enumerate(bao_specs):
        z1 = np.array([z], dtype=np.float64)
        t1 = np.array([tp], dtype=np.int32)
        v1 = np.array([0.0], dtype=np.float64)
        ic1 = np.array([[1.0]], dtype=np.float64)
        c2_1 = float(lib.eval_torture_chi2(
            0, H0_t, ombh2_t, omch2_t, q_true, 1.0, 1.0, 0.06,
            DEFAULT_RD_SCALE, DEFAULT_RS_STAR_SCALE, 451, -9.0,
            0, tmp_m.ctypes.data_as(dbl_p), tmp_ic.ctypes.data_as(dbl_p),
            1, z1.ctypes.data_as(dbl_p), t1.ctypes.data_as(int_p), v1.ctypes.data_as(dbl_p), ic1.ctypes.data_as(dbl_p),
            0, None, None, None, None, None, 1.0, info.ctypes.data_as(dbl_p),
        ))
        pred = math.sqrt(max(c2_1, 0.0))
        bao_val[i] = pred
        bao_sig[i] = rel_s * pred
    bao_ic = np.diag(1.0 / (bao_sig ** 2))

    sn_z = np.geomspace(0.02, 1.50, 50).astype(np.float64)
    sn_mag = np.zeros(50, dtype=np.float64)
    for i, z in enumerate(sn_z):
        z1 = np.array([float(z)], dtype=np.float64)
        t1 = np.array([1], dtype=np.int32)
        v1 = np.array([0.0], dtype=np.float64)
        ic1 = np.array([[1.0]], dtype=np.float64)
        c2_1 = float(lib.eval_torture_chi2(
            0, H0_t, ombh2_t, omch2_t, q_true, 1.0, 1.0, 0.06,
            DEFAULT_RD_SCALE, DEFAULT_RS_STAR_SCALE, 451, -9.0,
            0, tmp_m.ctypes.data_as(dbl_p), tmp_ic.ctypes.data_as(dbl_p),
            1, z1.ctypes.data_as(dbl_p), t1.ctypes.data_as(int_p), v1.ctypes.data_as(dbl_p), ic1.ctypes.data_as(dbl_p),
            0, None, None, None, None, None, 1.0, info.ctypes.data_as(dbl_p),
        ))
        dm = math.sqrt(max(c2_1, 0.0)) * rd_t
        sn_mag[i] = 5.0 * math.log10((1.0 + float(z)) * dm) + 25.0 - 19.35
    sn_ic = np.diag(np.full(50, 1.0 / (0.055 ** 2)))

    return DatasetBundle(
        name=name, use_cmb=1,
        cmb_mean=np.array([R_t, lA_t, ombh2_t]), cmb_invcov=PLANCK18_CMB_INVCOV,
        bao_z=bao_z, bao_type=bao_tp, bao_val=bao_val, bao_invcov=bao_ic,
        sn_zcmb=sn_z, sn_zhel=sn_z.copy(), sn_mag=sn_mag, sn_invcov=sn_ic,
    )


def run_selftest(cpp_path: Path, build_dir: Path, compiler_pref: Optional[str]) -> None:
    print(f"=== SELF-TEST: run_vcdm_torture_test_en {SCRIPT_VERSION} ===")

    for bad_fn in (
        lambda: _validate_real("q", True, 1.0, 10.0),
        lambda: _validate_real("q", float("nan"), 1.0, 10.0),
        lambda: trapezoid_integral(np.array([1.0]), np.array([0.0])),
        lambda: DatasetBundle("x", 9, None, None, np.zeros(0), np.zeros(0), np.zeros(0), np.zeros((0, 0)),
                              np.zeros(0), np.zeros(0), np.zeros(0), np.zeros((0, 0))),
    ):
        try:
            bad_fn()
            raise AssertionError("Negative test failed to raise")
        except (TypeError, ValueError):
            pass

    self_src = Path(__file__).read_text(encoding="utf-8")
    for tok in ("np.trapz(", "integrate.trapz(", "np.in1d(", "np.row_stack(", "np.product("):
        if self_src.count(tok) > 1:
            raise AssertionError(f"Forbidden NumPy 2.x API found: {tok}")
    xg = np.linspace(0.0, math.pi, 2001)
    assert abs(trapezoid_integral(np.sin(xg), xg) - 2.0) < 1e-6
    print("[PASS] Negative validation and NumPy 2.x compatibility tests passed.")

    ensure_cpp_source(cpp_path)
    lib = compile_and_load_torture_cpp(cpp_path, build_dir, compiler_pref)
    ds = build_mock_dataset(lib, name="mock_q4", q_true=4.0)

    c_lcdm, _ = eval_chi2(lib, ds, 1, 67.34, 0.02225, 0.1190)
    c_f0, _ = eval_chi2(lib, ds, 0, 67.34, 0.02225, 0.1190, 4.0, 1.0, 0.0)
    c_cpl0, _ = eval_chi2(lib, ds, 2, 67.34, 0.02225, 0.1190, -1.0, 0.0)
    c_w0, _ = eval_chi2(lib, ds, 3, 67.34, 0.02225, 0.1190, -0.85)
    c_ba0, _ = eval_chi2(lib, ds, 4, 67.34, 0.02225, 0.1190, -0.85, 0.0)
    c_m2, _ = eval_chi2(lib, ds, 0, 67.34, 0.02225, 0.1190, 4.0, 1.0, 1.0)
    assert abs(c_lcdm - c_f0) < 1e-10 and abs(c_lcdm - c_cpl0) < 1e-10
    assert abs(c_w0 - c_ba0) < 1e-10
    assert c_m2 < 1e-7, f"Mock exact q=4 chi2 should be ~0, got {c_m2}"
    print(f"[PASS] C++ identities (f_dyn=0==LCDM, BA==wCDM, mock chi2={c_m2:.2e}) passed.")

    out_tmp = Path("_selftest_torture_out")
    res = run_all_strikes(
        lib=lib, datasets_by_sn={"mock_q4": ds}, primary_sn="mock_q4",
        strikes=[1, 2, 3, 4, 5], out_dir=out_tmp,
        rd_scale=DEFAULT_RD_SCALE, rs_scale=DEFAULT_RS_STAR_SCALE,
        cal_note="selftest mock (q_true=4.0, m_true=1.0, f_dyn=1.0)",
        n_grid=451, steps_1d=2000, steps_2d=3000,
    )
    assert abs(res["strikes"][1]["mock_q4"]["q_map"] - 4.0) < 0.05
    assert res["strikes"][2]["dc2_41_vs_2d"] < 0.2
    assert abs(res["strikes"][3]["dc_1_vs_min"]) < 0.2
    assert len(res["strikes"][4]["rows"]) == 7
    assert Path(res["report_path"]).exists() and Path(res["png_path"]).exists()
    print("[PASS] ALL 5 SELFTEST STRIKES PASSED!")


def main() -> None:
    print(f"[run_vcdm_torture_test_en {SCRIPT_VERSION}] running: {Path(__file__).name}")
    parser = argparse.ArgumentParser(description="5-strike C++17 stress test for VCDM-M2")
    parser.add_argument("--selftest", action="store_true", help="Run full 5-strike synthetic self-test")
    parser.add_argument("--export-cpp", action="store_true", help="Export vcdm_torture_engine.cpp and exit")
    parser.add_argument("--packages", default="./packages", help="Path to Cobaya packages directory")
    parser.add_argument("--sn-list", default="none,pantheonplus,desdovekie,desy5,union3",
                        help="Comma-separated SN catalogs for Strikes 1 and 5")
    parser.add_argument("--primary-sn", default="desdovekie",
                        help="Primary SN catalog for Strikes 2, 3, 4 (default: desdovekie)")
    parser.add_argument("--strikes", default="1,2,3,4,5", help="Comma-separated strike numbers to run (e.g., 1,2,3,4,5)")
    parser.add_argument("--cpp-file", default="vcdm_torture_engine.cpp", help="Path to C++ engine source file")
    parser.add_argument("--compiler", default=None, help="Explicit C++ compiler (cl, g++, clang++)")
    parser.add_argument("--threads", type=int, default=1, help="OMP/BLAS thread limit")
    parser.add_argument("--steps-1d", type=int, default=7000, help="MCMC steps per chain for 4D runs (Strikes 1, 3, 5)")
    parser.add_argument("--steps-2d", type=int, default=12000, help="MCMC steps per chain for 5D (q, m) run (Strike 2)")
    parser.add_argument("--ngrid", type=int, default=451, help="ODE grid size")
    parser.add_argument("--out-dir", default="reports_torture", help="Output directory")
    args = parser.parse_args()

    cpp_path = Path(args.cpp_file)
    build_dir = Path("_cpp_build")

    if args.export_cpp:
        ensure_cpp_source(cpp_path, force=True)
        return

    if args.selftest:
        run_selftest(cpp_path, build_dir, args.compiler)
        return

    ensure_cpp_source(cpp_path, force=False)
    lib = compile_and_load_torture_cpp(cpp_path, build_dir, args.compiler)
    rd_scale, rs_scale, cal_note = calibrate_sound_horizon_to_camb(lib, mnu_eV=0.06)
    print(f"[CAL] {cal_note}")

    sn_names = [s.strip().lower() for s in args.sn_list.split(",") if s.strip()]
    primary = args.primary_sn.strip().lower()
    if primary not in sn_names:
        sn_names.append(primary)

    datasets: Dict[str, DatasetBundle] = {}
    for sn_k in sn_names:
        try:
            datasets[sn_k] = load_real_cobaya_dataset(args.packages, sn_k, use_cmb=1)
        except Exception as exc:
            print(f"  [SKIP sn.{sn_k}] failed to load ({type(exc).__name__}: {exc})")

    if not datasets:
        raise RuntimeError("Failed to load any Cobaya dataset!")
    if primary not in datasets:
        primary = next(iter(datasets.keys()))
        print(f"[INFO] Primary catalog switched to available: {primary}")

    strikes = [int(x.strip()) for x in args.strikes.split(",") if x.strip()]
    run_all_strikes(
        lib=lib, datasets_by_sn=datasets, primary_sn=primary,
        strikes=strikes, out_dir=Path(args.out_dir),
        rd_scale=rd_scale, rs_scale=rs_scale, cal_note=cal_note,
        n_grid=args.ngrid, steps_1d=args.steps_1d, steps_2d=args.steps_2d,
    )


if __name__ == "__main__":
    main()
