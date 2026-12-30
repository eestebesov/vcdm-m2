# VCDM-M2: Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate

[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![Figures, Reports & Docs: CC BY 4.0](https://img.shields.io/badge/Figures%2C%20Reports%20%26%20Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--5030--1251-A6CE39.svg)](https://orcid.org/0009-0009-5030-1251)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25634980.svg)](https://doi.org/10.5281/zenodo.25634980)

**`VCDM-M2`** is a strictly **parameter-free ($\Delta k = 0$)** dynamical dark energy model with independently conserved matter, radiation, and massive neutrinos (fixed at $\sum m_\nu = 0.06\thinspace\mathrm{eV}$ in the primary 9-model benchmark and tested with free $\sum m_\nu \ge 0$ in the targeted robustness check), in which the effective cosmological constant is proportional to the Hubble-horizon Bekenstein–Hawking entropy growth rate and is realized without ghosts in type-II minimally modified gravity (**VCDM**).

$$H^2 + \frac{c^3}{V_{\ast}} \frac{\dot{H}}{H^3} = \frac{8\pi G}{3}\left(\rho_m + \rho_r\right) \quad \Longleftrightarrow \quad \Lambda_{\mathrm{eff}}(t) = \frac{\ell_P^2}{c V_{\ast}^{(\Lambda)}} \frac{dS_H}{dt}, \qquad V_{\ast}^{(\Lambda)} = \frac{2\pi}{3} V_{\ast}$$

The single dimensional volume macro-constant $V_{\ast}$ is uniquely fixed by spatial flatness ($\Omega_{m,0} + \Omega_{r,0} + \Omega_{\mathrm{DE},0} = 1$), exactly like $\Lambda_0$ in flat $\Lambda\mathrm{CDM}$, leaving **zero extra shape parameters**.

This repository contains the complete reproducible analysis pipeline (`Cobaya` + `CAMB`, C++17 robustness engine, exact VCDM perturbation/ISW, RSD/weak-lensing, and free $\sum m_\nu$ audits), full numerical summary reports (`reports/`), and diagnostic figures (`figures/`) supporting the study:

> **E. Estebesov**, *Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate: Bayesian Model Selection and Perturbation Audit in VCDM with Planck PR4, ACT DR6, SPT-3G D1, DESI DR2, and SN Ia* (2026).  
> Archival code & data release (Concept DOI, always resolves to latest version): [DOI: 10.5281/zenodo.25634980](https://doi.org/10.5281/zenodo.25634980) · Author ORCID: [0009-0009-5030-1251](https://orcid.org/0009-0009-5030-1251)  
> Full HTML & PDF showcase: [research.junctus.net/vcdm-m2](https://research.junctus.net/vcdm-m2/) ([direct PDF](https://research.junctus.net/vcdm-m2/vcdm-m2.pdf))

---

## Key Theoretical Predictions (Zero Free Shape Parameters)

Without any tunable dark-energy shape parameters, the modified Friedmann law automatically predicts:

* **Negligible early dark energy:** $w_{\mathrm{DE}} \to -5/3$ in radiation domination ($\Omega_{\mathrm{DE}} \lesssim 3 \times 10^{-48}$ at BBN) and $w_{\mathrm{DE}} \to -3/2$ in matter domination ($\Omega_{\mathrm{DE}}(z_{\ast}) = 1.51 \times 10^{-13}$ at recombination), preserving early-Universe physics and the sound horizon $r_d$.
* **Smooth Quintom-B phantom crossing:** $\rho_{\mathrm{DE}}(z)$ passes through a smooth maximum ($w_{\mathrm{DE}} = -1$) at **$z_\times = 0.541\text{–}0.542 \pm 0.009$** and reaches **$w_0 = -0.876 \pm 0.001$** today.
* **No Big Rip and no eternal de Sitter horizon:** $-\xi(a) = (V_{\ast}/c^3)H^3\Omega_{\mathrm{DE}} > 0$ guarantees $\dot{H} < 0$ everywhere; in the vacuum future, $R_H(t) = (4cV_{\ast}t)^{1/4}$, $S_H(t) \propto t^{1/2}$, $\rho_{\mathrm{DE}}(t) \propto t^{-1/2}$, and $a(t) \sim \exp(C t^{3/4})$ (the $f = 3/4$ special case of Barrow's intermediate expansion).
* **Dataset-invariant macro-scale:** $V_{\ast} = (5.374 \pm 0.105) \times 10^{182}\thinspace\ell_P^3$ (Set I) and $(5.347 \pm 0.109) \times 10^{182}\thinspace\ell_P^3$ (Set II), agreeing to **$0.18\sigma$** ($R_{\ast}^{(\Lambda)} = 11.01\text{–}11.02\thinspace\mathrm{Gly}$, $R_{\mathrm{buf}} = 17.47\text{–}17.50\thinspace\mathrm{Gly}$, present-epoch horizon relaxation scale $\tau_{\ast} \approx 8.43\thinspace\mathrm{Gyr}$, $H_0\tau_{\ast} \approx 0.581$).

---

## 9-Model Bayesian Model Selection (`Cobaya + CAMB`, $\sum m_\nu = 0.06\thinspace\mathrm{eV}$)

All nine models ($\Lambda\mathrm{CDM}$, `VCDM-M2`, `PEDE`, `wCDM`, `F42-VCDM`, `Mirage`, `CPL`, `BA`, `HoloEoS-VCDM`) are sampled under a uniform protocol ($R - 1 \le 0.027$, $N_{\mathrm{eff}} = 2495\text{–}5707$; one massive neutrino eigenstate with $\sum m_\nu = 0.06\thinspace\mathrm{eV}$, `halofit_version = "mead"`) on **two distinct (partially overlapping) raw likelihood suites** (sharing `planck_2018_lowl.TT`, `planck_2020_lollipop.lowlE`, `planckpr4lensing.PlanckPR4Lensing`, and `bao.desi_dr2`). Bayesian evidences $\ln B_{M,\Lambda} = \ln Z_M - \ln Z_\Lambda$ are computed via Truncated Gaussian Reciprocal Importance Sampling (**TG-RIS**) and cross-checked with the Laplace approximation.

### Set I: Planck PR4 CamSpec + LoLLiPoP + PR4 Lensing + DESI DR2 (no SN Ia; $N_{\mathrm{data}} \approx 9960$, $\ln N = 9.21$)

| Model | $\Delta k$ | $\Delta\chi^2_{\mathrm{best}}$ | $\Delta\chi^2_{\mathrm{MAP}}$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\mathrm{DIC}$ | $\ln B$ (TG-RIS) | $\ln B$ (Lap) | $P(M\mid D)$ | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Lambda\mathrm{CDM}$ | 0 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00 \pm 0.00$ | $0.00$ | 1.36% | $68.23 \pm 0.26$ | $0.3019 \pm 0.0034$ | $0.8103 \pm 0.0074$ |
| **VCDM-M2** | **0** | **$-8.29$** | **$-9.08$** | **$-8.29$** | **$-8.29$** | **$-7.33$** | **$+4.03 \pm 0.10$** | **$+3.95$** | **76.45%** | **$67.20 \pm 0.23$** | **$0.3138 \pm 0.0034$** | **$0.8263 \pm 0.0076$** |
| PEDE | 0 | $+8.67$ | $+7.30$ | $+8.67$ | $+8.67$ | $+11.01$ | $-4.28 \pm 0.09$ | $-4.34$ | 0.02% | $72.14 \pm 0.33$ | $0.2742 \pm 0.0035$ | $0.8182 \pm 0.0074$ |
| $w\mathrm{CDM}$ | 1 | $-1.71$ | $-1.71$ | $+0.29$ | $+7.50$ | $+0.68$ | $-1.90 \pm 0.12$ | $-1.89$ | 0.20% | $69.35 \pm 0.96$ | $0.2936 \pm 0.0076$ | $0.8126 \pm 0.0077$ |
| F42-VCDM | 1 | $-8.75$ | $-8.94$ | $-6.75$ | $+0.46$ | $-5.48$ | $+1.54 \pm 0.08$ | $+1.41$ | 6.37% | $66.66 \pm 0.81$ | $0.3192 \pm 0.0073$ | $0.8294 \pm 0.0077$ |
| Mirage | 1 | $-7.32$ | $-7.40$ | $-5.32$ | $+1.89$ | $-5.16$ | $+2.04 \pm 0.09$ | $+2.01$ | 10.46% | $67.07 \pm 0.58$ | $0.3159 \pm 0.0069$ | $0.8309 \pm 0.0103$ |
| CPL | 2 | $-9.91$ | $-9.15$ | $-5.91$ | $+8.50$ | $-2.25$ | $+0.58 \pm 0.13$ | $+0.96$ | 2.43% | $64.00 \pm 2.00$ | $0.3480 \pm 0.0223$ | $0.8427 \pm 0.0126$ |
| BA | 2 | $-9.99$ | $-10.51$ | $-5.99$ | $+8.43$ | $-6.52$ | $-0.25 \pm 0.11$ | $-0.01$ | 1.06% | $64.34 \pm 1.85$ | $0.3440 \pm 0.0203$ | $0.8411 \pm 0.0121$ |
| HoloEoS | 2 | $-9.01$ | $-8.83$ | $-5.01$ | $+9.40$ | $-4.88$ | $+0.19 \pm 0.10$ | $+0.40$ | 1.64% | $66.24 \pm 1.41$ | $0.3242 \pm 0.0142$ | $0.8339 \pm 0.0108$ |

### Set II: Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie ($N_{\mathrm{data}} \approx 2510$, $\ln N = 7.83$)

| Model | $\Delta k$ | $\Delta\chi^2_{\mathrm{best}}$ | $\Delta\chi^2_{\mathrm{MAP}}$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\mathrm{DIC}$ | $\ln B$ (TG-RIS) | $\ln B$ (Lap) | $P(M\mid D)$ | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\Lambda\mathrm{CDM}$ | 0 | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00$ | $0.00 \pm 0.00$ | $0.00$ | 0.13% | $68.16 \pm 0.25$ | $0.3035 \pm 0.0034$ | $0.8177 \pm 0.0070$ |
| **VCDM-M2** | **0** | **$-13.15$** | **$-12.33$** | **$-13.15$** | **$-13.15$** | **$-11.52$** | **$+6.48 \pm 0.06$** | **$+6.40$** | **86.24%** | **$67.34 \pm 0.21$** | **$0.3130 \pm 0.0032$** | **$0.8293 \pm 0.0075$** |
| PEDE | 0 | $+66.07$ | $+65.60$ | $+66.07$ | $+66.07$ | $+63.80$ | $-32.97 \pm 0.05$ | $-32.89$ | 0.00% | $71.74 \pm 0.28$ | $0.2799 \pm 0.0032$ | $0.8323 \pm 0.0066$ |
| $w\mathrm{CDM}$ | 1 | $-0.46$ | $-0.34$ | $+1.54$ | $+7.37$ | $-0.22$ | $-3.35 \pm 0.07$ | $-3.30$ | 0.00% | $67.85 \pm 0.52$ | $0.3059 \pm 0.0046$ | $0.8163 \pm 0.0068$ |
| F42-VCDM | 1 | $-12.85$ | $-12.44$ | $-10.85$ | $-5.03$ | $-11.73$ | $+3.15 \pm 0.06$ | $+3.16$ | 3.09% | $67.49 \pm 0.53$ | $0.3124 \pm 0.0049$ | $0.8323 \pm 0.0067$ |
| Mirage | 1 | $-12.78$ | $-12.49$ | $-10.78$ | $-4.95$ | $-11.83$ | $+4.31 \pm 0.06$ | $+4.25$ | 9.83% | $67.50 \pm 0.33$ | $0.3117 \pm 0.0043$ | $0.8298 \pm 0.0077$ |
| CPL | 2 | $-12.83$ | $-12.49$ | $-8.83$ | $+2.83$ | $-10.79$ | $+0.44 \pm 0.06$ | $+0.43$ | 0.20% | $67.44 \pm 0.54$ | $0.3122 \pm 0.0052$ | $0.8297 \pm 0.0076$ |
| BA | 2 | $-12.56$ | $-12.37$ | $-8.56$ | $+3.10$ | $-10.79$ | $-0.28 \pm 0.07$ | $-0.25$ | 0.10% | $67.47 \pm 0.54$ | $0.3119 \pm 0.0051$ | $0.8292 \pm 0.0079$ |
| HoloEoS | 2 | $-13.29$ | $-12.49$ | $-9.29$ | $+2.37$ | $-11.41$ | $+1.13 \pm 0.06$ | $+1.28$ | 0.41% | $67.56 \pm 0.53$ | $0.3116 \pm 0.0051$ | $0.8312 \pm 0.0080$ |

> **Pairwise Bayes factors of `VCDM-M2`:** vs. $\Lambda\mathrm{CDM}$ $+4.03 \pm 0.10$ ($56:1$) on Set I and $+6.48 \pm 0.06$ ($652:1$) on Set II; vs. Mirage $+1.99$ / $+2.17$; vs. F42-VCDM $+2.49$ / $+3.33$; vs. CPL and HoloEoS $+3.45\text{ to }+6.04$. Exact unrounded $\Delta\chi^2_{\mathrm{best}}(\text{VCDM-M2}) = -8.285$ on Set I (reports use Python round-half-to-even `-8.28`). Full per-channel tables are archived in `reports/benchmark_report_*.txt`.

---

## Robustness Tests & Linear Perturbation Audit

* **Five-part background robustness test (`code/run_vcdm_torture_test_en.py`, C++17; `reports/torture_report_desdovekie.txt`):**
  * Recovers the integer exponent $q = 4$ (at $m = 1$) within **$0.07\sigma\text{–}0.72\sigma$** across all five SN Ia catalogs with CMB (`none`, `Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3`).
  * Stable under a 7-bin DESI DR2 leave-one-bin-out jackknife ($\max\lvert\Delta q\rvert = 0.061$).
  * Persists **without CMB** (DESI DR2 + SN Ia + BBN prior $\Omega_b h^2 = 0.02218 \pm 0.00055$): $q = 4.24 \pm 0.29$ ($0.81\sigma$) for DES-Dovekie, $0.08\sigma\text{–}0.82\sigma$ across all five catalogs.
* **Exact VCDM vs. PPF perturbation & ISW audit (`code/run_vcdm_rubicon2_isw_en.py`; `reports/rubicon2_report_*.txt`):**
  * Confirms convergence of the 3-ODE Fang–Hu–Lewis PPF system to exact VCDM ($\Gamma_{\mathrm{PPF}} \equiv 0$) as $c_s^2 \to \infty$ ($\max\lvert\Phi_{\mathrm{PPF}} - \Phi_{\mathrm{EXACT}}\rvert = 1.245 \times 10^{-6}$).
  * Injecting the exact low-ℓ SW+ISW shift into `CAMB` shifts raw `planck_2018_lowl.TT` by $\lvert\Delta\chi^2_{\mathrm{low}\ell}\rvert \le 0.0010$.
* **Structure growth & weak-lensing audit (`code/run_vcdm_rubicon3_growth_en.py`; `reports/rubicon3_report_*.txt`):**
  * Consistent with 10 independent RSD $f\sigma_8(z)$ bins with exact Alcock–Paczynski correction ($\Delta\chi^2_{\mathrm{RSD}} = -0.33\text{ to }-0.37$; sub-horizon VCDM correction to $f\sigma_8$ at $k = 0.1\thinspace h/\mathrm{Mpc}$ is $\le 2.2 \times 10^{-7}$).
  * Intrinsic linear amplitude $\sigma_8(0) = 0.8079\text{–}0.8119$ is unchanged relative to $\Lambda\mathrm{CDM}$ ($0.8077\text{–}0.8130$); the shift in $S_8$ is purely geometric via $\Omega_m \approx 0.313$.
* **Targeted free neutrino mass sum check (`code/run_vcdm_m2_mnu_test_en.py`; `reports/mnu_report_*.txt`):**
  * Evaluates `VCDM-M2` ($\Delta k = 0$), flat $\Lambda\mathrm{CDM}$ ($\Delta k = 0$), and `CPL` ($\Delta k = +2$) with three degenerate massive neutrino species and free $\sum m_\nu \ge 0$ (profile likelihood on $\sum m_\nu \in [0.00, 0.22]\thinspace\mathrm{eV}$ across three suites + single-chain Bayesian MCMC with flat prior $\sum m_\nu \in [0.0, 0.60]\thinspace\mathrm{eV}$ on Set I and Set II).

| Dataset (all with DESI DR2) | Profile $\Delta\chi^2$ (`M2` vs. $\Lambda\mathrm{CDM}_{\min}$) | Profile 95% CL (2s): $\Lambda\mathrm{CDM}$ / `VCDM-M2` / `CPL` | MCMC 95% CL: $\Lambda\mathrm{CDM}$ / `VCDM-M2` / `CPL` | $P(\sum m_\nu > 0.059\thinspace\mathrm{eV})$: $\Lambda\mathrm{CDM} \to \text{M2}$ |
| :--- | :---: | :---: | :---: | :---: |
| **Set I** (`camspec + none`) | **$-4.17$** | $0.066$ / **$0.139$** / $0.167\thinspace\mathrm{eV}$ | $<0.066$ / **$<0.125$** / $<0.176\thinspace\mathrm{eV}$ | 7.3% → **44.5%** |
| **Set I + Pantheon+** (`camspec + pantheonplus`) | **$-7.28$** | $0.075$ / **$0.136$** / $0.118\thinspace\mathrm{eV}^\dagger$ | — *(profile only)* | — |
| **Set II** (`pactspt + desdovekie`) | **$-9.36$** | $0.071$ / **$0.130$** / $0.143\thinspace\mathrm{eV}$ | $<0.078$ / **$<0.118$** / $<0.146\thinspace\mathrm{eV}$ | 12.7% → **41.9%** |

*Methodological notes:*
1. `run_vcdm_m2_mnu_test_en.py` follows the DESI DR2 massive-neutrino convention (`num_massive_neutrinos = 3`, `neutrino_hierarchy = "degenerate"`, `halofit_version = "mead2020"`), whereas the primary 9-model benchmark (`run_vcdm_m2_full_benchmark_en.py`) uses `num_massive_neutrinos = 1` at fixed $\sum m_\nu = 0.06\thinspace\mathrm{eV}$ and `halofit_version = "mead"`. Absolute $\chi^2$ baselines therefore differ slightly between the two pipelines while all within-pipeline model comparisons remain consistent.
2. † In `run_vcdm_m2_mnu_test_en.py`, the auxiliary `CPL` reference runs use a narrower prior $w_0 \in [-2.0, -0.2]$, $w_a \in [-3.0, 1.5]$ (which clips the upper $w_0$ tail on `camspec + none`, though not on `pactspt + desdovekie`) and Py-BOBYQA tolerance `rhoend = 0.01`, causing a local optimum at $\sum m_\nu = 0.030\thinspace\mathrm{eV}$ (`+1.90` bump on `figures/mnu_dashboard_camspec_pantheonplus.png`). The `VCDM-M2` and $\Lambda\mathrm{CDM}$ curves are smooth throughout, and all headline conclusions of the free $\sum m_\nu$ check compare `VCDM-M2` against $\Lambda\mathrm{CDM}$.
3. The symmetrized KiDS-Legacy value `0.815 ± 0.018` is used for the shaded band on `figures/benchmark_dashboard_*.png` and `figures/rubicon3_dashboard_*.png` and in Table 3 of `reports/benchmark_report_*.txt`, whereas `reports/rubicon3_report_*.txt` (and Table V of the manuscript) and `figures/mnu_dashboard_*.png` use the official asymmetric constraint $S_8 = 0.815^{+0.016}_{-0.021}$ (Wright et al. 2025).

---

## Documented Limitations & Falsification Criteria

A parameter-free model cannot be re-tuned to absorb adverse data. The main documented vulnerabilities are:

* **$H_0$ tension:** deepens relative to SH0ES ($73.04 \pm 1.04\thinspace\mathrm{km/s/Mpc}$) from $4.49\sigma\text{–}4.56\sigma$ ($\Lambda\mathrm{CDM}$) to **$5.38\sigma\text{–}5.48\sigma$** (shared by all late-time phantom-crossing models at fixed sound horizon $r_d$; freeing $\sum m_\nu$ does not resolve this tension).
* **DES Y6 (2026) weak lensing:** against $\Lambda\mathrm{CDM}$-calibrated DES Y6 $3\times 2\mathrm{pt}$ ($S_8 = 0.789 \pm 0.012$), tension is **$2.63\sigma\text{–}2.85\sigma$** under combined uncertainty ($\Delta\chi^2_{\mathrm{Y6}} = +3.83\text{ to }+4.61$; up to $+5.56\text{ to }+6.51$ / $3.11\sigma\text{–}3.36\sigma$ at fixed MAP), while retaining 1st place in $\Delta\mathrm{BIC}$ on both suites. Freeing $\sum m_\nu$ leaves $S_8 \approx 0.828\text{–}0.831$ moderately elevated.
* **Background degeneracies:** current geometric data leave a degenerate ridge along $q - m \approx 3$ in $\Omega_{\mathrm{DE}}^{\mathrm{dyn}} \propto R_H^{q-1}(\dot{R}_H/c)^m$ ($\Delta\chi^2 = +0.62$ for $(5,2)$) and a flat plateau toward negative bare $\Lambda_0 < 0$ ($\Delta\chi^2 = +0.15$).
* **Theoretical gaps:** the VCDM realization uses a preferred $1+3\mathrm{D}$ auxiliary-field foliation, and $V_{\ast} \approx 5.35 \times 10^{182}\thinspace\ell_P^3$ lacks a first-principles micro-derivation (analogous to $\Lambda_0$ in $\Lambda\mathrm{CDM}$).

**Falsification corridor:** `VCDM-M2` will be unambiguously falsified if future DESI, Euclid, or Vera C. Rubin data push $(w_0, z_\times)$ outside **$w_0 = -0.876 \pm 0.001$** ($2\sigma$: $\pm 0.002$) and **$z_\times = 0.542 \pm 0.009$** ($2\sigma$: $\pm 0.019$), confirm **$S_8 < 0.79$** with precision $\lesssim 0.006$ in a full joint weak-lensing analysis, or return cosmology strictly to $w \equiv -1$.

---

## Repository Structure

```text
vcdm-m2/
├── README.md
├── LICENSE                                  # MIT License (source code)
├── CITATION.cff                             # Citation metadata (CFF 1.2.0, v1.0.3)
├── code/
│   ├── run_vcdm_m2_full_benchmark_en.py     # v1.9.1-en: 9-model Cobaya/CAMB MCMC & TG-RIS/Laplace ln B
│   ├── run_vcdm_torture_test_en.py          # v1.1.1-en: C++17 five-part background robustness test
│   ├── run_vcdm_rubicon2_isw_en.py          # v1.3.1-en: Exact VCDM vs. PPF & ISW audit
│   ├── run_vcdm_rubicon3_growth_en.py       # v1.2.1-en: 10-bin RSD f*sigma_8(z), S_8 & DES Y6 budget
│   └── run_vcdm_m2_mnu_test_en.py           # v1.2.0-en: Free neutrino mass sum profile & MCMC check
├── reports/
│   ├── benchmark_report_camspec_none.txt
│   ├── benchmark_report_pactspt_desdovekie.txt
│   ├── torture_report_desdovekie.txt
│   ├── rubicon2_report_camspec_none.txt
│   ├── rubicon2_report_pactspt_desdovekie.txt
│   ├── rubicon3_report_camspec_none.txt
│   ├── rubicon3_report_pactspt_desdovekie.txt
│   ├── mnu_report_camspec_none.txt
│   ├── mnu_report_camspec_pantheonplus.txt
│   └── mnu_report_pactspt_desdovekie.txt
└── figures/
    ├── benchmark_dashboard_camspec_none.png
    ├── benchmark_dashboard_pactspt_desdovekie.png
    ├── torture_dashboard_desdovekie.png
    ├── rubicon2_dashboard_camspec_none.png
    ├── rubicon2_dashboard_pactspt_desdovekie.png
    ├── rubicon3_dashboard_camspec_none.png
    ├── rubicon3_dashboard_pactspt_desdovekie.png
    ├── mnu_dashboard_camspec_none.png
    ├── mnu_dashboard_camspec_pantheonplus.png
    └── mnu_dashboard_pactspt_desdovekie.png
```

---

## Reproducibility & Quickstart

### Requirements
* `python >= 3.10` (verified on Python 3.14 / NumPy 2.x), `numpy`, `scipy`, `matplotlib`
* `cobaya >= 3.6`, `camb >= 2.0` (plus official Planck PR4 `CamSpec`/`LoLLiPoP`/`PR4Lensing`, `ACT DR6`, `SPT-3G D1`/`candl`, `DESI DR2`, and SN Ia likelihoods)
* A C++17 compiler (`g++`, `clang++`, or MSVC `cl`) for `run_vcdm_torture_test_en.py`

All commands below are run from the repository root (`vcdm-m2/`). Pass `--help` to any script to inspect available flags.

### 1. Fast Self-Test & Standalone Perturbation Audits (No Likelihood Downloads)
```bash
python code/run_vcdm_m2_full_benchmark_en.py --selftest
python code/run_vcdm_torture_test_en.py --selftest
python code/run_vcdm_rubicon2_isw_en.py --selftest
python code/run_vcdm_rubicon3_growth_en.py --selftest
python code/run_vcdm_m2_mnu_test_en.py --selftest

python code/run_vcdm_rubicon2_isw_en.py --mode standalone --benchmark both
python code/run_vcdm_rubicon3_growth_en.py --mode standalone --benchmark both
```

### 2. Installing Official Cobaya Likelihood Data
```bash
python code/run_vcdm_m2_full_benchmark_en.py --cmb camspec --sn none --install --packages ./packages
python code/run_vcdm_m2_full_benchmark_en.py --cmb pactspt --sn desdovekie --install --packages ./packages
python code/run_vcdm_m2_full_benchmark_en.py --doctor --packages ./packages
```

### 3. Reproducing the Main MCMC Benchmarks & Full Audits
```bash
# Set I: Planck PR4 CamSpec + LoLLiPoP + PR4 Lensing + DESI DR2 (no SN)
python code/run_vcdm_m2_full_benchmark_en.py --cmb camspec --sn none --suite full --mcmc --packages ./packages

# Set II: Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie
python code/run_vcdm_m2_full_benchmark_en.py --cmb pactspt --sn desdovekie --suite full --mcmc --packages ./packages

# Five-part C++17 background robustness test
python code/run_vcdm_torture_test_en.py --threads 1 --packages ./packages

# Full CAMB + Cobaya perturbation and lensing audits
python code/run_vcdm_rubicon2_isw_en.py --mode camb-lowl --benchmark both --packages ./packages
python code/run_vcdm_rubicon3_growth_en.py --mode camb-lensing --benchmark both --packages ./packages

# Targeted free neutrino mass sum check (profile + Bayesian MCMC)
python code/run_vcdm_m2_mnu_test_en.py --cmb camspec --sn none --profile --mcmc --packages ./packages
python code/run_vcdm_m2_mnu_test_en.py --cmb camspec --sn pantheonplus --profile --packages ./packages
python code/run_vcdm_m2_mnu_test_en.py --cmb pactspt --sn desdovekie --profile --mcmc --packages ./packages
```

---

## AI Use Disclosure

AI Use Disclosure. During this study (December 2026), Google Gemini was used extensively as a technical and editorial assistant for code development and debugging (Python and C++17 analysis pipelines and plotting scripts), symbolic algebra cross-checking, bibliographic verification, and English-language manuscript drafting and LaTeX formatting. All research goals, physical hypotheses, model choices, falsification tests, and editorial decisions were directed by the author. All numerical computations, profile-likelihood scans, and MCMC runs on observational datasets were executed locally by the author; all scripts were verified through built-in self-tests and direct numerical cross-checks against CAMB and Cobaya, cited literature was checked against primary sources, and the author takes full responsibility for all code, calculations, and text in this work. Independent verification and a CLASS-VCDM cross-check are warmly welcomed.

---

## Citation

Use GitHub's **"Cite this repository"** button (powered by [`CITATION.cff`](CITATION.cff)) or the BibTeX entry below:

```bibtex
@software{estebesov_2026_vcdm_m2,
  author       = {Estebesov, Elnur},
  title        = {{VCDM-M2: Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate}},
  year         = {2026},
  version      = {1.0.3},
  publisher    = {Zenodo / GitHub},
  doi          = {10.5281/zenodo.25634980},
  url          = {https://github.com/eestebesov/vcdm-m2}
}
```

---

## License

* **Source code (`code/`):** licensed under the [MIT License](LICENSE).
* **Diagnostic figures, numerical reports, and documentation (`figures/`, `reports/`, `README.md`):** licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

The accompanying scientific manuscript is distributed separately under its own open-access license (CC BY 4.0).

---

## Author

**Elnur Estebesov** — Independent Researcher, Bishkek, Kyrgyzstan  
ORCID: [0009-0009-5030-1251](https://orcid.org/0009-0009-5030-1251) · GitHub: [@eestebesov](https://github.com/eestebesov)
