# VCDM-M2: Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate

[![Code License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![Text & Figures: CC BY 4.0](https://img.shields.io/badge/Text%20%26%20Figures-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0009--5030--1251-A6CE39.svg)](https://orcid.org/0009-0009-5030-1251)
<!-- Uncomment after Zenodo mints the DOI for release v1.0.0:
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX)
-->

**`VCDM-M2`** is a strictly **parameter-free ($\Delta k = 0$)** dynamical dark energy model in which the effective cosmological constant is proportional to the growth rate of the Hubble-horizon Bekenstein–Hawking entropy, embedded ghost-free within type-II minimally modified gravity (**VCDM**).

$$H^2 + \frac{c^3}{V_{\ast}}\thinspace\frac{\dot{H}}{H^3} = \frac{8\pi G}{3}\left(\rho_m + \rho_r\right) \quad \Longleftrightarrow \quad \Lambda_{\mathrm{eff}}(t) = \frac{\ell_P^2}{c\thinspace V_{\ast}^{(\Lambda)}}\thinspace\frac{dS_H}{dt}, \qquad V_{\ast}^{(\Lambda)} = \frac{2\pi}{3} V_{\ast}$$

The single dimensional macro-constant $V_{\ast}$ is uniquely fixed by spatial flatness—exactly like $\Lambda_0$ in flat $\Lambda\mathrm{CDM}$—leaving **zero extra shape parameters**.

---

## Documents

1. **Technical Paper (Primary Scientific Manuscript):** [`paper/paper_vcdm_m2_en.md`](paper/paper_vcdm_m2_en.md)  
   *Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate: Bayesian Model Selection and Perturbation Audit in VCDM with Planck PR4, ACT DR6, SPT-3G D1, DESI DR2, and SN Ia* (v2.5).
2. **Conceptual Companion Essay (Non-Technical Research Chronicle):** [`treatise/treatise_vcdm_m2_en.md`](treatise/treatise_vcdm_m2_en.md)  
   *Treatise on the Reactive Response of the Universe* — the first-person conceptual path, thought experiments, discarded branches, and macroscopic phase interpretation behind `VCDM-M2`.

---

## Key Predictions & Benchmark Results

With zero tunable dark-energy shape parameters, the modified Friedmann equation above (Eq. (4) of the technical paper) automatically produces:
* **Negligible early dark energy:** $\Omega_{\mathrm{DE}} \lesssim 3 \times 10^{-48}$ at BBN and $\Omega_{\mathrm{DE}}(z_{\ast}) = 1.51 \times 10^{-13}$ at recombination (standard sound horizon $r_d$ preserved).
* **Smooth Quintom-B phantom crossing:** $w_{\mathrm{DE}} \to -3/2$ in matter domination, crossing $w_{\mathrm{DE}} = -1$ smoothly at **$z_\times = 0.541\text{–}0.542 \pm 0.009$**, reaching **$w_0 = -0.876 \pm 0.001$** today.
* **No Big Rip & no eternal de Sitter horizon:** in the vacuum future $R_H \propto t^{1/4}$, $\rho_{\mathrm{DE}} \propto t^{-1/2}$, and $a(t) \sim \exp(C t^{3/4})$ (matching the $f = 3/4$ special case of Barrow's intermediate expansion).
* **Dataset-invariant macro-constant:** $V_{\ast} = (5.374 \pm 0.105) \times 10^{182}\thinspace\ell_P^3$ (Set I) and $(5.347 \pm 0.109) \times 10^{182}\thinspace\ell_P^3$ (Set II) — agreeing within **$0.18\sigma$**.

### 9-Model Bayesian Selection (`Cobaya + CAMB`, $\sum m_\nu = 0.06\thinspace\text{eV}$)

Tested against $\Lambda\mathrm{CDM}$, PEDE ($\Delta k=0$), wCDM, F42-VCDM, Mirage ($\Delta k=1$), CPL, Barboza–Alcaniz, and HoloEoS-VCDM ($\Delta k=2$) on two independent raw likelihood suites:

| Dataset | $\Delta\chi^2_{\mathrm{best}}$ | $\Delta\mathrm{AIC}$ | $\Delta\mathrm{BIC}$ | $\Delta\mathrm{DIC}$ | $\ln B_{\mathrm{M2},\Lambda}$ (TG-RIS) | Odds vs. $\Lambda\mathrm{CDM}$ | $P(\text{M2}\mid D)$ | $H_0$ [km/s/Mpc] | $\Omega_m$ | $S_8$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Set I** (`Planck PR4 CamSpec + LoLLiPoP + PR4 Lens + DESI DR2`, no SN) | **$-8.29$** | **$-8.29$** | **$-8.29$** | **$-7.33$** | **$+4.03 \pm 0.10$** | $56:1$ | 76.45% | $67.20 \pm 0.23$ | $0.3138 \pm 0.0034$ | $0.8263 \pm 0.0076$ |
| **Set II** (`Planck + ACT DR6 + SPT-3G D1 + PR4 Lens + DESI DR2 + DES-Dovekie`) | **$-13.15$** | **$-13.15$** | **$-13.15$** | **$-11.52$**\* | **$+6.48 \pm 0.06$** | $652:1$ | 86.24% | $67.34 \pm 0.21$ | $0.3130 \pm 0.0032$ | $0.8293 \pm 0.0075$ |

*\*`VCDM-M2` ranks 1st in $\ln B$, $\Delta\mathrm{AIC}$, and $\Delta\mathrm{BIC}$ on both datasets, 1st in $\Delta\mathrm{DIC}$ on Set I, and statistically tied for 1st in $\Delta\mathrm{DIC}$ on Set II within $0.31$ (vs. Mirage $-11.83$ and F42-VCDM $-11.73$). Pairwise Bayes factors over closest 1-parameter rivals: $+1.99$ / $+2.17$ over Mirage and $+2.49$ / $+3.33$ over F42-VCDM.*

### Stress Tests & Linear Perturbation Audit

* **5-Strike Background Stress Test:** freeing the scaling exponent $q$ at $m=1$ recovers $q = 4$ within $0.07\sigma\text{–}0.72\sigma$ across all five supernova compilations (`none`, `Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3`), stays stable under a 7-bin DESI DR2 leave-one-bin-out jackknife ($\max\lvert\Delta q\rvert = 0.061$), and holds without CMB ($q = 4.24 \pm 0.29$ for the `DES-Dovekie` baseline; $q = 3.91\text{–}4.25$ across all five supernova options).
* **Exact VCDM vs. PPF Audit (Rubicon 2):** replacing CAMB's PPF approximation with the exact VCDM "shadow" mode ($\Gamma \equiv 0$) shifts raw `planck_2018_lowl.TT` by $|\Delta\chi^2_{\mathrm{low}\ell.\mathrm{TT}}| \le 0.0010$.
* **Structure Growth & RSD (Rubicon 3):** 10 independent RSD $f\sigma_8(z)$ bins mildly favor `VCDM-M2` ($\Delta\chi^2_{\mathrm{RSD}} = -0.33\text{ to }-0.37$), while the sub-horizon VCDM modification to $f\sigma_8(z)$ from $\mu_g(k = 0.1\thinspace h/\text{Mpc})$ never exceeds $2.1 \times 10^{-7}$ in relative terms.

---

## Open Limitations & Falsification Criteria

A parameter-free model cannot be re-tuned to accommodate adverse data. The main open tensions and theoretical limitations documented in the paper are:

* **$H_0$ tension:** deepens relative to SH0ES ($73.04 \pm 1.04\thinspace\text{km/s/Mpc}$) from $4.5\sigma$ ($\Lambda\mathrm{CDM}$) to **$5.38\sigma\text{–}5.48\sigma$** (shared by all late-time phantom-crossing models at fixed $r_d$).
* **DES Y6 (2026) weak lensing:** elevated $S_8 = 0.8263\text{–}0.8293$ (purely geometric, driven by higher $\Omega_m \approx 0.313$ at unchanged $\sigma_8 \approx 0.808\text{–}0.812$) gives **$2.63\sigma\text{–}2.85\sigma$** tension against DES Y6 ($S_8 = 0.789 \pm 0.012$; analytic penalty $\Delta\chi^2_{\mathrm{Y6}} = +3.84\text{ to }+4.61$ combined, up to $+5.56\text{ to }+6.51$ / $3.11\sigma\text{–}3.36\sigma$ at fixed MAP), while retaining 1st place in $\Delta\mathrm{BIC}$.
* **Background degeneracies:** current geometric data leave a degenerate ridge along $q - m \approx 3$ in $\Omega_{\mathrm{DE}} \propto R_H^{q-1}(\dot{R}_H/c)^m$ ($\Delta\chi^2 = +0.62$ for $(5,2)$) and a flat plateau toward negative bare $\Lambda_0 < 0$ ($\Delta\chi^2 = +0.15$).
* **Theoretical gaps:** the VCDM realization relies on a preferred $1+3\text{D}$ auxiliary-field foliation, and $V_{\ast}$ lacks a first-principles micro-derivation.

**Unambiguous falsification:** `VCDM-M2` is falsified if future DESI, Euclid, or Vera C. Rubin observations move $(w_0, z_\times)$ outside **$w_0 = -0.876 \pm 0.002$** and **$z_\times = 0.542 \pm 0.010$**, confirm **$S_8 < 0.79$** with precision $\lesssim 0.006$, or return cosmology strictly to $w \equiv -1$.

---

## Repository Structure

```text
vcdm-m2/
├── README.md
├── LICENSE                                  # MIT License (source code)
├── CITATION.cff                             # Citation metadata (CFF 1.2.0)
├── paper/
│   └── paper_vcdm_m2_en.md                  # Technical paper (v2.5, EN)
├── treatise/
│   └── treatise_vcdm_m2_en.md               # Companion conceptual essay (EN)
├── code/
│   ├── run_vcdm_m2_full_benchmark_en.py     # v1.9.1-en: 9-model Cobaya/CAMB MCMC & TG-RIS/Laplace ln B
│   ├── run_vcdm_torture_test_en.py          # v1.1.1-en: C++17 5-strike stress test
│   ├── run_vcdm_rubicon2_isw_en.py          # v1.3.1-en: Exact VCDM vs. PPF & ISW audit
│   └── run_vcdm_rubicon3_growth_en.py       # v1.2.1-en: RSD f*sigma_8(z), S_8 & DES Y6 budget
└── figures/
    ├── benchmark_dashboard_camspec_none.png
    ├── benchmark_dashboard_pactspt_desdovekie.png
    ├── torture_dashboard_desdovekie.png
    ├── rubicon2_dashboard_camspec_none.png
    ├── rubicon2_dashboard_pactspt_desdovekie.png
    ├── rubicon3_dashboard_camspec_none.png
    └── rubicon3_dashboard_pactspt_desdovekie.png
```

---

## Reproducibility & Quickstart

### Requirements
* `python >= 3.10` (verified on Python 3.14 / NumPy 2.x), `numpy`, `scipy`, `matplotlib`
* `cobaya >= 3.6`, `camb` (plus official Planck PR4 `CamSpec`/`LoLLiPoP`/`PR4Lensing`, `ACT DR6`, `SPT-3G D1`/`candl`, `DESI DR2`, and SN Ia likelihoods)
* A C++17 compiler (`g++`, `clang++`, or MSVC `cl`) for `run_vcdm_torture_test_en.py`

All commands below are run from the repository root (`vcdm-m2/`). Pass `--help` to any script to inspect all available flags (`--models`, `--r-stop`, `--max-samples`, `--strikes`, `--sn-list`, `--chains-dir`, `--out-dir`).

### 1. Fast Verification (No Likelihood Downloads Required)
Each script includes a built-in `--selftest` mode that checks analytical limits, ODE convergence, and baseline $\Lambda\mathrm{CDM}$ recovery:

```bash
python code/run_vcdm_m2_full_benchmark_en.py --selftest
python code/run_vcdm_torture_test_en.py --selftest
python code/run_vcdm_rubicon2_isw_en.py --selftest
python code/run_vcdm_rubicon3_growth_en.py --selftest
```

The standalone perturbation and growth audits (Rubicon 2 and Rubicon 3) also run out of the box without downloading Cobaya likelihood packages, reproducing the `EXACT VCDM vs. PPF` shadow-mode check, ISW tomography, 10-bin RSD $f\sigma_8(z)$ comparison, and DES Y6 / KiDS-Legacy / ACT DR6 budget:

```bash
python code/run_vcdm_rubicon2_isw_en.py --mode standalone --benchmark both
python code/run_vcdm_rubicon3_growth_en.py --mode standalone --benchmark both
```

### 2. Installing Cobaya Likelihood Data
To reproduce the full raw-likelihood MCMC runs and CAMB/Cobaya cross-checks, install the required likelihood packages into `./packages` and verify the environment:

```bash
python code/run_vcdm_m2_full_benchmark_en.py --cmb camspec --sn none --install --packages ./packages
python code/run_vcdm_m2_full_benchmark_en.py --cmb pactspt --sn desdovekie --install --packages ./packages
python code/run_vcdm_m2_full_benchmark_en.py --doctor --packages ./packages
```

### 3. Reproducing the Main Benchmarks & Full Audits
* **9-model Bayesian MCMC (`Set I` and `Set II`, writes chains to `./chains` and reports/dashboards to `./reports`):**
  ```bash
  # Set I: Planck PR4 CamSpec + LoLLiPoP + PR4 Lensing + DESI DR2 (no SN)
  python code/run_vcdm_m2_full_benchmark_en.py --cmb camspec --sn none --suite full --mcmc --packages ./packages

  # Set II: Planck + ACT DR6 + SPT-3G D1 + PR4 Lensing + DESI DR2 + DES-Dovekie
  python code/run_vcdm_m2_full_benchmark_en.py --cmb pactspt --sn desdovekie --suite full --mcmc --packages ./packages
  ```
  *(Use `--check` before `--mcmc` to test a single likelihood evaluation per model, or `--report-only` to regenerate tables and dashboards from existing chains.)*
* **5-strike C++17 background stress test (writes to `./reports_torture`):**
  ```bash
  python code/run_vcdm_torture_test_en.py --threads 1 --packages ./packages
  ```
* **Full CAMB + Cobaya perturbation and lensing audits (`./reports_rubicon2`, `./reports_rubicon3`):**
  ```bash
  python code/run_vcdm_rubicon2_isw_en.py --mode camb-lowl --benchmark both --packages ./packages
  python code/run_vcdm_rubicon3_growth_en.py --mode camb-lensing --benchmark both --packages ./packages
  ```

*(Note: AI assistance was used for mathematical formalization, pipeline coding, and literature cross-checking, as disclosed openly in both documents. Independent verification of the open-source pipeline and an alternative `CLASS-VCDM` cross-check are strongly encouraged.)*

---

## Citation

Use GitHub's **"Cite this repository"** button (powered by [`CITATION.cff`](CITATION.cff)) or the BibTeX entry below:

```bibtex
@software{estebesov_2026_vcdm_m2,
  author       = {Estebesov, Elnur},
  title        = {{VCDM-M2: Parameter-Free Dynamical Dark Energy from the Horizon Entropy Growth Rate}},
  year         = {2026},
  version      = {1.0.0},
  publisher    = {GitHub},
  url          = {https://github.com/eestebesov/vcdm-m2}
}
```

---

## License

* **Source code (`code/`):** licensed under the [MIT License](LICENSE).
* **Manuscripts, conceptual essay, and figures (`paper/`, `treatise/`, `figures/`):** licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

---

## Author

**Elnur Estebesov** — Independent Researcher  
ORCID: [0009-0009-5030-1251](https://orcid.org/0009-0009-5030-1251) · GitHub: [@eestebesov](https://github.com/eestebesov)
