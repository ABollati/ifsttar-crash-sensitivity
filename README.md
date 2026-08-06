# IFSTTAR — Sensitivity Analysis of a Car Crash Numerical Simulation

![Language](https://img.shields.io/badge/Language-R-blue?logo=r)
![Method](https://img.shields.io/badge/Method-Kriging%20%2B%20Sobol-orange)
![Institution](https://img.shields.io/badge/Institution-ECL%20%2F%20IFSTTAR-lightgrey)

Academic project conducted with Manon Bourgade at **École Centrale de Lyon** in collaboration with **IFSTTAR** (Université Gustave Eiffel), March 2021.

> **Contributions** — A. Bollati: methodological framing (metamodel selection protocol, sensitivity analysis design, interpretation of results). M. Bourgade: R implementation (`DiceKriging`, `sensitivity`). Report co-written.

The goal is to perform a **global sensitivity analysis** of a numerical car crash simulation, studying how the choice of input distribution affects the variance of the output variables.

The full report (in French) is available here: [Rapport_Projet_ECL_IFSTTAR.pdf](./Rapport_Projet_ECL_IFSTTAR.pdf)

---

## Problem

The physical object of study is a **sill beam** — a structural metal component at the front of a vehicle chassis, designed to absorb kinetic energy during a collision by deforming plastically.

A numerical simulation models a 60-second collision between an impactor and the sill beam. The simulation is treated as a **black-box model**: inputs go in, outputs come out, with no closed-form expression linking them.

### Input variables

| Variable | Symbol | Description |
|---|---|---|
| Impactor mass | $m_I$ | Mass of the striking object — ranges from 225 to 275 kg |
| Sill thickness | $H$ | Thickness of the sill beam |
| Stress coefficient | $c_\sigma$ | Links mechanical deformation to compressive stress |

All three inputs are normalised to [0, 1] for modelling.

### Output variables of interest

| Variable | Description |
|---|---|
| $U_{max}$ | Maximum internal energy absorbed by the sill |
| $U(t)$ | Internal energy as a function of time |
| $f_{max}$ | Maximum contact force |
| $f(t)$ | Contact force as a function of time |

$U_{max}$ and $f_{max}$ are the primary safety-critical quantities: higher absorbed energy is better (less residual kinetic energy for passengers), while contact force should be kept under control.

---

## Methodology

### 1. Kriging metamodel

Running the full simulation for every candidate input point is computationally prohibitive. A **Gaussian process (kriging) metamodel** is therefore built from a 1000-point design of experiments provided by IFSTTAR, implemented in R using the `DiceKriging` package.

For each output ($U_{max}$ and $f_{max}$), the following steps are performed:

- **Exploratory analysis** (Matlab): scatter plots of output vs. each input to identify likely trend structure
- **Model comparison**: 4 kriging variants tested (universal vs. ordinary, MLE vs. LOO optimisation), evaluated over 50 random 800/200 train/test splits via RMSE
- **Final model**: simple kriging with median parameter estimates from the best-performing variant
  - For $U_{max}$: linear trend in $m_I$, MLE optimisation
  - For $f_{max}$: linear trend in $H$ and $c_\sigma$, MLE optimisation
- **Correlation structure**: Matérn 5/2 kernel

The same metamodel is then reused across all 20 time steps for the temporal analysis.

### 2. Sobol sensitivity indices

Sobol indices decompose the output variance into contributions from each input variable. Two indices are computed for each variable $X_i$:

**First-order index** $S_i$ — fraction of output variance explained by $X_i$ alone:

$$S_i = \frac{\text{Var}[\mathbb{E}(Y \mid X_i)]}{\text{Var}[Y]}$$

**Total index** $ST_i$ — fraction of output variance attributable to $X_i$ including all its interactions with other variables:

$$ST_i = 1 - \frac{\text{Var}[\mathbb{E}(Y \mid X_{\sim i})]}{\text{Var}[Y]}$$

Indices are estimated via the `SobolEFF` routine in R with 10,000 Monte Carlo samples.

The analysis is conducted under two input distributions, to assess the sensitivity of the results to the choice of distribution:
- **Uniform**: $m_I, H, c_\sigma \sim \mathcal{U}[0, 1]$
- **Truncated normal**: $m_I, H, c_\sigma \sim \mathcal{N}(1/2,\ 1/12)$ truncated to [0, 1] — same mean and variance as the uniform

---

## Results

### Sobol indices for $U_{max}$ (uniform inputs)

| Variable | $S_i$ (order 1) | $ST_i$ (total) |
|---|---|---|
| $m_I$ | **0.993** | **0.994** |
| $H$ | 0.005 | 0.007 |
| $c_\sigma$ | −0.001 | 0.003 |

The impactor mass dominates almost entirely. The negative value for $c_\sigma$ is a Monte Carlo estimation artefact.

### Sobol indices for $f_{max}$ (uniform inputs)

| Variable | $S_i$ (order 1) | $ST_i$ (total) |
|---|---|---|
| $m_I$ | 0.006 | 0.000 |
| $H$ | 0.314 | 0.310 |
| $c_\sigma$ | **0.690** | **0.686** |

The stress coefficient is the dominant driver of contact force variance, followed by sill thickness. Impactor mass has negligible influence.

### Temporal analysis

- **Internal energy $U(t)$**: $m_I$ becomes dominant at large $t$; at early times $H$ and $c_\sigma$ account for a larger share of variance. First-order and total indices remain close throughout — interactions are negligible.
- **Contact force $f(t)$**: $m_I$ remains negligible at all times. $c_\sigma$ dominates at early times, $H$ gains influence later. At $t > 60$s, total indices diverge from first-order indices, indicating emerging interactions between variables.

### Effect of input distribution

Changing from uniform to truncated normal inputs:
- **No significant effect** on $U_{max}$ and $U(t)$ sensitivity indices — $m_I$ remains dominant.
- **Significant effect** on $f(t)$: under uniform inputs, $H$ and $c_\sigma$ converge to similar influence at end of simulation; under truncated normal, $c_\sigma$ remains dominant throughout.

This shows that the choice of input distribution is not neutral, especially for contact force dynamics.

---

## Key takeaways

- **The sensitivity structure is distribution-dependent.** Two input distributions with identical mean and variance (uniform vs. truncated normal) yield different conclusions for contact force, while internal energy remains robust. The choice of input distribution is an assumption the data does not determine — and it propagates to the output.
- For **contact force**, reducing uncertainty on $c_\sigma$ (stress coefficient) would have the greatest impact on simulation precision.
- For **energy absorption**, controlling $m_I$ is critical — it drives nearly all output variance.

---

## Why this matters beyond crash simulation

The distribution-dependence result is a **model risk** finding, not a mechanical one.

A variance-based sensitivity analysis answers "which inputs drive the uncertainty of my output?" — but the answer itself depends on how the inputs are assumed to be distributed. Here, holding mean and variance fixed and changing only the distributional shape was enough to alter which variable dominates $f(t)$.

The same failure mode appears in any risk model whose inputs are assumed rather than observed. In insurance pricing, a loss model calibrated on a historical period carries an implicit assumption that the mechanism generating losses has not changed. When it has — climate-driven perils are the current example — the model remains internally valid while producing an answer for a world that no longer exists.

Quantifying uncertainty is therefore not sufficient. One also has to quantify how sensitive the answer is to the assumptions that were never tested against data.

---

## Academic context

| | |
|---|---|
| Institution | École Centrale de Lyon |
| Partner Student | Manon Bourgade |
| Academic Partner | IFSTTAR (Université Gustave Eiffel) |
| Supervisors (ECL) | Céline Helbert, Christophette Blanchet |
| Supervisors (IFSTTAR) | Éric Jacquelin, Denis Brizard |
| Date | March 2021 |
| Language | R |
