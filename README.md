# The Hubble constant across four cosmological probes

## About the project

The Hubble constant, \(H_0\), describes the Universe's present expansion rate. This study asks how its inferred value changes when the same curved, constant-\(w\) cosmological model is fitted separately to DES-Y3 BAO, DESI DR2 BAO, Pantheon+SH0ES, and a compressed approximation to Planck 2018 CMB information. The aim is to see which datasets localize \(H_0\), how their distributions differ, and which assumptions shape that comparison. The likelihoods are **not combined** into one result.

## The problem

BAO, calibrated supernovae, and CMB information constrain expansion in different ways. BAO measures distances relative to the sound horizon \(r_d\), so an absolute \(H_0\) inference depends on an early-Universe calibration. Pantheon+SH0ES includes an absolute distance calibration, while Planck infers late-time expansion from early-Universe information within a model. Comparing their Gaussian summaries without accounting for these differences can make a broad or asymmetric posterior look more decisive than it is.

## Approach

Each dataset has its own CosmoSIS pipeline. All four continuously sample \(H_0\) from 45 to 110 km s⁻¹ Mpc⁻¹, matter density \(\Omega_m\) from 0.20 to 0.40, curvature density \(\Omega_k\) from −0.01 to +0.01, and constant dark-energy equation of state \(w\) from −1 to just below −1/3. Radiation follows fixed standard photon and neutrino settings. Dark-energy density is derived from \(\Omega_r+\Omega_m+\Omega_k+\Omega_{\rm DE}=1\), rather than fixed independently. Some allowed combinations near \(w=-1/3\) do not accelerate today; that is tracked in the analysis.

DES-Y3 contributes a transverse BAO distance at effective redshift 0.835. DESI DR2 contributes BAO distances across seven redshift bins. Both use CAMB's calculated sound horizon under stated early-Universe inputs, including fixed \(\Omega_b=0.048\); neither includes a BBN observational likelihood. Pantheon+SH0ES also samples the supernova magnitude nuisance parameter. The Planck comparison samples \(\Omega_b\) and uses a deliberately simplified likelihood for the acoustic scale and physical matter densities. It is **not** the full Planck power-spectrum analysis.

The saved chains were marginalized over the other sampled parameters to obtain an \(H_0\) distribution for each dataset. A Gaussian was then fitted descriptively with its center at the chain mean and its width at one sample standard deviation. The corner plots show the sampled one-dimensional distributions on the diagonal and joint parameter contours below it.

## What the current runs show

| Independent dataset | Descriptive Gaussian center ± 1σ for \(H_0\) (km s⁻¹ Mpc⁻¹) | Mean sampled \(w\) | Shape and interpretation |
|---|---:|---:|---|
| DES-Y3 BAO | 77.23 ± 16.96 | −0.727 | Very broad; one BAO distance leaves strong parameter degeneracy. The sample's smoothed mode is about 65.67, far from the Gaussian center. |
| Pantheon+SH0ES | 73.36 ± 1.00 | −0.877 | Narrow, largely because SH0ES supplies the absolute distance calibration. |
| DESI DR2 BAO | 64.66 ± 3.01 | −0.911 | More localized than DES-Y3 because it spans several redshifts; the distribution is asymmetric. |
| Planck 2018 compressed | 63.70 ± 2.84 | −0.851 | Similar width to DESI in this setup, but based on an approximate compressed likelihood. |

**These numbers are provisional diagnostics, not reported measurements.** None of the four chains passed the agreed autocorrelation convergence rule within the maximum of three checks per dataset. Their centers and widths could change with better exploration of parameter space, so this study does not yet quantify a statistically reliable \(H_0\) discrepancy.

## Corner plots for every continuous pipeline

Black dashed lines mark the same reference cosmology on each diagonal and both axes of every joint panel. These are comparison benchmarks, not acceptance thresholds or additional likelihood constraints. The [Planck 2018 base-ΛCDM results](https://www.aanda.org/articles/aa/full_html/2020/09/aa33910-18/aa33910-18.html) motivate H₀ = 67.4 km s⁻¹ Mpc⁻¹ and Ωₘ = 0.315; Ωₖ = 0 and w = −1 specify flat ΛCDM. The Planck baryon reference Ω_b = 0.0493 matches the configured fiducial (rounded from Ω_b h² ≈ 0.0224 and h = 0.674). Pantheon's M = −19.35 is its configured nuisance-parameter fiducial, not a known universal constant. No uncertainty bands are implied by these single reference lines.

### All four independent pipelines

The overlay compares their four shared parameters; colours distinguish probes.

![Continuous corner overlay for all four pipelines](output/continuous/figures/continuous_corner.png)

### Earlier fixed-curvature pipelines

Colours represent fixed Ωₖ choices. The w = −1 reference lies outside these historical runs' phantom-w prior [−1.5, −1.3]; the displayed axis is extended to show it.

![Earlier fixed-curvature H0–w corner comparison](output/curved/native_postprocess/corner/h0_w_corner.png)

### Reproduce the figures

With NumPy, Matplotlib and GetDist installed, regenerate all five continuous corner figures from the saved chains:

```sh
python scripts/plotting/getdist_corner.py
```

To regenerate the earlier fixed-curvature comparison in a CosmoSIS environment:

```sh
sh scripts/plotting/create_native_figures.sh
```

Both commands reuse the saved chains, discard 30% burn-in and thin by ten. They do not rerun sampling or change the convergence status.

## What needs improvement

1. Improve chain mixing and establish convergence before treating any Gaussian center or width as a result. The three-check limit has already been reached for these runs.
2. Quantify how BAO's \(H_0\) result shifts under alternative sound-horizon calibrations and reasonable prior boundaries, while preserving the same physics assumptions across comparisons.
3. Replace the compressed Planck approximation with the full likelihood if a direct Planck comparison is required.
4. Assess whether the intended physical model should require acceleration today throughout the prior, and examine how that choice changes the posteriors.

## Early dark energy extension

[`scripts/analysis/ede_analysis.py`](scripts/analysis/ede_analysis.py) compares matched ΛCDM and ΛCDM + axion-like early dark energy (EDE) models. The default probes are DES-Y3 BAO, DESI DR2 BAO, Pantheon+SH0ES, and Planck Lite, each fitted independently. The two models within each probe use the same shared parameters and priors, \(w=-1\), and identical radiation and neutrino settings. The default geometry is flat. The [CAMB adapter](scripts/modules/camb_ede.py) uses the usual cosmological constant at \(f_\mathrm{EDE}=0\) and CAMB’s `EarlyQuintessence` for positive fractions.

Use the Python interpreter in the CosmoSIS environment. Run these commands from the project directory.

```sh
python scripts/analysis/ede_analysis.py scan
python scripts/analysis/ede_analysis.py scan --accuracy 1.5 --run-dir .run-data/ede/accuracy-check
python scripts/analysis/ede_analysis.py fit --steps 20 --walkers 24 --workers 4 --run-dir .run-data/ede/pilot
python scripts/analysis/ede_analysis.py summarize --run-dir .run-data/ede/pilot
```

The scan evaluates the likelihoods at fixed cosmological parameters and writes `scan.csv` and `scan.png`. Its likelihood differences are point evaluations. Use `--accuracy`, `--ell-accuracy`, and `--ell-sampling` to check the stability of the CMB spectra and log-likelihood near the posterior region before interpreting a fit. The pilot checks that both models sample end to end. Increase `--steps` with the same settings and run directory to resume to a higher total step count. Use separate run directories for independent ensembles or changes to the CAMB numerical settings.

The default EDE fit samples \(0\le f_\mathrm{EDE}\le0.15\) at fixed \(n=3\), \(z_c=3500\), and \(\theta_i=2.8\). To sample the peak redshift and initial field angle, run the EDE fit with `--free-shape`. This uses uniform priors in \(\log_{10}z_c\) and \(\theta_i\), with adjustable bounds via `--zc-range` and `--theta-range`. Pass `--curved` to both `fit` and `summarize` for the matched curved models. At zero EDE, the redshift and field angle cannot be identified, so compare the separately fitted baseline with the EDE model and check sensitivity to the EDE priors.

BAO and Pantheon use a fixed physical baryon density \(\Omega_bh^2=0.0224\) by default. Repeat each BAO pair with alternative `--ombh2` settings to see how the calibration changes the inferred shift. Pantheon's \(r_d\) is a model prediction derived from the sampled cosmology. Planck samples \(\Omega_b h^2\), \(A_s\), \(n_s\), and \(\tau\). The original four-probe runs used a fixed fractional baryon density for BAO, so the EDE study uses its own matched baseline.

`summarize` writes posterior medians and 16th–84th percentiles, shifts between each matched pair, and a plot of \(H_0\) and \(r_d\). The fit-quality column uses the best likelihood among saved post-burn-in samples. It is a diagnostic and can improve with further sampling. Each fit also saves its convergence audit and input fingerprints. Use adequately mixed independent ensembles and the convergence criteria before interpreting \(H_0\) shifts.

Use `--probe planck-compressed` for a three-observable pipeline check. For a full temperature and polarization comparison, `--probe planck-full` expects the official Planck 2018 `plc_3.0` data directory via `--planck-data`, the Standard Library’s compiled `planck_interface.so`, and matching Plik nuisance values and priors via `--planck-nuisance-values` and `--planck-nuisance-priors`. This option selects high-\(\ell\) TTTEEE, low-\(\ell\) Commander TT, and low-\(\ell\) SimAll EE. Validate the full likelihood setup and baseline fit before drawing a CMB constraint. See the [Planck likelihood documentation](https://cobaya.readthedocs.io/en/latest/likelihood_planck.html).

### Four-model convergence study

Run `python scripts/analysis/ede_study.py` in the CosmoSIS environment to fit each of the four probes to flat ΛCDM and CAMB’s effective-fluid EDE with \(n=2\), \(n=3\), and \(n\to\infty\). These exponents give late oscillatory equations of state \(w_{\rm osc}=1/3,1/2,1\), respectively. The three EDE fits sample the same peak fraction at \(z_c=3500\). The finite-exponent fits fix \(\theta_i=2.8\). The adapter converts the shared peak definition to CAMB’s fluid transition parameters. The study uses the same fluid approximation for all three variants after the unaveraged \(n=2\) scalar-field calculation showed CMB spectra that varied strongly with numerical settings. See [CAMB’s dark-energy model definitions](https://camb.readthedocs.io/en/latest/dark_energy.html).

The driver extends each emcee chain until every sampled parameter and the derived \(r_d\) have at least 50 integrated autocorrelation times per walker and at least 1,000 effective samples across walkers after the 30% burn-in. The autocorrelation estimates must also change by at most 20% between consecutive checks. The driver resumes compatible saved chains and uses `--max-steps` to bound each fit’s total steps per walker. It also accepts `--jobs` and `--workers` to set concurrent fits and CosmoSIS workers per fit. Planck Lite uses a 25-point CAMB transfer redshift grid. At four validation points, increasing it to the pilot setting of 150 changed \(-2\log L\) by at most 0.16.

The report contains four model-specific corner PNGs and a table of medians, central 68% intervals, and shifts from the same probe’s ΛCDM fit. Both the plots and table identify unconverged checkpoints as provisional. Use `python scripts/analysis/ede_study.py --report-only` for a report from the current audited chain prefixes or `python scripts/analysis/ede_study.py --watch` to refresh it as separate fit jobs finish. The report and audit logs are under `.run-data/ede/exponent-fluid-study`.

## Final thoughts

The clearest finding so far is methodological: one DES-Y3 BAO distance does not isolate \(H_0\) when \(\Omega_m\), \(\Omega_k\), and \(w\) are free, while several DESI BAO redshifts localize it more strongly under the chosen sound-horizon model. Pantheon+SH0ES and the compressed Planck pipeline appear to favor different regions of \(H_0\), but the present chains are not converged and the Planck likelihood is approximate. The project therefore illustrates how the ruler calibration, dataset coverage, and model freedom affect \(H_0\) inference; it does not yet establish a resolution of the Hubble tension.

## Repository layout

| Folder | Purpose |
|---|---|
| `scripts/plotting/` | Generate figures and customize CosmoSIS plot presentation. |
| `scripts/analysis/` | Run fits, validate cosmology, audit convergence, and summarize chains. |
| `scripts/modules/` | CosmoSIS likelihood and cosmological background modules loaded by pipeline configurations. |
| `scripts/runtime/` | Local CosmoSIS multiprocessing launcher. |
| `configs/` | Pipeline configurations and parameter values/priors. |
| `.run-data/` | Saved chains and analysis diagnostics. |
| `output/` | Generated figures. |

### Which files make the plots?

| File in `scripts/plotting/` | Role |
|---|---|
| `getdist_corner.py` | Creates the continuous corner overlay and individual corner plots for all four probes; reference values are defined here. |
| `create_continuous_figures.sh` | Shell entry point for the GetDist corner generator. |
| `corner_postprocess.py` | CosmoSIS extension drawing the earlier fixed-curvature H₀–w comparison. |
| `create_native_figures.sh` | Runs that fixed-curvature extension on the six saved chains. |
| `continuous_postprocess.py` | Alternative CosmoSIS extension for the continuous corner comparison, H₀ summaries, and parameter histograms. |
| `native_plot_tweaks.py` | Styling hook for native CosmoSIS posterior plots: labels, H₀ units, and Gaussian summaries. |

The analysis scripts are `hubble_analysis.py` (baseline fits and shared chain utilities), `curved_analysis.py` (fixed-curvature runs), `continuous_analysis.py` (continuous curved-wCDM runs), and `expanded_analysis.py` (DESI and compressed Planck chain audits). The modules are `des_y3_bao_supported.py` (DES-Y3 likelihood), `planck_compressed.py` (approximate Planck likelihood), and `curved_astropy_background.py` (background distances and density closure). `runtime/run_cosmosis_fork.py` launches CosmoSIS with the local multiprocessing adjustments.
