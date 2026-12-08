# ChemWorks

An interactive Streamlit teaching app for simple galactic chemical evolution.
Compare closed-box, leaky-box, accreting-box, and pre-enriched closed-box models.

## Run locally

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

Requires Python 3.10 or later. On Windows activate with `.venv\Scripts\activate`.

## Features

- Single model tab with four model buttons and only relevant parameter controls.
- Compare models tab with shared physics and independent model-specific controls.
- Stellar MDF as the main plot, plus an adjustable metal-poor threshold.
- Shared yield, returned fraction, star formation efficiency, and evolution time.
- Adjustable outflow, inflow, inflow composition, and initial enrichment.
- Gas metallicity versus time and gas fraction.
- Mass-weighted stellar metallicity distributions per dex.
- Gas, locked stellar mass, and star formation histories.
- Equations, classroom activities, and CSV downloads including parameters.

## Model

A single well-mixed reservoir with instantaneous recycling, constant yield,
and SFR = epsilon * gas mass. Inflow = Lambda * SFR and outflow = eta * SFR.
The yield is new metal mass per mass locked in long-lived stars and remnants.
All masses are normalized to the initial gas mass. Pre-enriched is a closed
box with nonzero initial metallicity. Accretion is proportional to SFR,
not an exponential infall prescription. Exact analytical time solutions
avoid numerical integration errors. Stellar MDFs use interval birth
metallicities and exact differences in locked stellar mass.

The model tracks total Z; log10(Z/Z_sun) is a metallicity proxy, not [Fe/H].
It omits delayed enrichment, element ratios, spatial structure, and
observational scatter. At fixed time, ambient-composition outflow leaves
Z unchanged under the adopted linear star formation law; comparisons at
fixed gas fraction show its effect on effective yield.

## Validation

```bash
python -m unittest discover -s tests -v
```

Checks the closed-box relation, gas equilibrium, mass and metal conservation,
outflow behavior, and MDF normalization.

## Streamlit Community Cloud

Select this repository and set the main file path to `app.py`.
Dependencies are specified in `requirements.txt`.

## Observational comparison

The default overlay requests Casagrande et al. (2011), A&A 530, A138,
VizieR `J/A+A/530/A138/catalog`, selecting `pedig = irfm`, parallax >=25 mas
(nominal distance <=40 pc), and finite `[M/H]`. This is an unweighted nearby
catalog subset, not the paper's corrected MDF or a complete long-lived-star
census. It includes F/G stars with different lifetimes. No completeness,
vertical structure, age, or measurement-error correction is applied.
The model's locked-mass MDF only traces surviving star counts for a fixed
IMF and an all-surviving stellar mass interval. Treat this overlay as a
qualitative classroom comparison.

Reference: https://doi.org/10.1051/0004-6361/201016276 .
Catalog: https://vizier.cds.unistra.fr/viz-bin/VizieR?-source=J/A%2BA/530/A138 .
This app uses the VizieR catalogue access tool, CDS, Strasbourg, France
(https://doi.org/10.26093/cds/vizier).

The reference is from 2011, not a recent survey. Data are downloaded on demand
with a mirror fallback and cached for one hour. On failure the app displays
a message and continues with model plots; no synthetic reference is substituted.
Live catalog access could not be verified in the development environment;
the parser, sample cuts, and failure path have automated checks.

To substitute a newer observed sample, upload a CSV containing one star per
row and a metallicity column named `[M/H]`, `mh`, `[Fe/H]`, or `feh`.
Non-finite values are removed. All other quality and completeness cuts must
be applied beforehand. Iron-abundance inputs show an explicit warning
because the model tracks total metallicity. Both histograms are normalized
by their full model/sample totals, not by the zoomed viewing window.
