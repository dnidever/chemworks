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
