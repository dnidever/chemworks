"""One-zone chemical evolution; masses normalized to the initial gas mass.

Yield p is newly produced metal mass per mass locked in long-lived stars.
Inflow = Lambda * SFR; outflow = eta * SFR, with ambient gas metallicity.
"""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Parameters:
    yield_z: float = 0.014
    return_fraction: float = 0.4
    efficiency: float = 0.3  # Gyr^-1
    duration: float = 13.0  # Gyr
    initial_z: float = 0.0
    inflow_z: float = 0.0
    inflow_loading: float = 0.0
    outflow_loading: float = 0.0


def evolve(p: Parameters, n=2001):
    """Exact solution for constant coefficients and SFR = efficiency * gas."""
    if not (0 <= p.return_fraction < 1):
        raise ValueError("Return fraction must be in [0, 1).")
    if n < 2 or any(not np.isfinite(v) or v < 0 for k, v in vars(p).items()
                    if k != 'return_fraction') or p.duration <= 0:
        raise ValueError("Use finite nonnegative parameters, positive duration and n >= 2.")
    t = np.linspace(0, p.duration, n)
    locked = (1 - p.return_fraction) * p.efficiency
    k = (1 - p.return_fraction + p.outflow_loading - p.inflow_loading) * p.efficiency
    gas = np.exp(-k * t)
    integral = t if abs(k) < 1e-12 else -np.expm1(-k * t) / k
    stars = locked * integral
    accreted = p.inflow_loading * p.efficiency * integral
    expelled = p.outflow_loading * p.efficiency * integral
    dilution = p.inflow_loading * p.efficiency
    if dilution == 0:
        z = p.initial_z + p.yield_z * locked * t
    else:
        equilibrium = p.inflow_z + p.yield_z * (1-p.return_fraction) / p.inflow_loading
        z = p.initial_z + (equilibrium-p.initial_z) * (-np.expm1(-dilution*t))
    return dict(time=t, gas=gas, stars=stars, metallicity=z,
                gas_fraction=gas/(gas+stars), sfr=p.efficiency*gas,
                accreted=accreted, expelled=expelled)


def stellar_mdf(history, edges, solar_z=0.014):
    """Mass-weighted density per dex; exact interval stellar masses.

    Midpoint birth Z uses time-midpoint interpolation. This is a binned
    approximation; no random sampling or observational scatter is added.
    """
    z = (history['metallicity'][1:] + history['metallicity'][:-1])/2
    weights = np.diff(history['stars'])
    positive = z > 0
    counts, _ = np.histogram(np.log10(z[positive]/solar_z), bins=edges,
                             weights=weights[positive])
    total = weights.sum()
    return counts / (total*np.diff(edges)) if total > 0 else np.zeros(len(edges)-1)
