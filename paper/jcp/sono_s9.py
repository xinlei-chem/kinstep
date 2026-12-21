"""Independent phase solutions shared by the SI S9 tables and figures."""
from functools import lru_cache

import numpy as np

import _common  # locate KinSTEP in the source archive
from kinstep import mech
from kinstep.analyze import energetics_from_arrays
from kinstep.solve import steady_state

BULK, HOT = 350.0, 5000.0
MECHANISM = mech.from_text(
    "C2H6 + 2* <-> C2H5* + H*\nC2H5* + * -> C2H4* + H*\n"
    "C2H4* -> C2H4 + *\nC2H5* -> C2H5 + *\n2H* -> H2 + 2*"
)
ENERGIES = energetics_from_arrays(MECHANISM, np.array([.55, 1.95, .60, .85, .70]),
                                 np.array([-.20, .35, .25, .40, -.30]))
PRESSURES = {"C2H6": 1., "C2H4": 1e-8, "C2H5": 1e-8, "H2": 1e-6}


@lru_cache(maxsize=None)
def product_rates(temperature, dps=60):
    """Signed ethylene and ethyl formation rates at one temperature."""
    result = steady_state(MECHANISM, ENERGIES, state={"T_K": float(temperature)},
                          p_gas=PRESSURES, precision="high", dps=dps, tol=1e-12,
                          strict_energy=False)
    rates = result.rate_net[2:4]
    if (not result.converged or result.precision != "high"
            or not np.all(np.isfinite(rates) & (rates > 0))):
        raise ArithmeticError(f"Unresolved product rate at {temperature} K ({dps} digits)")
    return rates


def mixture(fraction, hot=HOT, bulk=BULK):
    weighted = (1 - fraction) * product_rates(bulk) + fraction * product_rates(hot)
    mean = product_rates((1 - fraction) * bulk + fraction * hot)
    return weighted, mean
