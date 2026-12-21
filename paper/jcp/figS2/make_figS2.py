"""Regenerate Figure S2 and Tables S14/S15 from 60-digit phase solutions."""
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sono_s9 import BULK, HOT, mixture, product_rates
from kinstep.units import K_B_EV


def main():
    cold = product_rates(BULK)[0]
    hot = product_rates(HOT)[0]
    half = cold / (hot + cold)
    fig = []
    for f in np.logspace(-30, -2, 29):
        weighted, mean = mixture(f)
        fig.append((f, weighted[0], mean[0]))
    np.savetxt(HERE / "figS2_sono.dat", fig, header="hotspot_fraction  rate_weighted  rate_at_mean_T")

    rows = []
    for f in (half * 1e-3, half, half * 1e3, 1e-3):
        weighted, mean = mixture(f)
        rows.append((f, f * hot / weighted[0], weighted[0], mean[0], weighted[0] / mean[0]))
    np.savetxt(HERE / "tableS14.dat", rows,
               header="f_hot  hot_share  weighted_rate  mean_T_rate  ratio; rates per site per s")

    # Same centered 345/355 K difference as tests/t13_sono.py, at fixed hot T.
    # log1p retains the small change in cold flux even when the hot flux dominates.
    low, high = (product_rates(t)[0] for t in (BULK - 5, BULK + 5))
    rows = []
    for f in (0., half * .01, half, half * 100, 1e-6):
        wlow = (1 - f) * low + f * hot
        log_ratio = np.log1p((1 - f) * (high - low) / wlow)
        rows.append((f, K_B_EV * BULK**2 * log_ratio / 10))
    np.savetxt(HERE / "tableS15.dat", rows, header="f_hot  Eapp_eV")


if __name__ == "__main__":
    main()
