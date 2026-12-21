"""Regenerate the 32 x 24 S9 map with a separate 60-digit solve at each temperature."""
import csv
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sono_s9 import mixture


def main():
    fractions = np.logspace(-5, -2, 32)
    temperatures = np.linspace(1500, 6000, 24)
    shape = (len(temperatures), len(fractions))
    rate, ratio, sel = (np.empty(shape) for _ in range(3))
    rows = []
    for j, temperature in enumerate(temperatures):
        for i, fraction in enumerate(fractions):
            weighted, mean = mixture(fraction, temperature)
            ethylene, ethyl = weighted
            rate[j, i] = ethylene
            ratio[j, i] = ethylene / mean[0]
            sel[j, i] = ethylene / (ethylene + ethyl)
            rows.append((fraction, temperature, ethylene, ratio[j, i], sel[j, i]))
    np.savez_compressed(HERE / "figS3_sono.npz", f=fractions, T_hot=temperatures,
                        rate=rate, ratio=ratio, sel=sel)
    with (HERE / "figS3_sono.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["hot-spot fraction", "T_hot", "C2H4 formation rate", "<r(T)>/r(<T>)", "selectivity to C2H4"])
        writer.writerow(["", "K", "s^-1 site^-1", "", ""])
        writer.writerows(rows)
    print("log10 ratio range:", np.log10([ratio.min(), ratio.max()]))


if __name__ == "__main__":
    main()
