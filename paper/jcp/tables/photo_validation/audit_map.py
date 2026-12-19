"""Compare each Fig. 4(c) cell with its full-precision archived array."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np


def compare(new, archive, output):
    fields = ("qfl", "rate", "iqe", "order")
    for axis in ("flux", "krec"):
        np.testing.assert_array_equal(new[axis], archive["c_"+axis])
    for name in fields:
        assert np.isfinite(new[name]).all()
        assert new[name].shape == archive["c_"+name].shape
    with output.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["photon_flux_m2_s", "k_bi_per_site_s"] +
                        [f"{name}_{part}" for name in fields for part in ("archived","recomputed","delta")])
        for j, k_bi in enumerate(new["krec"]):
            for i, flux in enumerate(new["flux"]):
                values = []
                for name in fields:
                    old = archive["c_"+name][j,i]
                    actual = new[name][j,i]
                    values.extend((old,actual,actual-old))
                writer.writerow([flux,k_bi]+values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recomputed",type=Path,help="Use arrays already returned by make_fig4.row_c().")
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    fig = root / "paper/jcp/fig4"
    sys.path[:0] = [str(root),str(fig)]
    import make_fig4
    new = np.load(args.recomputed) if args.recomputed else make_fig4.row_c()
    with np.load(fig/"fig4_maps.npz") as archive:
        compare(new, archive, here/"fig4c_check.dat")
