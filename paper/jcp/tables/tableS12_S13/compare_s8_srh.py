"""Export the two asymmetric TABLE S12 profiles before and after the SRH change.

Run make_tableS12_S13.py in both checkouts first (before: 4ecd88e).
Pass the two checkout directories to this script to compare the profiles and crossovers.
"""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

import numpy as np


def profile(root):
    sys.path.insert(0, str(root / "paper/jcp/tables/tableS12_S13"))
    sys.path.insert(0, str(root))
    import make_tableS12_S13 as s8
    import kinstep.drivers.photo as photo

    if Path(photo.__file__).resolve() != root / "kinstep/drivers/photo.py":
        raise RuntimeError(f"Wrong KinSTEP checkout for {root}")
    flux = np.logspace(13, 26, 20)
    rows = []
    for f in (0.2, 0.8):
        curve = []
        for F in flux:
            state = s8.state(F, qfl_frac_n=f)
            assert state["recomb_srh_const"] == 0.0
            res, x, info = photo.photo_steady(s8.mech, s8.en, state, p_gas=s8.PG, c_liq=s8.CL, tol=1e-9)
            if not info["converged"]:
                raise RuntimeError(f"Unconverged S8 point: f={f}, flux={F}")
            curve.append([f, F, abs(res.rate_net[1]), x, info["IQE"], info["R_rec"]])
        curve = np.array(curve)
        order = np.gradient(np.log10(curve[:, 2]), np.log10(flux))
        rows.extend(np.column_stack([curve, order]))
    np.savetxt(sys.stdout, rows, fmt="%.17g")


def compare(before, after, output):
    curves = []
    for root in (before, after):
        text = subprocess.check_output([sys.executable, __file__, "--profile", str(root)], text=True)
        curves.append(np.loadtxt(io.StringIO(text)))
    old, new = curves
    np.testing.assert_array_equal(old[:, :2], new[:, :2])
    names = ["rate_per_site_s", "x", "IQE", "Rrec_per_site_s", "local_order"]
    columns = ["f", "photon_flux_m-2_s-1"]
    data = [old[:, 0], old[:, 1]]
    for i, name in enumerate(names, start=2):
        columns.extend([name+"_old", name+"_new", name+"_diff"])
        data.extend([old[:, i], new[:, i], new[:, i]-old[:, i]])
    np.savetxt(output, np.column_stack(data), delimiter="\t", header="\t".join(columns), comments="", fmt="%.17g")
    save_summary(before, after, curves, output)


def save_summary(before, after, curves, output):
    endpoints = []
    for root, curve in zip((before, after), curves):
        folder = root / "paper/jcp/tables/tableS12_S13"
        with (folder / "tableS13_crossover.csv").open(newline="") as fh:
            crossings = {float(row["f"]): row for row in csv.DictReader(fh)}
        with (folder / "tableS12_orders.csv").open(newline="") as fh:
            orders = {row["case"]: row for row in csv.DictReader(fh)}
        summary = []
        for f in np.unique(curve[:, 0]):
            slope = curve[curve[:, 0] == f, -1]
            row = crossings[f]
            low, high = slope[:3].mean(), slope[-3:].mean()
            s12 = orders[f"n = 1 (hole), f = {f}"]
            np.testing.assert_allclose([low, high], [float(s12["order_low"]), float(s12["order_high"])],
                                       rtol=1e-12, atol=0)
            summary.append([low, high, float(row["Gstar_analytic"]),
                            float(row["Gstar_code"]), float(row["rel_diff"])])
        endpoints.append(np.array(summary))
    columns = ["f"]
    data = [np.unique(curves[0][:, 0])]
    for i, name in enumerate(["order_low", "order_high", "Gstar_analytic", "Gstar_code", "rel_diff"]):
        columns.extend([name+"_old", name+"_new"])
        data.extend([arr[:, i] for arr in endpoints])
    np.savetxt(output.with_name(output.stem+"_summary.dat"), np.column_stack(data), delimiter="\t",
               header="\t".join(columns), comments="", fmt="%.17g")


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--profile":
        profile(Path(sys.argv[2]).resolve())
    else:
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("before", type=Path)
        parser.add_argument("after", type=Path)
        parser.add_argument("--output", type=Path, default=Path(__file__).with_name("s8_srh_before_after.dat"))
        args = parser.parse_args()
        compare(args.before.resolve(), args.after.resolve(), args.output)
