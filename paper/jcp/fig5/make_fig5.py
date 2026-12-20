# -*- coding: utf-8 -*-
r"""FIG. 5：裸 BiVO₄ 光阳极的标定与留出预测（Li 2024 Fig. 4a 的 V_photo(φ)）。

数据在 bivo4_data/（文献图的数字化结果，说明见其中 README.md），模型与流程在 bivo4_fit/：
  fit_bivo4.py --constant-kr   标定 9 组不含 w 的参数，保存到 constant_kr/
  compare_constant_kr.py       从冻结参数重算留出预测、判据和 J–U 对照
  g_estimate.py     只用 Li 2024 Fig. 2 暗态 PIA(U) 预估 g，写 g_estimate_output.txt

    python paper/jcp/fig5/make_fig5.py            # 从验收的 144 个留出电压导出作图表、差值与参考图
    python paper/jcp/fig5/make_fig5.py --predict  # 从冻结参数重新求稳态，更新判据与作图表
    python paper/jcp/fig5/make_fig5.py --refit    # 先重新标定 9 组（并行，约 20 分钟）
"""
import os
import argparse
import csv
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
FIT = os.path.join(HERE, "bivo4_fit")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
RUNS = [(m, G) for m in ("M1", "M0", "M1eta") for G in ("30", "100", "1000")]


def run(*args):
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(filter(None, [ROOT, os.environ.get("PYTHONPATH")])),
               OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "1"))
    r = subprocess.run([sys.executable, "-W", "ignore"] + list(args), cwd=FIT, env=env,
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("%s 失败（退出码 %d）：\n%s" % (" ".join(args), r.returncode, r.stderr[-3000:]))
    return r.stdout


def export_predictions():
    # Keep the measured points and dark-inversion baseline at the precision
    # used in the accepted figure; replace only the nine model series.
    directory = Path(FIT) / "constant_kr"
    with (directory / "heldout_predictions.dat").open() as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    lookup = {(r["model"], int(r["Gamma_nm2"]), int(r["point"])): r for r in records}
    assert len(lookup) == len(records) == 144
    with (Path(FIT) / "fig4a_predictions.csv").open() as stream:
        rows = list(csv.reader(stream))
    header, units = rows[:2]
    assert len(rows[2:]) == 16 and len({r[0] for r in rows[2:]}) == 16
    target = directory / "fig5_predictions.csv"
    with target.open("w", newline="", encoding="utf-8") as stream, (directory / "fig5_changes.tsv").open("w", newline="") as diff:
        writer = csv.writer(stream, lineterminator="\n")
        changes = csv.writer(diff, delimiter="\t", lineterminator="\n")
        changes.writerow(["point", "phi_mW_cm2", "model", "Gamma_nm2", "old_plotted_V", "new_V", "change_V"])
        writer.writerows([header, units])
        for old in rows[2:]:
            row = old[:6]
            for col, label in enumerate(header[6:], 6):
                _, model, gamma = label.split("_")
                r = lookup[model, int(gamma[1:]), int(old[0])]
                assert all(float(r[k]) == float(v) for k,v in zip(
                    ("phi_mW_cm2", "observed_V", "u_obs_V"), old[1:4]))
                row.append(r["predicted_V"])
                changes.writerow([old[0], old[1], model, gamma[1:], old[col], r["predicted_V"],
                                  float(r["predicted_V"]) - float(old[col])])
            writer.writerow(row)
    print(target)
    return target


def reference_plot(target):
    import numpy as np
    sys.path[:0] = [FIT, ROOT]
    import bivo4_model as model
    import predict_fig4a as prediction
    with target.open() as stream:
        rows = csv.DictReader(stream)
        next(rows)  # units
        data = list(rows)
    def column(name):
        return np.array([float(row[name]) for row in data])
    phi = column("phi")
    curves = {key: column("V_%s_G%g" % key) for key in prediction.RUNS}
    prediction.plot(phi, column("V_obs"), column("u_V_obs"), column("V_baseline_darkJU"),
                    phi <= 3, curves, model.load_calibration(), directory=target.parent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--predict", action="store_true")
    args = parser.parse_args()
    if args.refit:
        with ThreadPoolExecutor(max_workers=min(len(RUNS), os.cpu_count() or 1)) as ex:
            for (m, G), out in zip(RUNS, ex.map(lambda mg: run("fit_bivo4.py", *mg, "--constant-kr"), RUNS)):
                print("%s Γ=%s: %s" % (m, G, out.strip().splitlines()[-1]))
    if args.predict or args.refit:
        print(run("compare_constant_kr.py", "constant_kr", "--workers", str(min(len(RUNS), os.cpu_count() or 1))))
    reference_plot(export_predictions())
