# -*- coding: utf-8 -*-
r"""FIG. 5：裸 BiVO₄ 光阳极的标定与留出预测（Li 2024 Fig. 4a 的 V_photo(φ)）。

数据在 bivo4_data/（文献图的数字化结果，说明见其中 README.md），模型与流程在 bivo4_fit/：
  fit_bivo4.py      标定：M1、M0、M1η 三个模型 × Γ = 30、100、1000 nm⁻²，共 9 组，写 fit_*.json
  summarize_fits.py 汇总标定：fit_params.csv、fit_groups.csv、corr_*.csv
  predict_fig4a.py  读冻结的 fit_*.json 做留出预测：fig4a_predictions.csv（FIG. 5 的数据）、fig4a_criteria.csv、
                    calib_residuals_*.csv
  g_estimate.py     只用 Li 2024 Fig. 2 暗态 PIA(U) 预估 g，写 g_estimate_output.txt

    python paper/jcp/fig5/make_fig5.py            # 用已冻结的标定参数：汇总 + 预测，约 1 分钟
    python paper/jcp/fig5/make_fig5.py --refit    # 先重新标定 9 组（并行，约 20 分钟）
"""
import os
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


if __name__ == "__main__":
    if "--refit" in sys.argv:
        with ThreadPoolExecutor(max_workers=min(len(RUNS), os.cpu_count() or 1)) as ex:
            for (m, G), out in zip(RUNS, ex.map(lambda mg: run("fit_bivo4.py", *mg), RUNS)):
                print("%s Γ=%s: %s" % (m, G, out.strip().splitlines()[-1]))
    with open(os.path.join(FIT, "g_estimate_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(run("g_estimate.py"))
    run("summarize_fits.py")
    print(run("predict_fig4a.py"), end="")
