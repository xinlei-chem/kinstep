# -*- coding: utf-8 -*-
"""paper/jcp 下各入口脚本共用的路径与算例定义。

入口脚本开头把 paper/jcp 加进 sys.path 再 `from _common import ...`；这里再把仓库根目录和
tests/ 加进去，脚本因此在任何下载位置都能直接跑，不依赖安装，也不写死本机路径。
"""
import os
import subprocess
import sys

JCP = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(JCP))
TESTS = os.path.join(ROOT, "tests")
for _p in (TESTS, ROOT):
    if _p not in sys.path:
        sys.path.insert(0, _p)

# 合成氨 5 步（CATKINAS 例题的步序：H2 在前；写反会让能量与熵偏移错位）
NH3_TEXT = ("H2 + 2* <-> 2H*\nN2 + 2* <-> 2N*\nN* + H* <-> NH* + *\n"
            "NH* + H* <-> NH2* + *\nNH2* + H* <-> NH3 + 2*\n")
NH3_P = {"H2": 75.0, "N2": 25.0, "NH3": 1.0}
# CATKINAS 例题的输入常数（手抄位数；TABLE S6a 表注 a) 讨论这几位的影响）
KT_CATKINAS, A_PRE_CATKINAS, T_NOM_CATKINAS = 0.057994719627, 1.402306113158e13, 673.0


def t_eq():
    """CATKINAS 的 k_BT 换算成 KinSTEP 的温度（两边 k_B 取值不同，见 SI TABLE S3）。"""
    from kinstep.units import K_B_EV
    return T_NOM_CATKINAS * KT_CATKINAS / (K_B_EV * T_NOM_CATKINAS)


def env():
    """写进输出文件的运行环境：代码版本、依赖版本、机器。"""
    def ver(m):
        return __import__(m).__version__

    def git(*a):
        return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True).stdout.strip()

    cpu = ""
    try:
        cpu = [ln.split(":", 1)[1].strip() for ln in open("/proc/cpuinfo") if ln.startswith("model name")][0]
    except (OSError, IndexError):
        pass
    import platform
    import kinstep
    return dict(kinstep=kinstep.__version__, git_head=git("rev-parse", "--short", "HEAD"),
                kinstep_dirty=bool(git("status", "--porcelain", "kinstep")), cpu=cpu,
                python=platform.python_version(), numpy=ver("numpy"), scipy=ver("scipy"), mpmath=ver("mpmath"),
                OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS"))
