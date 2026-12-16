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

# 析氢（Volmer、Heyrovsky、Tafel），FIG. 3(a) 与 FIG. 4(b) 共用。三步都可逆。
# 反应自由能是 0 V vs SHE、a(H⁺) = 1、p(H₂) = 1 bar 下的值，取 ΔG_H* = −0.10 eV：
# Volmer ΔG_H*，Heyrovsky −ΔG_H*，Tafel −2ΔG_H*，所以两条路径的总反应 2H⁺ + 2e⁻ → H₂ 的 ΔG 都是 0，
# 平衡电位落在 0 V vs RHE。pH 只经 H⁺ 活度进入，Nernst 关系由此自动成立。
HER_TEXT = ("H+ + e- + * <-> H*            {beta_ct: 0.5}\n"
            "H* + H+ + e- <-> H2 + *       {beta_ct: 0.5}\n"
            "2H* <-> H2 + 2*\n")
HER_DG_H = -0.10
HER_EA = (0.45, 0.60, 0.75)                                 # 本征正向活化自由能（eV），0 V vs SHE，不随 ΔG_H* 变


def her_dg(dG_H):
    """三步的反应自由能（Volmer、Heyrovsky、Tafel）由 ΔG_H* 推出。"""
    return (dG_H, -dG_H, -2.0 * dG_H)


def her_ga(dG_H):
    """三步实际用的正向能垒：max(Ea, ΔG, 0)，保证正、逆向能垒都不为负（CatMAP 等程序的通用约定）。
    KinSTEP 本身不截断能垒，只在逆向能垒为负时给出警告，所以在这里截。
    约束按 0 V vs SHE 的能量施加；FIG. 3(a)、4(b) 都在 pH 0 的阴极侧（U ≤ 0 V vs RHE = SHE），
    电位使两个电化学步的 Ga − ΔG 只增不减，Ga 也保持为正，所以各工况下同样满足。"""
    return tuple(max(ea, dg, 0.0) for ea, dg in zip(HER_EA, her_dg(dG_H)))


HER_DG, HER_GA = her_dg(HER_DG_H), her_ga(HER_DG_H)
HER_T, HER_P_H2, HER_GAMMA = 298.15, 1.0, 2.2e-5          # K、bar、位点面密度 mol m⁻²


def u_she(u_rhe, pH, T_K=HER_T):
    """RHE 标度的电位换成 SHE：U_SHE = U_RHE − (k_BT ln10 / e)·pH。"""
    from kinstep.units import K_B_EV, LN10
    return u_rhe - K_B_EV * T_K * LN10 * pH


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
