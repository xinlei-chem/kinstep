# KinSTEP 代码存档说明

> 这份文件回答审稿人/读者会问的三个问题：**存档里有什么**、**第三方材料怎么处理的**、
> **拿到压缩包能跑到什么程度**。
> 建于 2026-10-23。改动发布口径时必须同时改这里和 `ATTRIBUTION.md`。

---

## 一、许可证

| 对象 | 许可证 |
|---|---|
| KinSTEP 本体（`kinstep/`、`tests/`、`examples/`、`run_all_tests.sh`、文档） | **GPL-3.0-or-later**，全文见 `LICENSE`（md5 `d32239bc…`，GNU 官方原文未改动） |

`pyproject.toml` 里 `license = "GPL-3.0-or-later"` 与 `license-files = ["LICENSE"]` 已对齐。

---

## 二、★ 第三方材料：存档里**不含**哪些，为什么

这是本项目发布前唯一需要判断的问题，结论如下。

### 2.1 CATKINAS 的算例数据 —— 不分发

CATKINAS（Chen、Wang、Hu，华东理工）是 **闭源发行物**（MATLAB pcode `.p`），
从 `catkinas.com/downloads/` 取得。其手册 **§2.2「版权应用」只授予"使用时必须在
出版物中引用"**，**没有授予再分发许可**。

因此其自带算例的输出
`Examples/result_curve/data1.mat`、`Examples/result_map/data1.mat`
**不随本存档分发**。

> 可核性不受影响：论文里逐数字报告的对比值已存进复现包 `paper/jcp/`
> （`paper/jcp/fig2/fig2_data.npz` 含 401 点的 CATKINAS 参考速率与覆盖度，
> `paper/jcp/fig3/fig3c_drc.dat`、`paper/jcp/figS1/figS1b_dps.dat` 同理）。
> 在科学论文中登载"我们对照的参考值"是正常且必要的做法，与再分发该软件是两回事。

想自己重跑这几套回归：自备 CATKINAS，然后

```bash
export KINSTEP_CATKINAS_DIR=/path/to/CATKINAS     # 解包后含 Examples/ 的那一层
./run_all_tests.sh
```

### 2.2 CatMAP 上游克隆 —— 不分发（但不是许可证原因）

`真值/catmap/` 下有 CatMAP（**GPLv3**，SUNCAT）的完整浅克隆，9.3 MB。
GPLv3 允许再分发，所以**法律上可以带**，但本存档仍然不带，理由有两条：

1. **对回归没有用处**。本套回归的真值**一个字节都不来自 CatMAP**
   （CatMAP 仓库里只有 2 个点的覆盖度参考输出，没有 TOF / 速率 / DRC；详见
   `真值/catmap/PROVENANCE.txt` 第二节）。CatMAP 是**功能对照**对象，不是真值来源。
2. **带着反而容易被误读**成 KinSTEP 衍生自 CatMAP。实际情况是零代码复制
   （`ATTRIBUTION.md` 第〇节），且从未 `import catmap`——没有 import，就不构成
   GPL 意义上的衍生作品。

`ATTRIBUTION.md` 第三节如实列出了与 CatMAP 的功能重合，以及立项依据所在的差异项。

### 2.3 Koper CO stripping 的参照实现 —— 不分发

T5 的参照是 Koper 等 1998 年论文（`[29]`，doi:10.1063/1.477230）的模型，
以及 J. W. Ager 公开的 Jupyter notebook 实现。T5 **不读任何外部文件**：
模型按论文重新实现，真值在脚本里逐数字写明来源。所以 T5 自足。

### 2.4 NIST 热化学数据

Shomate 系数取自 **NIST Chemistry WebBook（SRD 69）原始条目**，逐条标注来源，
不从任何二手手册转抄（`ATTRIBUTION.md` 第二节记录了这条自我更正）。

---

## 三、拿到存档能跑到什么程度

```bash
pip install -e .                 # 必需依赖：numpy、scipy、mpmath（高精度）
pip install -e ".[all]"          # 另加 matplotlib（作图）
./run_all_tests.sh
```

回归共 **76 项断言，全部能在干净下载后跑**（原先那个「需第三方软件」的档已经没有了，
因为它要比的**参考值**现在随包分发，见第二节）。只有一项出图检查需要可选件 matplotlib，
没装时按"跳过"计并打印原因，不报失败。

> 跳过不是静默的：汇总行会印「跳过 N 项」，每项跳过都打印原因。设了 `KINSTEP_CATKINAS_DIR`
> 时改读参考原件，并多一项逐元素核对原件与存档数组一致。

**实测的配置**（第二种是把新打的包装进空 venv 裸跑的）：

| 配置 | 结果 |
|---|---|
| 装了可选件 | **76 过 / 0 失败 / 0 跳过** |
| 只装必需依赖 | **75 过 / 0 失败 / 1 跳过**（出图那一项） |

**复现包**：`paper/jcp/` 按 JCP 稿的图号、表号各设一个子目录（`fig2/`、`figS3/`、
`tables/tableS6a/` 等），每个子目录一个入口脚本，脚本和它产出的数据放在一起；
脚本把结果写在自己旁边，从哪个工作目录运行都一样。

- FIG. 1 是流程图，没有计算数据；`fig1/` 存可编辑的幻灯片和它的场景描述。
- FIG. 2 与 TABLE S6a 对照的是 `tests/catkinas_refdata.npz` 里存档的 CATKINAS 参考数组，干净下载就能跑。
- FIG. 5 从 `fig5/bivo4_data/` 的文献数字化数据出发；数字化所用的出版方 PDF 不随仓库分发，
  DOI 写在 `fig5/bivo4_data/README.md`。
- FIG. S4 每次都以 `KINSTEP_LANG=en` 真跑四条命令，原始输出存在 `figS4/raw/`。
- CatMAP 对照（`tables/tableIII_catmap/`）读 CatMAP 导出的求解结果，不需要装 CatMAP。

---

## 四、存档清单

```
LICENSE                  GPLv3 全文
README.md                安装与使用说明
EXAMPLES.md              六个案例逐个讲解（数字都来自可跑的脚本）
ATTRIBUTION.md           借鉴了什么、必须引用谁
RELEASE_NOTES.md         本文件
pyproject.toml           GPL-3.0-or-later；必需依赖是 numpy、scipy、mpmath
MANIFEST.in              ★ prune 真值 —— 把第二节说的东西排除在分发之外
run_all_tests.sh         回归测试集
kinstep/                 包本体 18 个模块 ≈ 6900 行
tests/                   14 套数值回归 ≈ 2200 行；_root.py / refdata.py 负责路径可移植
examples/                6 个可直接跑的案例（ex1…ex6）
notes/DEVLOG.md          逐条的坑：现象 → 根因 → 修复 → 防复发
paper/jcp/                JCP 稿的复现包（第三节）
  _common.py             各入口脚本共用的常数与路径
  fig1/ … fig5/          正文每张图一个目录
  figS1/ … figS4/        SI 每张图一个目录
  tables/                tableS6a/、tableS12_S13/、tableIII_catmap/
```

> ★ **全部路径都是 ASCII**（2026-10-23 改）。
> 之前目录与文件名用中文（`论文/ 测试/ 案例/ 记录/`、`正文.md`、`脚本_出图.py` 等），
> 对本地开发没问题，但公开的代码存档要被全球下载解压，**ZIP 不带 UTF-8 标志时文件名会乱码**。
> 文件**内容**仍是中文注释，那不受影响——出问题的只有文件名编码。

`paper/jcp/` 里收的是**脚本和它们产出的可作图数据**（`*.csv`、`*.dat`、`*.npz`、`*.json`、日志）；
手稿、SI 正文和排好的图不放进仓库，直接投期刊。

**不在存档里**：`refdata_local/`（第二节）、`paper/jcp/fig5/bivo4_data/` 所依据的出版方 PDF、
`notes/`、`__pycache__`。

> `kinstep.egg-info/PKG-INFO` 与 `SOURCES.txt` 会出现在 sdist 里——那是 setuptools
> 自己每次重新生成并强制打包的元数据，`MANIFEST.in` 的 `prune` 管不到，也无害。

打包与自检：

```bash
python -m build --sdist
A=dist/kinstep-*.tar.gz
tar tzf $A | grep -cE "refdata_local|/catmap/|data1\.mat|\.docx"   # 禁入项，必须是 0
tar tzf $A | grep -c 'tests/catkinas_refdata.npz'       # 存档的参考数组，必须是 1
tar tzf $A | grep -cP '[^\x00-\x7F]'                    # 非 ASCII 文件名，必须是 0
tar tzf $A | grep -c 'paper/jcp/figS4/raw/d.txt'       # 复现包随包，必须是 1
```

> ⚠ 三条都要**看计数**。`tar` 找不到归档时也会打印 0，
> 那是失败不是通过 —— 先确认 `$A` 真的存在。

---

## 五、可移植性（2026-10-23 修）

发布前发现并修掉的两处"只有作者机器能跑"：

1. 14 个测试脚本都写死了 `sys.path.insert(0, "/home/<dev>/...")`
   → 改为 `import _root`，由 `tests/_root.py` 从 `__file__` 推包根。
2. 6 个测试与出图脚本写死了 CATKINAS 的绝对路径
   → 改为 `refdata.catkinas(...)` / `catkinas_mat(...)`，走 `KINSTEP_CATKINAS_DIR`，
   缺失时跳过或退回存档数值。

同时修掉回归脚本里 `if ! cmd; then … exit=$?` 的老毛病——`!` 会把 `$?` 翻成 0，
失败信息里永远印 `exit=0`。
