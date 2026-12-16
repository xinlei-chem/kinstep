# KinSTEP deposit notes

> This file answers the three questions a referee or reader will ask: **what is in the deposit**,
> **how third-party material is handled**, and **how far the archive runs once downloaded**.
> Created 2026-10-23. A Chinese version is kept as `RELEASE_NOTES.zh-CN.md`; when the distribution
> policy changes, this file and `ATTRIBUTION.md` are changed together.

---

## 1. Licence

| object | licence |
|---|---|
| KinSTEP itself (`kinstep/`, `tests/`, `examples/`, `run_all_tests.sh`, documentation) | **GPL-3.0-or-later**; the full text is in `LICENSE`, the unmodified GNU original |

`pyproject.toml` declares `license = "GPL-3.0-or-later"` and `license-files = ["LICENSE"]`, and
every source file under `kinstep/` carries the GPL notice in its header.

---

## 2. Third-party material: what the deposit does **not** contain, and why

This was the only judgement call that had to be made before release.

### 2.1 CATKINAS example data — not redistributed

CATKINAS (Chen, Wang and Hu, East China University of Science and Technology) is a **closed-source
distribution** (MATLAB pcode, `.p`), obtained from `catkinas.com/downloads/`. Section 2.2 of its
manual grants **use subject to citation in publications**, and **grants no redistribution right**.

Its example outputs `Examples/result_curve/data1.mat` and `Examples/result_map/data1.mat` are
therefore **not shipped with this deposit**.

What *is* shipped is `tests/catkinas_refdata.npz` (0.2 MB): the reference **arrays that this
suite compares against**, extracted from those two files — fourteen of the twenty-three variables
of the first and seven of the twenty-three of the second — by `tests/make_catkinas_refdata.py`.
The distinction is the one drawn above and in the paper: publishing the values one has compared
against is normal scientific practice, and is a different act from redistributing the software or
its example files. The practical consequence is that **every assertion and every figure in this
deposit runs on a clean download**, which was not true before: six suites and Fig. 2 used to be
skipped. When the original distribution is present the tests read it instead, and one assertion
compares the two element by element, so the archived copy cannot drift away from its source
unnoticed.

> Verifiability is unaffected: every comparison value reported digit by digit in the paper is
> archived in the reproduction package `paper/jcp/` (`paper/jcp/fig2/fig2_data.npz` holds the 401-point
> CATKINAS reference rates and coverages; `paper/jcp/fig3/fig3c_drc.dat` and
> `paper/jcp/figS1/figS1b_dps.dat` likewise). Publishing
> the reference values one has compared against is normal and necessary in a scientific paper, and
> is a different matter from redistributing the software.

To re-run those suites, obtain CATKINAS and then

```bash
export KINSTEP_CATKINAS_DIR=/path/to/CATKINAS     # the level that contains Examples/
./run_all_tests.sh
```

### 2.2 The upstream CatMAP clone — not shipped, but not for licence reasons

A full shallow clone of CatMAP (**GPLv3**, SUNCAT), 9.3 MB, exists in the development tree. GPLv3
permits redistribution, so it could legally be included; it is left out for two other reasons.

1. **It is useless for the regression suite.** Not one byte of the reference values comes from
   CatMAP: its repository contains reference output for two coverage points only, with no TOF, rate
   or DRC data. CatMAP is a **functional comparison**, not a source of reference values.
2. **Including it would invite the misreading** that KinSTEP is derived from CatMAP. In fact no code
   was copied and `catmap` is never imported — and without an import there is no derived work in the
   sense of the GPL.

Section 3 of `ATTRIBUTION.md` states the functional overlap with CatMAP honestly, along with the
differences that justify the project.

### 2.3 The Koper CO-stripping reference implementation — not shipped

The reference for suite T5 is the model of Koper et al. 1998 (reference [29],
doi:10.1063/1.477230) and the public Jupyter notebook implementation by J. W. Ager. T5 **reads no
external file**: the model is re-implemented from the paper and each reference value is written in
the script with its source. T5 is therefore self-contained.

### 2.4 NIST thermochemical data

Shomate coefficients are taken from the **primary entries of the NIST Chemistry WebBook (SRD 69)**
and annotated one by one; nothing is transcribed from a secondary handbook. Section 2 of
`ATTRIBUTION.md` records this self-correction.

---

## 3. How far the archive runs

```bash
pip install -e .                 # required: numpy, scipy and mpmath (arbitrary precision)
pip install -e ".[all]"          # plus matplotlib (plotting)
./run_all_tests.sh
```

The suite contains **76 assertions**, and **all of them run on a clean download** — the tier that
used to require third-party software is gone, because the reference *values* it compares against are
now archived with the deposit (section 2.1). One assertion exports a figure and needs the optional
`matplotlib` extra; without it, that assertion is reported as *skipped* with the reason, never as
failed.

> Skipping is not silent: the summary line prints the number skipped, and each skipped assertion
> prints why. Setting `KINSTEP_CATKINAS_DIR` makes the comparisons read the original distribution
> instead of the archived arrays, and adds one assertion's worth of element-by-element checking
> that the two agree.

**Measured configurations** (the second by installing a freshly built package into an empty virtual
environment):

| configuration | result |
|---|---|
| optional extras installed | **76 passed / 0 failed / 0 skipped** |
| required dependencies only | **75 passed / 0 failed / 1 skipped** (the figure export) |

**Reproduction package.** `paper/jcp/` holds, for every figure and computed table of the JCP
manuscript, the script that produces it and the data it produced. Each directory is named after the
figure or table (`fig2/`, `figS3/`, `tables/tableS6a/`, …) and has one entry script; every script
writes next to itself and runs from any working directory.

- FIG. 1 is a workflow diagram with no computed data; `fig1/` keeps the editable slide and its scene.
- FIG. 2 and TABLE S6a recompute against the CATKINAS reference arrays archived in
  `tests/catkinas_refdata.npz`, so they run on a clean download.
- FIG. 5 starts from the digitized literature data in `fig5/bivo4_data/`; the publisher PDFs they
  were digitized from are not redistributed, and `fig5/bivo4_data/README.md` gives their DOIs.
- FIG. S4 re-executes the four commands with `KINSTEP_LANG=en` and keeps their raw output in
  `figS4/raw/`.
- The CatMAP comparison (`tables/tableIII_catmap/`) reads the solution exported from CatMAP; CatMAP
  itself is not needed.

---

## 4. Contents of the deposit

```
LICENSE                  full GPLv3 text
README.md                installation and usage (English; README.zh-CN.md is the Chinese version)
EXAMPLES.md              the six examples, one by one, with numbers from runnable scripts
ATTRIBUTION.md           what is borrowed and whom to cite
RELEASE_NOTES.md         this file
CITATION.cff             how to cite the software
pyproject.toml           GPL-3.0-or-later; required dependencies are numpy, scipy and mpmath
MANIFEST.in              prune refdata_local — keeps the material of section 2 out of the distribution
run_all_tests.sh         the regression suite
kinstep/                 the package, 18 modules, about 6900 lines
tests/                   14 numerical suites, about 2200 lines; _root.py and refdata.py make paths portable
examples/                six runnable examples (ex1 … ex6)
paper/jcp/                the reproduction package of the JCP manuscript (section 3)
  _common.py             constants and paths shared by the entry scripts
  fig1/ … fig5/          one directory per figure of the manuscript
  figS1/ … figS4/        one directory per figure of the Supplementary Information
  tables/                tableS6a/, tableS12_S13/, tableIII_catmap/
```

> **Every path is ASCII** (changed 2026-10-23). The directories and files previously had Chinese
> names, which is fine for local development, but a public code deposit is downloaded and unpacked
> worldwide, and **a ZIP without the UTF-8 flag mangles such names**. File *contents* still contain
> Chinese comments, which is unaffected — only filename encoding was at issue.

`paper/jcp/` carries the **scripts and the plottable data they produce** (`*.csv`, `*.dat`, `*.npz`,
`*.json`, logs). The manuscript, the text of the Supplementary Information and the typeset figures
are not kept in the repository; they go to the journal.

**Not in the deposit:** the third-party reference data of section 2, the publisher PDFs behind
`paper/jcp/fig5/bivo4_data/`, `notes/` (an internal development log in Chinese),
`notes/FAILED_*.log` and `__pycache__`.

> `kinstep.egg-info/PKG-INFO` and `SOURCES.txt` do appear in the source distribution: setuptools
> regenerates and includes that metadata itself, `prune` in `MANIFEST.in` does not reach it, and it
> is harmless.

Packaging and self-check:

```bash
python -m build --sdist
A=dist/kinstep-*.tar.gz
tar tzf $A | grep -cE "refdata_local|/catmap/|data1\.mat|\.docx"   # forbidden items; must be 0
tar tzf $A | grep -c 'tests/catkinas_refdata.npz'       # the archived reference arrays; must be 1
tar tzf $A | grep -cP '[^\x00-\x7F]'                    # non-ASCII filenames; must be 0
tar tzf $A | grep -c 'paper/jcp/figS4/raw/d.txt'       # the reproduction package is included; must be 1
```

> All three checks are read as **counts**. `tar` also prints 0 when it cannot find the archive at
> all, which is a failure rather than a pass — confirm that `$A` exists first.

---

## 5. Portability (fixed 2026-10-23)

Three ways in which the code would only have run on the author's machine were found and removed
before release.

1. All 14 test scripts contained a hard-coded `sys.path.insert(0, "<developer's absolute path>")`.
   They now `import _root`, and `tests/_root.py` derives the package root from `__file__`.
2. Six test and figure scripts contained the absolute path of the CATKINAS installation. They now
   go through `refdata.catkinas(...)` / `catkinas_mat(...)`, which read `KINSTEP_CATKINAS_DIR` and
   either skip or fall back to the archived values when it is unset.
3. Those two helpers originally kept the developer's own path as a fallback. That fallback has been
   removed: the deposit is public, a path containing someone's user name is of no use to anyone
   else, and it would turn "the data is missing" into "the path does not match".

A related defect was fixed in the regression driver: in `if ! cmd; then … exit=$?`, the `!` resets
`$?` to 0, so the failure message always printed `exit=0`.
