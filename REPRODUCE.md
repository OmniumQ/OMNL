# Reproduction / Tekrar üretim

Python 3, NumPy, SciPy, pandas. Use a working copy; original scripts write CSVs in their directories. Timings are historical and environment-specific. No experiment was rerun during packaging.

```sh
python -m pip install -r requirements.txt
cd experiments/OMNL_R01
OPENBLAS_NUM_THREADS=1 python compare.py
```

Other commands (run in the named original directory):

| Directory | Commands |
|---|---|
| OMNL_UCM_KARSILASTIRMA | `python benchmark.py`; `python equal_target.py` |
| OMNL_DENEY3_R01 | `python run.py`; `python stress.py` |
| OMNL_DENEY3_R02 | `python check.py` (uses sibling R01) |
| OMNL_DENEY1_R01 | From repo root: `OPENBLAS_NUM_THREADS=1 python tools/reproduce_d1_r01_local.py --output /path/to/new/working-dir` |
| OMNL_DENEY1_R02 | `python run.py`; `python scaled.py`; `python integrated.py`; `python gaussian.py` |
| related_ucm/ONL_UCM_LITERATUR_KARSILASTIRMA | `python check.py`; `python dynamics.py`; `python scale.py` |
| related_ucm/ONL_UCM_BIRLESIK_R01 | `python run.py`; `python certificate.py` |

The original D1 R01 scripts refer to an absolute historical archive path. The separate wrapper uses the included byte-identical `source_*` copies, removes only the archive-extraction preamble in a new working directory, and preserves the original code and archive outputs. Wrapper syntax was checked, not executed. Use BLAS threads=1 for consistency. See each original README for tolerances, inputs, dependencies and known limitations. No execution environment lockfile was recorded; exact timing reproducibility is not guaranteed.
