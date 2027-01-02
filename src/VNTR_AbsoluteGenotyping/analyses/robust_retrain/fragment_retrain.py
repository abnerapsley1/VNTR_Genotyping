"""Section 10a (plan doc src/vntrlen/docs/variable_decomposition_plan.md): experimental retrain with a
fragment-proof crossing-pair count.  Nothing here is shipped.

Arms (new model sets under <WORK>/home/models/52ec291b8f70/, own training caches under <WORK>/cache_fragment/):
  fragR0   retrain with every signal, no adjustment (same code and day as fragADJ: controls for the retrain itself)
  fragADJ2 (main) as fragADJ with the factor cap R_MAX = 2 chosen on the design data (fragadj.py)
  fragADJ  every person's crossing-pair count and middle-length shift put on the training reference's fragment
           scale (fragadj.py) -- the 212 training people (curves and stages 2-3) and the 26 interval-group people
           used for the interval calibration -- then the same retrain

    python fragment_retrain.py fragR0 fragADJ fragADJ2
"""
from __future__ import annotations

import sys

import common as c
import fragadj as fa
import retrain as R

WHAT = {"fragR0": "all signals, no fragment adjustment (retrain control for fragADJ)",
        "fragADJ": "crossing-pair count + shift put on the training fragment scale for every person (section 10a); "
                   "factor cap R_MAX 4",
        "fragADJ2": "as fragADJ with factor cap R_MAX 2 (chosen on design data)"}
RMAX = {"fragADJ": 4.0, "fragADJ2": 2.0}


_fit_curves = R.fit_curves
R.fit_curves = lambda shortlist, jobs=14: _fit_curves(shortlist, jobs)   # machine is shared: 14 processes


def arm(name: str):
    R.CACHE = c.WORK / "cache_fragment" / name
    R.CACHE.mkdir(parents=True, exist_ok=True)
    R._TBL = None
    fa.enable(False)
    if name in RMAX:
        fa.R_MAX = RMAX[name]
        R._TBL = fa.adjust_table(R.train_table())
        fa.enable(True)
    elif name != "fragR0":
        raise SystemExit(f"unknown arm {name}")
    d = R.build(name, [], info=dict(idea="fragment fix 10a", what=WHAT[name], fragment_adjusted=name in RMAX, r_max=RMAX.get(name),
                                    margin_bp=fa.ft.C_MARGIN, l_cap_bp=fa.ft.L_CAP, reference="pooled T_* (10 people)"))
    fa.enable(False)
    return d


if __name__ == "__main__":
    for a in sys.argv[1:]:
        arm(a)
