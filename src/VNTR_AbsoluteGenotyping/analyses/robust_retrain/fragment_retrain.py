"""Section 10a (plan doc src/vntrlen/docs/variable_decomposition_plan.md): experimental retrain with a
fragment-proof crossing-pair count.  Nothing here is shipped.

Arms (new model sets under <WORK>/home/models/52ec291b8f70/, own training caches under <WORK>/cache_fragment/):
  fragR0   retrain with every signal, no adjustment (same code and day as fragADJ: controls for the retrain itself)
  fragADJ  every person's crossing-pair count and middle-length shift put on the training reference's fragment
           scale (fragadj.py) -- the 212 training people (curves and stages 2-3) and the 26 interval-group people
           used for the interval calibration -- then the same retrain

    python fragment_retrain.py fragR0 fragADJ
"""
from __future__ import annotations

import sys

import common as c
import fragadj as fa
import retrain as R

WHAT = {"fragR0": "all signals, no fragment adjustment (retrain control for fragADJ)",
        "fragADJ": "crossing-pair count + shift put on the training fragment scale for every person (section 10a)"}


def arm(name: str):
    R.CACHE = c.WORK / "cache_fragment" / name
    R.CACHE.mkdir(parents=True, exist_ok=True)
    R._TBL = None
    fa.enable(False)
    if name == "fragADJ":
        R._TBL = fa.adjust_table(R.train_table())
        fa.enable(True)
    elif name != "fragR0":
        raise SystemExit(f"unknown arm {name}")
    d = R.build(name, [], info=dict(idea="fragment fix 10a", what=WHAT[name], fragment_adjusted=name == "fragADJ",
                                    margin_bp=fa.ft.C_MARGIN, l_cap_bp=fa.ft.L_CAP, reference="pooled T_* (10 people)"))
    fa.enable(False)
    return d


if __name__ == "__main__":
    for a in sys.argv[1:]:
        arm(a)
