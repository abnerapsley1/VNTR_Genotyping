"""Quick one-person comparison of vntrlen runs (tuning attempts): improvement over guessing per spread group,
plus each run's mismatch score.   python quick_score.py HG00514 real standard dropout ...   (vntr_analysis env)
"""
import json
import sys

import polars as pl

import score_sim as s

sid, runs = sys.argv[1], sys.argv[2:]
rows = []
for n in runs:
    vn = s.vn_full(n, [sid])
    r = s.score(vn, None, None, [sid], n, "gt", None).filter(pl.col("tool") == "vntrlen", pl.col("scope") == "own")
    info = s.WORK / "vntrlen" / n / "full" / f"{sid}.run_info.json"
    sc = json.loads(info.read_text())["sample_conditions"][sid]["self_calibration"]["score"] if info.exists() else None
    rows.append(r.select("spread", "improvement").with_columns(run=pl.lit(n), mismatch_score=pl.lit(sc)))
t = pl.concat(rows).pivot(on="spread", index=["run", "mismatch_score"], values="improvement")
with pl.Config(tbl_rows=40, tbl_cols=12, float_precision=3, tbl_width_chars=200):
    print(t)
