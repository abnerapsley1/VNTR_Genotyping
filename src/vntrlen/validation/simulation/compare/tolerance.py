"""Phase 1b: how exact must a per-repeat correction be?  Start from HG00514's REAL signals and multiply the
depth-in-repeat and in-repeat read signals of every repeat by a random factor exp(e), e ~ Normal(0, sd), drawn
independently per repeat (and per signal family), then let vntrlen's shipped models call.  The score as a
function of sd shows how large a leftover repeat-by-repeat error vntrlen can bear.  The depth beside the repeat
is left unchanged (a regional error largely cancels in vntrlen's ratio signals).

    python tolerance.py          (vntrlen env python)
-> work/simulation/compare/vntrlen/tol_<sd>/full/HG00514.tsv  (score with score_corrected.py --tolerance)
"""
from __future__ import annotations

import numpy as np
import polars as pl

import correct as cr

SDS = [0.03, 0.05, 0.1, 0.2, 0.3]


def main() -> None:
    ms = [s for s in cr.store.all_sets() if s.source == "shipped"][0]
    real = pl.read_parquet(cr.WORK / "features" / "real" / f"{cr.SID}.{ms.name}.features.parquet").sort("locus_id")
    depth = float(real["nuis_depth_median"].drop_nulls().median())
    rng = np.random.default_rng(11)
    n = real.height
    for sd in SDS:
        ed, ei = rng.normal(0, sd, n), rng.normal(0, sd, n)
        fac = pl.DataFrame({"locus_id": real["locus_id"], "depth20": np.exp(ed), "depth0": np.exp(ed),
                            "inrepeat": np.exp(ei), "anchored": np.exp(ei), "partial": np.exp(ei),
                            "spanning": np.ones(n), "flank20": np.ones(n)})
        cr.write(f"tol_{sd}", cr.scaled(real, fac), ms, depth)


if __name__ == "__main__":
    main()
