"""Phase 3, section 5 part B: fragment length as a natural experiment.  Element AVITI standard-insert vs long-insert
libraries of the same person (GIAB 2024; same lab and machine), both original alignments (GIAB v3 no-alt, BWA),
thinned to the same measured depth (plan section 5 "Phase 3 run").

    python phase3_element.py ES2:EL2 ES5:EL5        (fetches one file at a time; runs in the shared slot)
"""
from __future__ import annotations

import json
import sys

import phase3 as p3

VD = p3.VARW / "fragment_length" / "phase3" / "vntrlen"


def depth(tag: str) -> float:
    sc = list(json.loads((VD / f"{tag}.run_info.json").read_text())["sample_conditions"].values())[0]
    return float(sc["profile"]["depth"])


def main() -> None:
    p3.ensure_models()
    for pair in sys.argv[1:]:
        s, l = pair.split(":")
        person = p3.SOURCES[s][0]
        for src in (s, l):
            p3.fetch(src)
        p3.run_vntrlen("fragment_length", f"{s}.f40", p3.orig_path(s), person, 0.4, 1, 4)
        p3.run_vntrlen("fragment_length", f"{l}.full", p3.orig_path(l), person, 1.0, 1, 4)
        ds, dl = depth(f"{s}.f40") / 0.4, depth(f"{l}.full")
        target = min(30.0, 0.95 * dl, ds)
        fs, fl = round(target / ds, 4), round(min(1.0, target / dl), 4)
        (VD.parent / f"element_{s}_{l}.json").write_text(json.dumps(dict(std_depth_full=ds, long_depth_full=dl,
                                                                          target=target, std_share=fs, long_share=fl)))
        p3.run_vntrlen("fragment_length", f"{s}.eq", p3.orig_path(s), person, fs, 1, 4)
        p3.run_vntrlen("fragment_length", f"{s}.eq_s2", p3.orig_path(s), person, fs, 2, 4)
        p3.run_vntrlen("fragment_length", f"{l}.eq", p3.orig_path(l), person, fl, 1, 4)


if __name__ == "__main__":
    main()
