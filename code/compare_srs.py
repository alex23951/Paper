"""Effect of the 27 Oct shortest-RS amendment: unmodified 0.3.0 against 0.3.0 + srs_fix.patch.

Checks that only the shortest-RS fields differ between the two runs, lists the records whose
shortest RS changed, and gives the Berruezo shortest RS >= 121 ms rate by group under each.

Usage: python3 -I -B compare_srs.py OLD_JSON NEW_JSON OUT_PREFIX
"""
from __future__ import annotations

import csv
import json
import math
import os
import sys

here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "vendor"))
import summarise_zheng as su  # noqa: E402

SRS_FIELDS = {"srs_ms", "srs_lead", "srs_index"}
CRIT = "berruezo_srs_ge_121"
GROUPS = {
    "Endocardial": ("RVOT endocardium", "AMC"),
    "RVOT endocardium": ("RVOT endocardium",),
    "AMC": ("AMC",),
    "Pulmonary cusps": ("Pulmonary cusps",),
    "Aortic cusps": ("Aortic cusps",),
    "All non-summit": ("RVOT endocardium", "AMC", "Pulmonary cusps", "Aortic cusps"),
    "LV summit": ("LV summit",),
}


def same(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return a == b


def main():
    old_json, new_json, prefix = sys.argv[1:4]
    old, new = json.load(open(old_json)), json.load(open(new_json))
    assert old.keys() == new.keys()
    # Everything outside the shortest-RS fields must be identical.
    other = []
    for k in old:
        a, b = old[k], new[k]
        for f in set(a) | set(b):
            if f in ("measures", "criteria"):
                continue
            if not same(a.get(f), b.get(f)):
                other.append((k, f))
        for f in set(a.get("measures") or {}) | set(b.get("measures") or {}):
            if f not in SRS_FIELDS and not same(a["measures"].get(f), b["measures"].get(f)):
                other.append((k, "measures." + f))
        for f in set(a.get("criteria") or {}) | set(b.get("criteria") or {}):
            if f != CRIT and not same(a["criteria"].get(f), b["criteria"].get(f)):
                other.append((k, "criteria." + f))
    assert not other, other[:20]

    ids = sorted(k for k in old if not su.qc(old[k]))
    assert ids == sorted(k for k in new if not su.qc(new[k]))
    changed = []
    for k in sorted(old):
        mo, mn = old[k].get("measures") or {}, new[k].get("measures") or {}
        if not same(mo.get("srs_ms"), mn.get("srs_ms")) or mo.get("srs_lead") != mn.get("srs_lead"):
            changed.append({"id": k, "qc_pass": k in ids, "group": su.group_of(old[k]["label"]),
                            "sublocation": old[k]["label"].get("Sublocation") or "",
                            "srs_ms_0.3.0": mo.get("srs_ms"), "srs_lead_0.3.0": mo.get("srs_lead"),
                            "srs_ms_fixed": mn.get("srs_ms"), "srs_lead_fixed": mn.get("srs_lead"),
                            "call_0.3.0": old[k]["criteria"][CRIT], "call_fixed": new[k]["criteria"][CRIT]})
    rates = []
    for g, members in GROUPS.items():
        m = [k for k in ids if su.group_of(old[k]["label"]) in members]
        row = {"group": g}
        for tag, res in (("0.3.0", old), ("fixed", new)):
            calls = [res[k]["criteria"][CRIT] for k in m]
            n = sum(c is not None for c in calls)
            kk = sum(c is True for c in calls)
            lo, hi = su.wilson(kk, n)
            row.update({f"k_{tag}": kk, f"n_{tag}": n, f"pct_{tag}": round(100 * kk / n, 1) if n else math.nan,
                        f"lo_{tag}": round(100 * lo, 1), f"hi_{tag}": round(100 * hi, 1)})
        rates.append(row)
    for name, rows in (("changed_records", changed), ("srs_rates", rates)):
        with open(f"{prefix}_{name}.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ["id"])
            w.writeheader()
            w.writerows(rows)
    print(f"{len(changed)} records changed ({sum(r['qc_pass'] for r in changed)} pass QC); "
          f"no other field differs across {len(old)} records")


if __name__ == "__main__":
    main()
