"""T1 screen (PROTOCOL A1): match JPL close approaches against GCAT heliocentric departures.

Usage: python -m hh.t1_screen [--shifts 2000] [--seed 20261205]
Writes results/t1_matches.csv, results/t1_candidates.csv and results/t1_null.json.
"""
import argparse, csv, json, re
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CAD = ROOT / "data/raw/cad_1957_2026_d0.05_vinf5.json"
HCO = ROOT / "data/raw/hcocat_raw.txt"
JD_UNIX = 2440587.5

MON = {m: i + 1 for i, m in enumerate("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split())}


def gcat_day(s):
    """'1959 Jan  2' or '1959 Jan 10 0900?' -> JD at 0h UTC of that day; None if no full day."""
    m = re.match(r"\s*(\d{4})\s+([A-Z][a-z]{2})\s+(\d{1,2})\b", s or "")
    if not m or m.group(2) not in MON:
        return None
    d = datetime(int(m.group(1)), MON[m.group(2)], int(m.group(3)), tzinfo=timezone.utc)   # UTC, not local time
    return d.timestamp() / 86400.0 + JD_UNIX


def tsigma_days(s):
    """CAD t_sigma_f: 'HH:MM', 'D_HH:MM', or '> 10 days' style -> days (float)."""
    s = (s or "").strip()
    if not s:
        return 0.0
    if s.startswith("<"):          # '< 00:01' = below one minute: use the bound
        s = s[1:].strip()
    if s.startswith(">"):
        n = re.findall(r"[\d.]+", s)
        return float(n[0]) if n else 1e9
    m = re.match(r"(?:(\d+)_)?(\d+):(\d+)$", s)
    if not m:
        raise ValueError(f"unparsed t_sigma_f {s!r}")
    return int(m.group(1) or 0) + int(m.group(2)) / 24 + int(m.group(3)) / 1440


def load_departures():
    """One departure epoch per object (PROTOCOL A1): the earliest day-parseable SDate over the object's rows
    (start of its heliocentric phase); only if no row has one, the earliest LDate."""
    lines = HCO.read_text().splitlines()
    hdr = lines[0].lstrip("#").split("\t")
    rows = {}
    for ln in lines:
        if not ln or ln.startswith("#"):
            continue
        r = dict(zip(hdr, [c.strip() for c in ln.split("\t")]))
        rows.setdefault(r["JCAT"], []).append(r)
    out = []
    for key, rs in rows.items():
        sd = [(gcat_day(r.get("SDate")), r) for r in rs if gcat_day(r.get("SDate")) is not None]
        if sd:
            jd, r = min(sd, key=lambda x: x[0]); src = "SDate"
        else:
            ld = [(gcat_day(r.get("LDate")), r) for r in rs if gcat_day(r.get("LDate")) is not None]
            if not ld:
                continue
            jd, r = min(ld, key=lambda x: x[0]); src = "LDate"
        out.append({"jd": jd, "jcat": key, "piece": r["Piece"], "type": r["Type"], "name": r["Name"],
                    "ldate": r["LDate"], "sdate": r["SDate"], "drymass": r["DryMass"], "dep_from": src})
    return sorted(out, key=lambda d: d["jd"])


def load_approaches():
    d = json.loads(CAD.read_text())
    F = d["fields"]
    out = []
    for row in d["data"]:
        r = dict(zip(F, row))
        out.append({"des": r["des"], "fullname": (r.get("fullname") or "").strip(), "jd": float(r["jd"]),
                    "cd": r["cd"], "dist": float(r["dist"]), "dist_min": float(r["dist_min"]),
                    "v_inf": float(r["v_inf"]), "tsig": tsigma_days(r["t_sigma_f"]), "h": r["h"]})
    return out


def match(apps, dep_jd, dmin_max=0.003, base_w=5.0, cap=60.0):
    """Return list of (approach index, departure index) pairs."""
    pairs = []
    for i, a in enumerate(apps):
        if a["dist_min"] > dmin_max:
            continue
        w = min(base_w + a["tsig"], cap)
        lo = np.searchsorted(dep_jd, a["jd"] - w, side="left")
        hi = np.searchsorted(dep_jd, a["jd"] + w, side="right")   # both edges inclusive (A1)
        pairs += [(i, j) for j in range(lo, hi)]
    return pairs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shifts", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=20261205)
    x = ap.parse_args()
    deps = load_departures()
    dep_jd = np.array([d["jd"] for d in deps])
    apps = load_approaches()
    real = match(apps, dep_jd)
    objs = sorted({apps[i]["des"] for i, _ in real})

    rng = np.random.default_rng(x.seed)
    counts, hit = [], {o: 0 for o in objs}
    for _ in range(x.shifts):
        off = rng.uniform(30, 335) * rng.choice([-1, 1])
        p = match(apps, np.sort(dep_jd + off))
        o = {apps[i]["des"] for i, _ in p}
        counts.append(len(o))
        for k in o & set(hit):
            hit[k] += 1
    counts = np.array(counts)

    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    with open(out / "t1_matches.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["des", "fullname", "ca_date", "dist_au", "dist_min_au", "v_inf_kms", "tsig_days", "H",
                    "dep_jcat", "dep_piece", "dep_type", "dep_name", "dep_ldate", "dep_sdate", "dt_days",
                    "chance_rate"])
        for i, j in sorted(real, key=lambda p: apps[p[0]]["jd"]):
            a, d = apps[i], deps[j]
            w.writerow([a["des"], a["fullname"], a["cd"], a["dist"], a["dist_min"], a["v_inf"], round(a["tsig"], 3),
                        a["h"], d["jcat"], d["piece"], d["type"], d["name"], d["ldate"], d["sdate"],
                        round(a["jd"] - d["jd"], 2), hit[a["des"]] / x.shifts])
    cands = [o for o in objs if hit[o] / x.shifts < 0.05]
    with open(out / "t1_candidates.csv", "w") as f:
        f.write("des,chance_rate\n" + "".join(f"{o},{hit[o]/x.shifts}\n" for o in cands))
    res = {"n_departures": len(deps), "n_approaches": len(apps),
           "n_departure_like": sum(a["dist_min"] <= 0.003 for a in apps),
           "matched_objects": len(objs), "null_mean": float(counts.mean()), "null_sd": float(counts.std()),
           "p_population": float((counts >= len(objs)).mean()), "candidates_under_5pct": cands,
           "shifts": x.shifts, "seed": x.seed}
    (out / "t1_null.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
