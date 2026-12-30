#!/usr/bin/env python3
"""Extract an airport's arrival (STAR) and approach paths from the FAA CIFP (ARINC 424 v18).

Writes data/<airport>_procedures.json: a list of paths, each a list of fixes
[{fix, lat, lon, pt, alt_ft}] in flying order. Paths are chained the way a
plane would fly them:
  STAR:     enroute transition -> common route -> runway transition
  APPROACH: approach transition -> final approach, cut at the runway
            (the missed-approach legs after the runway are dropped)
Legs with no fix (headings, holds, course-to-altitude) are skipped.

Usage:
  python adsb/cifp_extract.py /mnt/c/Users/tyhec/Downloads/cifp/FAACIFP18 --airport KIND
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def latlon(s):
    """'N39541245W086304438' -> (39.903458, -86.512328)."""
    if len(s) < 19 or s[0] not in "NS" or s[9] not in "EW":
        return None
    lat = int(s[1:3]) + int(s[3:5]) / 60 + int(s[5:9]) / 360000
    lon = int(s[10:13]) + int(s[13:15]) / 60 + int(s[15:19]) / 360000
    return (lat if s[0] == "N" else -lat, lon if s[9] == "E" else -lon)


def col(line, a, b):
    """1-indexed inclusive columns, as in the ARINC 424 spec."""
    return line[a - 1:b]


def load_fixes(lines, airport):
    fixes = {}
    for ln in lines:
        if ln.startswith("SUSAEA"):                       # enroute waypoint
            p = latlon(col(ln, 33, 51))
            if p:
                fixes.setdefault(col(ln, 14, 18).strip(), p)
        elif ln.startswith("SUSAD"):                      # VHF navaid (VOR / DME)
            p = latlon(col(ln, 33, 51)) or latlon(col(ln, 56, 74))
            if p:
                fixes.setdefault(col(ln, 14, 17).strip(), p)
        elif ln.startswith(f"SUSAP {airport}") and col(ln, 13, 13) in "CG":
            p = latlon(col(ln, 33, 51))                   # terminal waypoint / runway
            if p:
                fixes[col(ln, 14, 18).strip()] = p        # terminal wins over enroute
    return fixes


def load_legs(lines, airport, fixes):
    """{(kind, proc): {(route_type, transition): [leg, ...]}}"""
    procs = defaultdict(lambda: defaultdict(list))
    for ln in lines:
        if not ln.startswith(f"SUSAP {airport}"):
            continue
        sub = col(ln, 13, 13)
        if sub not in "EF":
            continue
        kind = "STAR" if sub == "E" else "APPROACH"
        proc = col(ln, 14, 19).strip()
        rtype = col(ln, 20, 20)
        trans = col(ln, 21, 25).strip()
        fix = col(ln, 30, 34).strip()
        fsect = col(ln, 37, 38)
        pt = col(ln, 48, 49).strip()
        alt = col(ln, 85, 89).strip()
        procs[(kind, proc)][(rtype, trans)].append({
            "seq": int(col(ln, 27, 29)),
            "fix": fix, "fsect": fsect, "pt": pt,
            "alt": alt,
        })
    out = {}
    for key, routes in procs.items():
        cleaned = {}
        for rk, legs in routes.items():
            legs.sort(key=lambda l: l["seq"])
            pts = []
            for l in legs:
                if not l["fix"] or l["fix"] not in fixes or l["pt"] in ("HA", "HF", "HM"):
                    continue
                lat, lon = fixes[l["fix"]]
                alt_ft = None
                if l["alt"].isdigit():
                    alt_ft = int(l["alt"])
                elif l["alt"].startswith("FL") and l["alt"][2:].isdigit():
                    alt_ft = int(l["alt"][2:]) * 100
                pts.append({"fix": l["fix"], "lat": lat, "lon": lon, "pt": l["pt"], "alt_ft": alt_ft})
                if l["fsect"] == "PG":                    # reached the runway: stop
                    break
            dedup = [p for i, p in enumerate(pts) if i == 0 or p["fix"] != pts[i - 1]["fix"]]
            if dedup:
                cleaned[rk] = dedup
        out[key] = cleaned
    return out


def join(a, b):
    """Concatenate two fix lists that share an end/start fix."""
    if not a:
        return list(b)
    if not b:
        return list(a)
    if a[-1]["fix"] == b[0]["fix"]:
        return a + b[1:]
    return None


def chain(kind, routes):
    """Build every flyable path through one procedure."""
    if kind == "STAR":
        enroute = [v for (rt, t), v in routes.items() if rt in "14" and t]
        common = [v for (rt, t), v in routes.items() if rt in "25"] or [[]]
        runway = [v for (rt, t), v in routes.items() if rt in "36" and t]
    else:
        enroute = [v for (rt, t), v in routes.items() if rt == "A"] + [[]]  # [] = vectored straight to final
        common = [[]]
        runway = [v for (rt, t), v in routes.items() if rt != "A"]
    enroute = enroute or [[]]
    runway = runway or [[]]
    paths = []
    for e in enroute:
        for c in common:
            ec = join(e, c)
            if ec is None:
                continue
            for r in runway:
                p = join(ec, r)
                if p is not None and len(p) >= 2:
                    paths.append(p)
    return paths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cifp")
    ap.add_argument("--airport", default="KIND")
    a = ap.parse_args()
    lines = Path(a.cifp).read_text(errors="replace").splitlines()
    fixes = load_fixes(lines, a.airport)
    procs = load_legs(lines, a.airport, fixes)

    paths = []
    for (kind, proc), routes in sorted(procs.items()):
        for p in chain(kind, routes):
            paths.append({"kind": kind, "proc": proc,
                          "name": f"{proc} {p[0]['fix']}->{p[-1]['fix']}", "fixes": p})
    # STAR ending where an approach begins -> one continuous arrival path
    approaches = [p for p in paths if p["kind"] == "APPROACH"]
    for star in [p for p in paths if p["kind"] == "STAR"]:
        for appr in approaches:
            j = join(star["fixes"], appr["fixes"])
            if j is not None:
                paths.append({"kind": "STAR+APPROACH", "proc": f"{star['proc']}+{appr['proc']}",
                              "name": f"{star['proc']}+{appr['proc']} {j[0]['fix']}->{j[-1]['fix']}",
                              "fixes": j})
    # deduplicate identical fix sequences
    seen, uniq = set(), []
    for p in paths:
        k = tuple(f["fix"] for f in p["fixes"])
        if k not in seen:
            seen.add(k)
            uniq.append(p)

    out = ROOT / "data" / f"{a.airport.lower()}_procedures.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(uniq, indent=1))
    kinds = defaultdict(int)
    for p in uniq:
        kinds[p["kind"]] += 1
    print(f"{a.airport}: {len(fixes)} fixes known, " +
          ", ".join(f"{n} {k} paths" for k, n in sorted(kinds.items())) + f" -> {out}")


if __name__ == "__main__":
    main()
