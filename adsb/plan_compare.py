#!/usr/bin/env python3
"""'Follow the published plan' vs constant turn vs straight line, for arrivals.

For each arriving aircraft and start point:
  1. Find the published arrival/approach path (from cifp_extract.py) it is flying:
     within --max-dev metres of a path segment and pointing within --max-angle
     degrees of that segment's course.
  2. Predict --horizon seconds ahead by flying along that path at the current
     ground speed, rounding each corner with a standard fly-by turn
     (radius = gs^2 / (g * tan 25 deg)). The plane's current offset from the
     path is kept (the path shape is applied from where the plane actually is).
  3. Score it against the straight-line and constant-turn guesses on the same start.

Planes that match no path are being vectored by ATC; they are counted and scored
with the straight / constant-turn guesses only.

The key group is "turn coming, not turning yet": the plan says a turn starts in
the next 30 s but the plane's heading isn't changing yet. Only the plan can see
those turns coming.

Usage:
  python adsb/plan_compare.py data/states_20261230_0246Z.csv
  python adsb/plan_compare.py data/states_*.csv --max-dev 1000
"""
import argparse
import csv
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "adsb"))
from baseline import load, truth_at, predict_straight, miss, R  # noqa: E402

G = 9.80665
AIRPORTS = {"KIND": (39.7173, -86.2944)}


def wrap(d):
    return (d + 180.0) % 360.0 - 180.0


class Frame:
    """Flat east/north metres around the airport (fine within ~100 km)."""

    def __init__(self, lat0, lon0):
        self.lat0, self.lon0 = lat0, lon0
        self.k = math.cos(math.radians(lat0))

    def xy(self, lat, lon):
        return (R * self.k * math.radians(lon - self.lon0), R * math.radians(lat - self.lat0))

    def latlon(self, x, y):
        return (self.lat0 + math.degrees(y / R), self.lon0 + math.degrees(x / (R * self.k)))


def course(a, b):
    return math.degrees(math.atan2(b[0] - a[0], b[1] - a[1])) % 360.0


# ---------------------------------------------------------------- path geometry

def project(p, a, b):
    """Distance from p to segment ab and the fraction along it (unclamped)."""
    ax, ay = a
    dx, dy = b[0] - ax, b[1] - ay
    L2 = dx * dx + dy * dy
    if L2 == 0:
        return math.hypot(p[0] - ax, p[1] - ay), 0.0
    u = ((p[0] - ax) * dx + (p[1] - ay) * dy) / L2
    uc = max(0.0, min(1.0, u))
    return math.hypot(p[0] - (ax + uc * dx), p[1] - (ay + uc * dy)), u


def smooth(pts, r, n_arc=12):
    """Replace each corner with a fly-by arc of radius r."""
    if len(pts) < 3:
        return list(pts)
    out = [pts[0]]
    for i in range(1, len(pts) - 1):
        a, v, b = pts[i - 1], pts[i], pts[i + 1]
        c_in, c_out = course(a, v), course(v, b)
        dturn = wrap(c_out - c_in)
        if abs(dturn) < 1.0:
            out.append(v)
            continue
        L = r * math.tan(math.radians(abs(dturn)) / 2)
        L = min(L, 0.5 * math.dist(a, v), 0.5 * math.dist(v, b))
        rr = L / math.tan(math.radians(abs(dturn)) / 2)
        ti = math.radians(c_in)
        start = (v[0] - L * math.sin(ti), v[1] - L * math.cos(ti))
        # walk the arc as constant-rate heading change
        x, y, h = start[0], start[1], c_in
        out.append(start)
        arc_len = rr * math.radians(abs(dturn))
        step = arc_len / n_arc
        for _ in range(n_arc):
            h += dturn / n_arc
            x += step * math.sin(math.radians(h))
            y += step * math.cos(math.radians(h))
            out.append((x, y))
    out.append(pts[-1])
    return out


def walk(pts, start_idx, start_pt, dist):
    """Point `dist` metres along polyline pts, starting at start_pt on segment start_idx.
    Runs off the end along the last segment's direction."""
    cur = start_pt
    i = start_idx
    remaining = dist
    while i < len(pts) - 1:
        nxt = pts[i + 1]
        seg = math.dist(cur, nxt)
        if seg >= remaining:
            f = remaining / seg if seg else 0
            return (cur[0] + f * (nxt[0] - cur[0]), cur[1] + f * (nxt[1] - cur[1])), course(cur, nxt)
        remaining -= seg
        cur = nxt
        i += 1
    c = course(pts[-2], pts[-1])
    return (cur[0] + remaining * math.sin(math.radians(c)),
            cur[1] + remaining * math.cos(math.radians(c))), c


# ---------------------------------------------------------------- ADS-B side

def est_turn_rate(track, t0, lookback):
    win = [p for p in track if t0 - lookback <= p["t"] <= t0]
    if len(win) < 2 or win[-1]["t"] - win[0]["t"] < 0.4 * lookback:
        return None
    ts = [p["t"] - t0 for p in win]
    hs = [0.0]
    for a, b in zip(win, win[1:]):
        hs.append(hs[-1] + wrap(b["trk"] - a["trk"]))
    mt, mh = sum(ts) / len(ts), sum(hs) / len(hs)
    den = sum((x - mt) ** 2 for x in ts)
    if den == 0:
        return None
    return sum((x - mt) * (y - mh) for x, y in zip(ts, hs)) / den


def offset(p, de, dn, du):
    lat = p["lat"] + math.degrees(dn / R)
    lon = p["lon"] + math.degrees(de / (R * math.cos(math.radians(p["lat"]))))
    return lat, lon, p["alt"] + du


def predict_const_turn(p, w_dps, H):
    th, w = math.radians(p["trk"]), math.radians(w_dps)
    gs = p["gs"]
    if abs(w) < 1e-6:
        de, dn = gs * H * math.sin(th), gs * H * math.cos(th)
    else:
        de = (gs / w) * (math.cos(th) - math.cos(th + w * H))
        dn = (gs / w) * (math.sin(th + w * H) - math.sin(th))
    return offset(p, de, dn, p["vr"] * H)


# ---------------------------------------------------------------- matching + plan prediction

def match_path(paths_xy, pos, trk, max_dev, max_angle):
    """Best (path_index, segment_index, distance) the plane is flying, or None."""
    best = None
    for pi, pts in enumerate(paths_xy):
        for si in range(len(pts) - 1):
            a, b = pts[si], pts[si + 1]
            if math.dist(a, b) < 50:
                continue
            if abs(wrap(course(a, b) - trk)) > max_angle:
                continue
            d, u = project(pos, a, b)
            if d > max_dev or u < -0.05 or u > 1.05:
                continue
            if best is None or d < best[2]:
                best = (pi, si, d)
    return best


def predict_plan(p, pos, paths_xy, m, H, bank_deg):
    pi, si, _ = m
    pts = paths_xy[pi]
    a, b = pts[si], pts[si + 1]
    _, u = project(pos, a, b)
    u = max(0.0, min(1.0, u))
    on = (a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1]))
    r = p["gs"] ** 2 / (G * math.tan(math.radians(bank_deg)))
    sub = [on] + pts[si + 1:]
    sm = smooth(sub, r)
    end, crs_end = walk(sm, 0, sm[0], p["gs"] * H)
    de, dn = end[0] - on[0], end[1] - on[1]            # path shape, applied from the plane
    plan_turn = wrap(crs_end - course(a, b))
    return offset(p, de, dn, p["vr"] * H), plan_turn


# ---------------------------------------------------------------- main

def stats(xs):
    if not xs:
        return "      n/a"
    s = sorted(xs)
    return f"median={median(s):6.0f}  mean={sum(s) / len(s):6.0f}  p90={s[int(0.9 * (len(s) - 1))]:6.0f} m"


def report(title, rows, methods):
    print(f"\n{title}  (n={len(rows)})")
    if not rows:
        return
    for key, name in methods:
        xs = [r[f"{key}_horiz"] for r in rows if r.get(f"{key}_horiz") is not None]
        print(f"  {name:<15} {stats(xs)}")
    if any(r.get("plan_horiz") is not None for r in rows):
        pr = [r for r in rows if r.get("plan_horiz") is not None]
        for key, name in (("const_turn", "constant turn"), ("straight", "straight line")):
            beat = sum(r["plan_horiz"] < r[f"{key}_horiz"] for r in pr)
            print(f"  plan closer than {name:<14} in {beat}/{len(pr)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--airport", default="KIND")
    ap.add_argument("--procedures", default=None, help="default data/<airport>_procedures.json")
    ap.add_argument("--horizon", type=float, default=30.0)
    ap.add_argument("--spacing", type=float, default=30.0)
    ap.add_argument("--lookback", type=float, default=20.0)
    ap.add_argument("--radius-km", type=float, default=60.0, help="only planes this close to the airport")
    ap.add_argument("--max-alt", type=float, default=6000.0, help="m; arrivals only")
    ap.add_argument("--max-dev", type=float, default=1000.0, help="m from a path to count as flying it")
    ap.add_argument("--max-angle", type=float, default=15.0, help="deg between track and path course")
    ap.add_argument("--bank", type=float, default=25.0, help="deg bank for fly-by turns")
    ap.add_argument("--turn-thresh", type=float, default=0.15)
    ap.add_argument("--turn-ahead", type=float, default=5.0, help="deg of plan turn that counts as 'turn coming'")
    a = ap.parse_args()
    H = a.horizon

    lat0, lon0 = AIRPORTS[a.airport]
    fr = Frame(lat0, lon0)
    proc_path = Path(a.procedures) if a.procedures else ROOT / "data" / f"{a.airport.lower()}_procedures.json"
    procs = json.loads(proc_path.read_text())
    paths_xy = [[fr.xy(f["lat"], f["lon"]) for f in p["fixes"]] for p in procs]
    print(f"{len(procs)} published paths from {proc_path.name}")

    tracks = {}
    for path in a.csv:
        for k, tr in load(Path(path)).items():
            tracks.setdefault(k, []).extend(tr)
    tracks = {k: sorted({p["t"]: p for p in tr}.values(), key=lambda p: p["t"]) for k, tr in tracks.items()}

    rows = []
    for icao, tr in tracks.items():
        last = -1e18
        for p in tr:
            if p["t"] - last < a.spacing or p["gs"] < 60 or p["alt"] > a.max_alt or p["vr"] > 1.0:
                continue
            pos = fr.xy(p["lat"], p["lon"])
            if math.hypot(*pos) > a.radius_km * 1000:
                continue
            w = est_turn_rate(tr, p["t"], a.lookback)
            true = truth_at(tr, p["t"] + H)
            if w is None or not true:
                continue
            row = dict(icao24=icao, callsign=p.get("cs", ""), t0=p["t"], alt=round(p["alt"]),
                       gs=round(p["gs"], 1), trk=round(p["trk"], 1), turn_rate_dps=round(w, 3))
            row["straight_horiz"], _ = miss(predict_straight(p, H), true)
            row["const_turn_horiz"], _ = miss(predict_const_turn(p, w, H), true)
            m = match_path(paths_xy, pos, p["trk"], a.max_dev, a.max_angle)
            if m:
                pred, plan_turn = predict_plan(p, pos, paths_xy, m, H, a.bank)
                row["plan_horiz"], _ = miss(pred, true)
                row["path"] = procs[m[0]]["name"]
                row["path_dev_m"] = round(m[2])
                row["plan_turn_deg"] = round(plan_turn, 1)
            rows.append(row)
            last = p["t"]

    if not rows:
        print("no arrival start points found (check the recording covers the airport)")
        return

    matched = [r for r in rows if "plan_horiz" in r]
    unmatched = [r for r in rows if "plan_horiz" not in r]
    three = (("straight", "straight line"), ("const_turn", "constant turn"), ("plan", "follow the plan"))
    print(f"\n{len(rows)} arrival start points; {len(matched)} on a published path, "
          f"{len(unmatched)} off-path (likely vectored by ATC)")
    print(f"{H:.0f} s ahead, horizontal miss:")
    report("ON A PUBLISHED PATH", matched, three)
    report(f"  ... turn coming, not turning yet (plan turn >= {a.turn_ahead} deg, |rate| < {a.turn_thresh})",
           [r for r in matched if abs(r["plan_turn_deg"]) >= a.turn_ahead and abs(r["turn_rate_dps"]) < a.turn_thresh],
           three)
    report(f"  ... already turning (|rate| >= {a.turn_thresh})",
           [r for r in matched if abs(r["turn_rate_dps"]) >= a.turn_thresh], three)
    report("  ... straight, no turn in the plan",
           [r for r in matched if abs(r["plan_turn_deg"]) < a.turn_ahead and abs(r["turn_rate_dps"]) < a.turn_thresh],
           three)
    report("OFF-PATH (vectored)", unmatched, three[:2])

    out = ROOT / "data" / f"plan_compare_{int(H)}s.csv"
    out.parent.mkdir(exist_ok=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with out.open("w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nPer-test results saved to {out}")


if __name__ == "__main__":
    main()
