#!/usr/bin/env python3
"""Constant-turn-rate baseline vs straight line, N seconds ahead.

For each start point:
  - turn rate = slope of a line fit to the plane's track (heading over ground)
    over the last --lookback seconds of ADS-B points
  - straight:      keep flying the current track at the current ground speed
  - constant turn: keep turning at the estimated rate at the current ground speed
Both are scored against where the plane really was --horizon seconds later.

Results are split by:
  - estimated turning vs straight at the start (what a predictor knows)
  - actually turned vs not over the horizon (what really happened)

Usage:
  python adsb/turn_baseline.py data/states_20261201_1939Z.csv
  python adsb/turn_baseline.py data/states_*.csv --phase cruise
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
R = 6371000.0
A320_FAMILY = {"A318", "A319", "A320", "A321", "A19N", "A20N", "A21N"}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def wrap(d):
    """Wrap an angle difference to [-180, 180) degrees."""
    return (d + 180.0) % 360.0 - 180.0


def load(paths):
    """Return {icao24: [(t, lat, lon, alt, gs, trk, vr), ...] sorted by t}, {icao24: callsign}."""
    pts = defaultdict(dict)
    calls = {}
    for path in paths:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh):
                if str(r.get("on_ground", "")).strip().lower() in ("true", "1"):
                    continue
                t = num(r.get("time_position"))
                lat, lon = num(r.get("lat")), num(r.get("lon"))
                alt = num(r.get("baro_alt_m"))
                gs, trk = num(r.get("velocity_mps")), num(r.get("true_track_deg"))
                vr = num(r.get("vertical_rate_mps")) or 0.0
                if None in (t, lat, lon, alt, gs, trk):
                    continue
                ic = r["icao24"].strip().lower()
                pts[ic][t] = (t, lat, lon, alt, gs, trk, vr)
                cs = (r.get("callsign") or "").strip()
                if cs:
                    calls[ic] = cs
    return {ic: sorted(d.values()) for ic, d in pts.items()}, calls


def lookup_types(icaos):
    db_path = ROOT / "data" / "aircraft_db.csv"
    if not db_path.exists():
        print(f"  {db_path} not found; all types will be '?'")
        return {}
    want = set(icaos)
    types = {}
    with db_path.open(newline="", encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
        quote = "'" if first.startswith("'") else '"'
        fh.seek(0)
        reader = csv.reader(fh, quotechar=quote)
        header = [h.strip().strip("'\"").lower() for h in next(reader)]
        i_icao, i_type = header.index("icao24"), header.index("typecode")
        for row in reader:
            if len(row) <= max(i_icao, i_type):
                continue
            icao = row[i_icao].strip().strip("'\"").lower()
            if icao in want:
                types[icao] = row[i_type].strip().strip("'\"").upper() or "?"
    return types


def turn_rate(track, i, lookback):
    """Least-squares slope (deg/s) of track vs time over the last `lookback` s, or None."""
    t0 = track[i][0]
    window = [p for p in track[: i + 1] if p[0] >= t0 - lookback]
    if len(window) < 2 or window[-1][0] - window[0][0] < 0.4 * lookback:
        return None
    ts = [p[0] - t0 for p in window]
    hs = [0.0]
    for a, b in zip(window, window[1:]):
        hs.append(hs[-1] + wrap(b[5] - a[5]))  # unwrap headings across 0/360
    mt, mh = sum(ts) / len(ts), sum(hs) / len(hs)
    den = sum((x - mt) ** 2 for x in ts)
    if den == 0:
        return None
    return sum((x - mt) * (y - mh) for x, y in zip(ts, hs)) / den


def truth_at(track, t, max_gap=15.0):
    """Linearly interpolated (lat, lon, alt) and nearest track at time t, or None."""
    for a, b in zip(track, track[1:]):
        if a[0] <= t <= b[0]:
            if b[0] - a[0] > max_gap:
                return None
            f = 0.0 if b[0] == a[0] else (t - a[0]) / (b[0] - a[0])
            lat = a[1] + f * (b[1] - a[1])
            lon = a[2] + f * (b[2] - a[2])
            alt = a[3] + f * (b[3] - a[3])
            trk = a[5] if f < 0.5 else b[5]
            return lat, lon, alt, trk
    return None


def predict(gs, trk_deg, w_deg, H):
    """East/north displacement (m) after H s at constant speed and turn rate."""
    th, w = math.radians(trk_deg), math.radians(w_deg)
    if abs(w) < 1e-6:
        return gs * H * math.sin(th), gs * H * math.cos(th)
    e = (gs / w) * (math.cos(th) - math.cos(th + w * H))
    n = (gs / w) * (math.sin(th + w * H) - math.sin(th))
    return e, n


def stats(xs):
    if not xs:
        return "n=0"
    s = sorted(xs)
    med = s[len(s) // 2] if len(s) % 2 else 0.5 * (s[len(s) // 2 - 1] + s[len(s) // 2])
    p90 = s[int(0.9 * (len(s) - 1))]
    return f"median={med:6.0f}  mean={sum(s) / len(s):6.0f}  p90={p90:6.0f} m"


def report(title, rows):
    print(f"\n{title}  (n={len(rows)})")
    if not rows:
        return
    st = [r["straight_horiz"] for r in rows]
    ct = [r["turn_horiz"] for r in rows]
    better = sum(c < s for c, s in zip(ct, st))
    print(f"  straight line     {stats(st)}")
    print(f"  constant turn     {stats(ct)}")
    print(f"  constant turn closer in {better}/{len(rows)} tests")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+", help="states_*.csv recording(s)")
    ap.add_argument("--horizon", type=float, default=30.0, help="seconds ahead (default 30)")
    ap.add_argument("--spacing", type=float, default=30.0, help="min seconds between start points per plane (default 30)")
    ap.add_argument("--lookback", type=float, default=20.0, help="seconds of history for the turn rate (default 20)")
    ap.add_argument("--phase", choices=["all", "cruise"], default="all", help="all airborne points, or cruise only")
    ap.add_argument("--types", choices=["a320", "all"], default="a320", help="A320 family only, or every aircraft")
    ap.add_argument("--turn-thresh", type=float, default=0.15, help="deg/s that counts as 'turning' (default 0.15)")
    ap.add_argument("--actual-thresh", type=float, default=3.0, help="deg of real heading change that counts as 'turned' (default 3)")
    ap.add_argument("--cap", type=float, default=4.0, help="max |turn rate| used, deg/s (default 4)")
    a = ap.parse_args()
    H = a.horizon

    tracks, calls = load(a.csv)
    print(f"loaded {len(tracks)} aircraft from {len(a.csv)} file(s)")
    types = lookup_types(tracks) if a.types == "a320" else {}
    if a.types == "a320":
        tracks = {ic: tr for ic, tr in tracks.items() if types.get(ic) in A320_FAMILY}
        print(f"  {len(tracks)} are A320 family")

    rows = []
    for ic, tr in tracks.items():
        last = -1e18
        for i, (t0, lat, lon, alt, gs, trk, vr) in enumerate(tr):
            if t0 - last < a.spacing or gs < 60:
                continue
            if a.phase == "cruise" and not (alt >= 9000 and gs >= 180 and abs(vr) < 2.5):
                continue
            w = turn_rate(tr, i, a.lookback)
            if w is None:
                continue
            truth = truth_at(tr, t0 + H)
            if truth is None:
                continue
            w_used = max(-a.cap, min(a.cap, w))
            tlat, tlon, talt, ttrk = truth
            te = R * math.cos(math.radians(lat)) * math.radians(tlon - lon)
            tn = R * math.radians(tlat - lat)
            se, sn = predict(gs, trk, 0.0, H)
            ce, cn = predict(gs, trk, w_used, H)
            rows.append({
                "icao24": ic,
                "callsign": calls.get(ic, ""),
                "type": types.get(ic, "?"),
                "t0": int(t0),
                "alt": round(alt),
                "gs": round(gs, 1),
                "trk": round(trk, 1),
                "turn_rate_dps": round(w, 3),
                "actual_turn_deg": round(wrap(ttrk - trk), 1),
                "straight_horiz": round(math.hypot(se - te, sn - tn), 1),
                "turn_horiz": round(math.hypot(ce - te, cn - tn), 1),
                "vert": round(abs(alt + vr * H - talt), 1),
            })
            last = t0

    if not rows:
        print("no usable start points; try --types all or --phase all")
        return

    out = ROOT / "data" / f"turn_baseline_{int(H)}s.csv"
    out.parent.mkdir(exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print(f"\n{int(H)} s ahead, phase={a.phase}, types={a.types}, horizontal miss:")
    report("ALL start points", rows)
    report(f"Estimated TURNING at start (|rate| >= {a.turn_thresh} deg/s)",
           [r for r in rows if abs(r["turn_rate_dps"]) >= a.turn_thresh])
    report("Estimated STRAIGHT at start",
           [r for r in rows if abs(r["turn_rate_dps"]) < a.turn_thresh])
    report(f"Actually TURNED >= {a.actual_thresh} deg over the next {int(H)} s",
           [r for r in rows if abs(r["actual_turn_deg"]) >= a.actual_thresh])
    report(f"Actually turned < {a.actual_thresh} deg",
           [r for r in rows if abs(r["actual_turn_deg"]) < a.actual_thresh])
    print(f"\nPer-test results saved to {out}")


if __name__ == "__main__":
    main()
