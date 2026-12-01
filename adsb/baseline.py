#!/usr/bin/env python3
"""Straight-line (dead-reckoning) baseline: how far off is 'keep flying straight'
after H seconds, measured against real ADS-B tracks?

Usage: python adsb/baseline.py data/states_XXXX.csv --horizon 30
"""
import argparse, csv, json, math, time
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
import requests

ROOT = Path(__file__).resolve().parent.parent
R = 6371000.0  # Earth radius, metres
A320_FAMILY = {"A318", "A319", "A320", "A321", "A19N", "A20N", "A21N"}
META_URL = "https://opensky-network.org/api/metadata/aircraft/icao/{}"


def num(x):
    return float(x) if x not in ("", None, "None") else None


def load(path):
    """Read the CSV into one time-sorted track per aircraft (airborne points only)."""
    tracks = defaultdict(list)
    with open(path) as fh:
        for r in csv.DictReader(fh):
            p = dict(t=num(r["time_position"]), lat=num(r["lat"]), lon=num(r["lon"]),
                     alt=num(r["baro_alt_m"]), gs=num(r["velocity_mps"]),
                     trk=num(r["true_track_deg"]), vr=num(r["vertical_rate_mps"]) or 0.0,
                     cs=r["callsign"])
            if None in (p["t"], p["lat"], p["lon"], p["alt"], p["gs"], p["trk"]):
                continue
            if r["on_ground"] == "True":
                continue
            tracks[r["icao24"]].append(p)
    for k in tracks:
        tracks[k].sort(key=lambda p: p["t"])
    return tracks


def lookup_types(icaos):
    """icao24 -> type code (e.g. A320), cached in data/types.json."""
    cache_path = ROOT / "data" / "types.json"
    cache = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    todo = [i for i in icaos if i not in cache]
    for n, icao in enumerate(todo, 1):
        try:
            r = requests.get(META_URL.format(icao), timeout=15)
            cache[icao] = (r.json().get("typecode") or "?") if r.ok else "?"
        except (requests.RequestException, ValueError):
            cache[icao] = "?"
        print(f"\r  looking up aircraft types {n}/{len(todo)}", end="", flush=True)
        time.sleep(0.2)
    if todo:
        print()
    cache_path.write_text(json.dumps(cache, indent=1))
    return cache


def truth_at(track, t, max_gap=15):
    """Where the plane really was at time t (linear fill between two reports)."""
    for a, b in zip(track, track[1:]):
        if a["t"] <= t <= b["t"]:
            if b["t"] - a["t"] > max_gap:
                return None
            w = (t - a["t"]) / (b["t"] - a["t"]) if b["t"] > a["t"] else 0.0
            return tuple(a[k] + w * (b[k] - a[k]) for k in ("lat", "lon", "alt"))
    return None


def predict_straight(p, h):
    """Dead reckoning: same ground speed, same track, same climb rate for h seconds."""
    d = p["gs"] * h
    trk = math.radians(p["trk"])
    lat = p["lat"] + math.degrees(d * math.cos(trk) / R)
    lon = p["lon"] + math.degrees(d * math.sin(trk) / (R * math.cos(math.radians(p["lat"]))))
    return lat, lon, p["alt"] + p["vr"] * h


def miss(pred, true):
    """Horizontal and vertical miss distance in metres."""
    mlat = math.radians((pred[0] + true[0]) / 2)
    dn = math.radians(true[0] - pred[0]) * R
    de = math.radians(true[1] - pred[1]) * R * math.cos(mlat)
    return math.hypot(dn, de), true[2] - pred[2]


def summary(name, errs):
    if not errs:
        print(f"{name:<22} no samples")
        return
    h = sorted(e["horiz"] for e in errs)
    d3 = sorted(e["err3d"] for e in errs)
    p90 = lambda v: v[int(0.9 * (len(v) - 1))]
    planes = len({e["icao24"] for e in errs})
    print(f"{name:<22} n={len(errs):5d}  planes={planes:3d}  "
          f"horiz mean={mean(h):6.0f} median={median(h):6.0f} p90={p90(h):6.0f} m  "
          f"3D median={median(d3):6.0f} m")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--horizon", type=float, default=30, help="seconds ahead to predict")
    ap.add_argument("--min-alt", type=float, default=9000)
    a = ap.parse_args()

    tracks = load(a.csv)
    print(f"{len(tracks)} airborne aircraft in {a.csv}")

    def cruising(p):
        return p["alt"] >= a.min_alt and p["gs"] >= 180 and abs(p["vr"]) < 2.5

    cruise_ids = [k for k, tr in tracks.items() if any(cruising(p) for p in tr)]
    print(f"{len(cruise_ids)} of them reached cruise (>= {a.min_alt:.0f} m, level, >= 180 m/s)")
    types = lookup_types(cruise_ids)
    if cruise_ids and all(types.get(i, "?") == "?" for i in cruise_ids):
        print("  warning: no aircraft types found; the A320 row below will be empty")

    errs = []
    for icao in cruise_ids:
        tr = tracks[icao]
        for p in tr:
            if not cruising(p):
                continue
            true = truth_at(tr, p["t"] + a.horizon)
            if true is None:
                continue
            horiz, vert = miss(predict_straight(p, a.horizon), true)
            errs.append(dict(icao24=icao, callsign=p["cs"], type=types.get(icao, "?"),
                             t0=p["t"], horiz=horiz, vert=vert, err3d=math.hypot(horiz, vert)))

    print(f"\nStraight-line baseline, {a.horizon:.0f} s ahead:")
    summary("all cruise aircraft", errs)
    summary("A320 family", [e for e in errs if e["type"] in A320_FAMILY])

    out = ROOT / "data" / f"baseline_{int(a.horizon)}s.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(errs[0]) if errs else ["icao24"])
        w.writeheader()
        w.writerows(errs)
    print(f"\nPer-sample errors saved to {out}")

    counts = defaultdict(int)
    for i in cruise_ids:
        counts[types.get(i, "?")] += 1
    print("Cruise aircraft by type:", dict(sorted(counts.items(), key=lambda kv: -kv[1])))


if __name__ == "__main__":
    main()
