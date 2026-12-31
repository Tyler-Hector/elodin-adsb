#!/usr/bin/env python3
"""6-DOF sim vs straight line vs real ADS-B, H seconds ahead (A320 family, cruise).

For each sampled start point: trim the CeRAS sim at the real altitude, ground speed
and track, fly it hands-off for H seconds (no wind), take how far it moved
(east/north/up), add that to the real start point, and score it exactly like
baseline.py. The straight-line guess is scored on the same start points.

Usage: python adsb/sim_compare.py data/states_XXXX.csv --horizon 30 --max-tests 60
"""
import argparse, contextlib, csv, io, math, os, shutil, sys, tempfile, time
from collections import defaultdict
from pathlib import Path
from statistics import mean, median
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SIM = ROOT / "sim"
sys.path.insert(0, str(SIM))
sys.path.insert(0, str(ROOT / "adsb"))
os.environ.setdefault("ELODIN_BDX_PACKAGE", str(SIM / "model" / "ceras_package"))
os.environ["ELODIN_RC_JET_NO_CONTROLLER"] = "1"

from baseline import load, lookup_types, truth_at, predict_straight, miss, A320_FAMILY, R

_quiet = io.StringIO()
with contextlib.redirect_stdout(_quiet):
    import bdx_model
    from class_d_fallbacks import FALLBACKS
    from scenario import Numerics, load_scenario
    from sim import build_system
    # Borrow setup_world() from main.py without running main.py's own sim.
    _src = (SIM / "main.py").read_text()
    _head = _src.split("\nMODEL = bdx_model.load()")[0]
    _ns = {"__file__": str(SIM / "main.py"), "__name__": "main_setup"}
    exec(compile(_head, str(SIM / "main.py"), "exec"), _ns)
    setup_world = _ns["setup_world"]
    MODEL = bdx_model.load()
    _ns["MODEL"] = MODEL
NUMERICS = Numerics()
_ns["NUMERICS"] = NUMERICS
_shown = False


def to_array(hist):
    """Turn whatever Exec.history returns into an (N, 3) numpy array."""
    global _shown
    if isinstance(hist, dict):
        v = hist.get("bdx.pos_enu", next(iter(hist.values())))
    elif hasattr(hist, "columns"):
        cols = [c for c in hist.columns if "pos_enu" in str(c)]
        v = hist[cols[0]].to_list() if len(cols) == 1 else hist.select(cols).to_numpy()
    else:
        v = hist
    arr = np.asarray(v, dtype=float)
    arr = arr.reshape(arr.shape[0], -1)
    if not _shown:
        print(f"  [history is a {type(hist).__name__}; pos_enu rows={arr.shape[0]} "
              f"cols={arr.shape[1]}]")
        _shown = True
    return arr


def sim_displacement(alt_m, speed_mps, heading_deg, horizon_s):
    """Fly the trimmed CeRAS sim hands-off; return how far it moved (pos_enu delta)."""
    os.environ["ELODIN_RC_JET_ALTITUDE_M"] = f"{alt_m:.1f}"
    os.environ["ELODIN_RC_JET_SPEED_MPS"] = f"{speed_mps:.2f}"
    os.environ["ELODIN_RC_JET_HEADING_DEG"] = f"{heading_deg:.2f}"
    with contextlib.redirect_stdout(io.StringIO()):
        scn = load_scenario(MODEL, FALLBACKS)
        world, _jet, _target = setup_world(scn, NUMERICS)
        system = build_system(MODEL, FALLBACKS, scn, NUMERICS)
    ticks = round(horizon_s / NUMERICS.dt)
    db = tempfile.mkdtemp(prefix="simcmp_")
    try:
        exe = world.build(system, simulation_rate=1.0 / NUMERICS.dt,
                          generate_real_time=False, max_ticks=ticks + 2,
                          start_timestamp=0, db_path=db)
        exe.run(ticks + 1, show_progress=False)
        arr = to_array(exe.history(["bdx.pos_enu"]))
    finally:
        shutil.rmtree(db, ignore_errors=True)
    return arr[-1] - arr[1]  # row 0 is zeros recorded before the first tick


def stats(name, errs):
    if not errs:
        print(f"{name:<16} no samples")
        return
    h = sorted(errs)
    print(f"{name:<16} median={median(h):6.0f}  mean={mean(h):6.0f}  "
          f"p90={h[int(0.9 * (len(h) - 1))]:6.0f} m")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--horizon", type=float, default=30)
    ap.add_argument("--max-tests", type=int, default=60)
    ap.add_argument("--spacing", type=float, default=60, help="seconds between starts per plane")
    ap.add_argument("--min-alt", type=float, default=9000)
    ap.add_argument("--tas-cap", type=float, default=225,
                    help="max airspeed to trim at; extra ground speed is treated as tailwind")
    a = ap.parse_args()
    csv_path = Path(a.csv).resolve()
    os.chdir(SIM)  # main.py's setup writes files relative to sim/

    # Which pos_enu column is east? Fly due east briefly and see which one grows.
    t0 = time.time()
    d = sim_displacement(10668, 230, 90, 10)
    east_first = abs(d[0]) > abs(d[1])
    print(f"Calibration (heading 090, 10 s): delta={np.round(d, 1)} -> "
          f"{'[E, N, U]' if east_first else '[N, E, U]'} order, took {time.time() - t0:.1f} s")

    tracks = load(csv_path)
    cruising = lambda p: p["alt"] >= a.min_alt and p["gs"] >= 180 and abs(p["vr"]) < 2.5
    ids = [k for k, tr in tracks.items() if any(cruising(p) for p in tr)]
    types = lookup_types(ids)
    a320 = [k for k in ids if types.get(k) in A320_FAMILY]

    # Start points: one per plane every `spacing` s, then round-robin across planes.
    per_plane = defaultdict(list)
    for k in a320:
        last = -1e18
        for p in tracks[k]:
            if cruising(p) and p["t"] - last >= a.spacing and truth_at(tracks[k], p["t"] + a.horizon):
                per_plane[k].append(p)
                last = p["t"]
    starts, i = [], 0
    while len(starts) < a.max_tests and any(i < len(v) for v in per_plane.values()):
        for k, v in per_plane.items():
            if i < len(v) and len(starts) < a.max_tests:
                starts.append((k, v[i]))
        i += 1
    print(f"{len(a320)} A320-family planes in cruise -> {len(starts)} test start points\n")

    rows, skipped = [], defaultdict(int)
    for n, (icao, p) in enumerate(starts, 1):
        true = truth_at(tracks[icao], p["t"] + a.horizon)
        try:
            tas = min(p["gs"], a.tas_cap)
            d = sim_displacement(p["alt"], tas, p["trk"], a.horizon).copy()
            # Steady wind carries the whole air mass: add (gs - tas) along the track.
            extra = (p["gs"] - tas) * a.horizon
            s_, c_ = math.sin(math.radians(p["trk"])), math.cos(math.radians(p["trk"]))
            d[0] += extra * (s_ if east_first else c_)
            d[1] += extra * (c_ if east_first else s_)
        except Exception as e:  # e.g. trim invalid above the model's Mach limit
            reason = str(e).splitlines()[0][:80]
            if not skipped[reason]:
                print(f"  skip ({reason})")
            skipped[reason] += 1
            continue
        de, dn = (d[0], d[1]) if east_first else (d[1], d[0])
        lat = p["lat"] + math.degrees(dn / R)
        lon = p["lon"] + math.degrees(de / (R * math.cos(math.radians(p["lat"]))))
        sim_h, sim_v = miss((lat, lon, p["alt"] + d[2]), true)
        st_h, st_v = miss(predict_straight(p, a.horizon), true)
        rows.append(dict(icao24=icao, callsign=p["cs"], type=types.get(icao), t0=p["t"],
                         alt=p["alt"], gs=p["gs"], trk=p["trk"],
                         sim_horiz=sim_h, sim_vert=sim_v, straight_horiz=st_h, straight_vert=st_v))
        print(f"{n:3d}/{len(starts)} {p['cs'] or icao:<8} {types.get(icao):<5} "
              f"gs={p['gs']:5.1f}  sim={sim_h:6.0f} m  straight={st_h:6.0f} m")

    print(f"\n{a.horizon:.0f} s ahead, A320 family, same {len(rows)} start points (horizontal miss):")
    stats("6-DOF sim", [r["sim_horiz"] for r in rows])
    stats("straight line", [r["straight_horiz"] for r in rows])
    if rows:
        print(f"vertical |miss| median: sim={median(abs(r['sim_vert']) for r in rows):.0f} m  "
              f"straight={median(abs(r['straight_vert']) for r in rows):.0f} m")
    for reason, c in skipped.items():
        print(f"skipped {c}: {reason}")

    out = ROOT / "data" / f"sim_compare_{int(a.horizon)}s.csv"
    out.parent.mkdir(exist_ok=True)
    if rows:
        with out.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"\nPer-test results saved to {out}")


if __name__ == "__main__":
    main()
