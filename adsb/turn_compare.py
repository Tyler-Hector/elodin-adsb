#!/usr/bin/env python3
"""Banked 6-DOF sim vs constant turn vs straight line on turning ADS-B segments.

For each start point the turn rate is estimated from the last --lookback seconds
of ADS-B track (line fit). Four predictions of where the plane is --horizon s later:

  straight     keep the current track and ground speed
  const_turn   keep turning at the estimated rate
  sim_level    CeRAS 6-DOF, hands-off, started wings-level (what sim_compare.py does)
  sim_banked   CeRAS 6-DOF, hands-off, started in a coordinated turn:
                 bank      = atan(TAS * turn_rate / g)   (capped by --max-bank)
                 alpha     = trimmed for load factor n = 1/cos(bank)
                 rotation  = already turning at the estimated rate

The sim has no autopilot, so it only keeps turning as long as the airframe holds
its bank on its own. The calibration step prints how far the banked sim actually
turns compared with the commanded rate.

Usage:
  python adsb/turn_compare.py data/states_*.csv
  python adsb/turn_compare.py data/states_*.csv --max-tests 20      # quick run
  python adsb/turn_compare.py data/states_*.csv --select all        # turning + straight
"""
import argparse, contextlib, csv, dataclasses, io, math, os, shutil, sys, tempfile, time
from collections import defaultdict
from pathlib import Path
from statistics import median
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SIM = ROOT / "sim"
sys.path.insert(0, str(SIM))
sys.path.insert(0, str(ROOT / "adsb"))
os.environ.setdefault("ELODIN_BDX_PACKAGE", str(SIM / "model" / "ceras_package"))
os.environ["ELODIN_RC_JET_NO_CONTROLLER"] = "1"

from baseline import load, lookup_types, truth_at, predict_straight, miss, A320_FAMILY, R

G = 9.80665

_quiet = io.StringIO()
with contextlib.redirect_stdout(_quiet):
    import bdx_model
    import scenario as scenario_mod
    from class_d_fallbacks import FALLBACKS
    from frames import enu_basis, level_attitude_ecef, quaternion_xyzw_from_matrix
    from scenario import Numerics, load_scenario
    from sim import build_system
    from trim import elevator_for_pitch_balance
    # Borrow setup_world() from main.py, patched so the jet can start already rotating.
    _src = (SIM / "main.py").read_text()
    _head = _src.split("\nMODEL = bdx_model.load()")[0]
    _needle = "angular=jnp.zeros(3)"
    if _head.count(_needle) != 1:
        raise SystemExit(f"could not find '{_needle}' once in main.py setup_world")
    _head = _head.replace(_needle, "angular=jnp.asarray(_ANG_VEL)")
    _ns = {"__file__": str(SIM / "main.py"), "__name__": "main_setup", "_ANG_VEL": np.zeros(3)}
    exec(compile(_head, str(SIM / "main.py"), "exec"), _ns)
    setup_world = _ns["setup_world"]
    MODEL = bdx_model.load()
    _ns["MODEL"] = MODEL
NUMERICS = Numerics()
_ns["NUMERICS"] = NUMERICS

EAST_FIRST = True      # pos_enu column order, set by calibration
ANG_FRAME = "world"    # frame of world_vel.angular, set by calibration


def wrap(d):
    return (d + 180.0) % 360.0 - 180.0


# ---------------------------------------------------------------- ADS-B side

def est_turn_rate(track, t0, lookback):
    """Least-squares slope of track (deg/s) over [t0 - lookback, t0], or None."""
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


# ---------------------------------------------------------------- sim side

def _roll(phi):
    """Body rotation about +X (forward). Positive = right wing down (FLU axes)."""
    c, s = math.cos(phi), math.sin(phi)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def make_scenario(alt, tas, hdg, w_dps, max_bank_deg, frame):
    """Trimmed scenario; if w_dps != 0, start in a coordinated turn. Returns (scenario, ang_vel, bank_deg)."""
    os.environ["ELODIN_RC_JET_ALTITUDE_M"] = f"{alt:.1f}"
    os.environ["ELODIN_RC_JET_SPEED_MPS"] = f"{tas:.2f}"
    os.environ["ELODIN_RC_JET_HEADING_DEG"] = f"{hdg:.2f}"
    with contextlib.redirect_stdout(io.StringIO()):
        scn = load_scenario(MODEL, FALLBACKS)
    if abs(w_dps) < 1e-6:
        return scn, np.zeros(3), 0.0

    w = math.radians(w_dps)
    phi_max = math.radians(max_bank_deg)
    phi = max(-phi_max, min(phi_max, math.atan(tas * w / G)))
    w = G * math.tan(phi) / tas          # turn rate consistent with the (capped) bank
    n = 1.0 / math.cos(phi)

    # Lift must be n * weight. Trimming level at TAS/sqrt(n) gives the lift
    # coefficient that produces n * weight at the real TAS -> use its alpha.
    os.environ["ELODIN_RC_JET_SPEED_MPS"] = f"{tas / math.sqrt(n):.2f}"
    with contextlib.redirect_stdout(io.StringIO()):
        scn_n = load_scenario(MODEL, FALLBACKS)
    os.environ["ELODIN_RC_JET_SPEED_MPS"] = f"{tas:.2f}"
    alpha = scn_n.initial.alpha_rad
    throttle = scn.initial.throttle      # level-trim throttle (slightly low for the extra drag)
    elevator = elevator_for_pitch_balance(MODEL, FALLBACKS, alt, tas, alpha, throttle)

    lat, lon = math.radians(scn.site.lat_deg), math.radians(scn.site.lon_deg)
    level = np.asarray(level_attitude_ecef(lat, lon, hdg))
    att = level @ _roll(phi) @ scenario_mod._pitch_up(alpha)
    up = np.asarray(enu_basis(lat, lon))[2]
    ang_world = -w * up                  # heading increasing = clockwise seen from above
    ang = ang_world if frame == "world" else att.T @ ang_world

    init = dataclasses.replace(
        scn.initial,
        quat_xyzw=quaternion_xyzw_from_matrix(att),
        vel_ecef=tas * level[:, 0] + scn.initial.wind_ecef,
        alpha_rad=alpha,
        elevator_rad=elevator,
    )
    return dataclasses.replace(scn, initial=init), ang, math.degrees(phi)


def history_array(hist):
    if isinstance(hist, dict):
        v = hist.get("bdx.pos_enu", next(iter(hist.values())))
    elif hasattr(hist, "columns"):
        cols = [c for c in hist.columns if "pos_enu" in str(c)]
        v = hist[cols[0]].to_list() if len(cols) == 1 else hist.select(cols).to_numpy()
    else:
        v = hist
    arr = np.asarray(v, dtype=float)
    return arr.reshape(arr.shape[0], -1)


def fly(alt, tas, hdg, w_dps, H, max_bank_deg=35.0, frame=None):
    """Fly hands-off for H s. Returns (dE, dN, dU, final_heading_deg, bank_deg)."""
    scn, ang, bank = make_scenario(alt, tas, hdg, w_dps, max_bank_deg, frame or ANG_FRAME)
    _ns["_ANG_VEL"] = ang
    with contextlib.redirect_stdout(io.StringIO()):
        world, _jet, _target = setup_world(scn, NUMERICS)
        system = build_system(MODEL, FALLBACKS, scn, NUMERICS)
    ticks = round(H / NUMERICS.dt)
    db = tempfile.mkdtemp(prefix="turncmp_")
    try:
        exe = world.build(system, simulation_rate=1.0 / NUMERICS.dt,
                          generate_real_time=False, max_ticks=ticks + 2,
                          start_timestamp=0, db_path=db)
        exe.run(ticks + 1, show_progress=False)
        arr = history_array(exe.history(["bdx.pos_enu"]))
    finally:
        shutil.rmtree(db, ignore_errors=True)
    d = arr[-1] - arr[1]                 # row 0 is zeros recorded before the first tick
    k = min(len(arr) - 2, round(1.0 / NUMERICS.dt))
    v = arr[-1] - arr[-1 - k]
    de, dn = (d[0], d[1]) if EAST_FIRST else (d[1], d[0])
    ve, vn = (v[0], v[1]) if EAST_FIRST else (v[1], v[0])
    return de, dn, d[2], math.degrees(math.atan2(ve, vn)) % 360.0, bank


def sim_predict(p, w_dps, H, tas_cap, max_bank):
    tas = min(p["gs"], tas_cap)
    de, dn, du, hdg_end, bank = fly(p["alt"], tas, p["trk"], w_dps, H, max_bank)
    # Steady wind carries the whole air mass: add (gs - tas) along the starting track.
    extra = (p["gs"] - tas) * H
    th = math.radians(p["trk"])
    de += extra * math.sin(th)
    dn += extra * math.cos(th)
    return offset(p, de, dn, du), wrap(hdg_end - p["trk"]), bank


def calibrate(H_cal=10.0):
    global EAST_FIRST, ANG_FRAME
    t0 = time.time()
    d = fly(10668, 230, 90, 0.0, H_cal)
    # fly() returns E/N assuming EAST_FIRST; with heading 090 east must grow.
    EAST_FIRST = abs(d[0]) > abs(d[1])
    print(f"Calibration 1 (level, heading 090, {H_cal:.0f} s): "
          f"pos_enu order {'[E, N, U]' if EAST_FIRST else '[N, E, U]'}  ({time.time() - t0:.1f} s)")

    want = 1.0 * H_cal                   # commanded +1 deg/s right turn
    results = {}
    for frame in ("world", "body"):
        _, _, du, hdg_end, bank = fly(10668, 230, 90, 1.0, H_cal, frame=frame)
        results[frame] = (wrap(hdg_end - 90.0), du, bank)
        print(f"Calibration 2 ({frame:5s} ang vel, +1 deg/s): turned {results[frame][0]:+6.1f} deg "
              f"in {H_cal:.0f} s (want {want:+.1f}), bank {bank:.1f} deg, height change {du:+.0f} m")
    ANG_FRAME = min(results, key=lambda f: abs(results[f][0] - want))
    turned = results[ANG_FRAME][0]
    print(f"  -> using {ANG_FRAME}-frame angular velocity")
    if turned < 0.5 * want:
        print("  WARNING: banked sim turned much less than commanded; the hands-off airframe "
              "is not holding the turn. Results will look like sim_level.")
    print()


# ---------------------------------------------------------------- main

def stats(xs):
    if not xs:
        return "      n/a"
    s = sorted(xs)
    return f"median={median(s):6.0f}  mean={sum(s) / len(s):6.0f}  p90={s[int(0.9 * (len(s) - 1))]:6.0f} m"


def report(title, rows):
    print(f"\n{title}  (n={len(rows)})")
    if not rows:
        return
    for key, name in (("straight", "straight line"), ("const_turn", "constant turn"),
                      ("sim_level", "sim, wings level"), ("sim_banked", "sim, banked")):
        xs = [r[f"{key}_horiz"] for r in rows if r.get(f"{key}_horiz") is not None]
        print(f"  {name:<17} {stats(xs)}")
    sb = [r for r in rows if r.get("sim_banked_horiz") is not None]
    if sb:
        beat_ct = sum(r["sim_banked_horiz"] < r["const_turn_horiz"] for r in sb)
        beat_st = sum(r["sim_banked_horiz"] < r["straight_horiz"] for r in sb)
        print(f"  banked sim closer than constant turn in {beat_ct}/{len(sb)}, "
              f"than straight line in {beat_st}/{len(sb)}")
        print(f"  banked sim vertical |miss| median {median(abs(r['sim_banked_vert']) for r in sb):.0f} m")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("csv", nargs="+")
    ap.add_argument("--horizon", type=float, default=30.0)
    ap.add_argument("--lookback", type=float, default=20.0)
    ap.add_argument("--spacing", type=float, default=30.0, help="min seconds between starts per plane")
    ap.add_argument("--turn-thresh", type=float, default=0.15, help="deg/s that counts as turning")
    ap.add_argument("--select", choices=["turning", "all"], default="turning")
    ap.add_argument("--max-tests", type=int, default=60)
    ap.add_argument("--min-alt", type=float, default=3000.0, help="m; the clean CeRAS model can't trim slow approach flight")
    ap.add_argument("--min-gs", type=float, default=140.0)
    ap.add_argument("--tas-cap", type=float, default=225.0)
    ap.add_argument("--max-bank", type=float, default=35.0)
    ap.add_argument("--types", choices=["a320", "all"], default="a320")
    ap.add_argument("--no-level", action="store_true", help="skip the wings-level sim (halves run time)")
    a = ap.parse_args()
    H = a.horizon
    paths = [Path(p).resolve() for p in a.csv]
    os.chdir(SIM)

    calibrate()

    tracks = {}
    for path in paths:
        for k, tr in load(path).items():
            tracks.setdefault(k, []).extend(tr)
    tracks = {k: sorted({p["t"]: p for p in tr}.values(), key=lambda p: p["t"]) for k, tr in tracks.items()}
    types = lookup_types(list(tracks)) if a.types == "a320" else {}
    ids = [k for k in tracks if a.types == "all" or types.get(k) in A320_FAMILY]

    per_plane = defaultdict(list)
    for k in ids:
        last = -1e18
        for p in tracks[k]:
            if p["t"] - last < a.spacing or p["alt"] < a.min_alt or p["gs"] < a.min_gs:
                continue
            w = est_turn_rate(tracks[k], p["t"], a.lookback)
            if w is None or not truth_at(tracks[k], p["t"] + H):
                continue
            if a.select == "turning" and abs(w) < a.turn_thresh:
                continue
            per_plane[k].append((p, w))
            last = p["t"]
    starts, i = [], 0
    while len(starts) < a.max_tests and any(i < len(v) for v in per_plane.values()):
        for k, v in per_plane.items():
            if i < len(v) and len(starts) < a.max_tests:
                starts.append((k, *v[i]))
        i += 1
    print(f"{len(ids)} aircraft -> {len(starts)} start points (select={a.select})\n")

    rows, skipped = [], defaultdict(int)
    for n, (icao, p, w) in enumerate(starts, 1):
        true = truth_at(tracks[icao], p["t"] + H)
        row = dict(icao24=icao, callsign=p.get("cs", ""), type=types.get(icao, "?"), t0=p["t"],
                   alt=round(p["alt"]), gs=round(p["gs"], 1), trk=round(p["trk"], 1),
                   turn_rate_dps=round(w, 3))
        row["straight_horiz"], row["straight_vert"] = miss(predict_straight(p, H), true)
        row["const_turn_horiz"], row["const_turn_vert"] = miss(predict_const_turn(p, w, H), true)
        try:
            if not a.no_level:
                pred, _, _ = sim_predict(p, 0.0, H, a.tas_cap, a.max_bank)
                row["sim_level_horiz"], row["sim_level_vert"] = miss(pred, true)
            pred, turned, bank = sim_predict(p, w, H, a.tas_cap, a.max_bank)
            row["sim_banked_horiz"], row["sim_banked_vert"] = miss(pred, true)
            row["bank_deg"], row["sim_turned_deg"] = round(bank, 1), round(turned, 1)
        except Exception as e:  # e.g. no valid trim at this speed/altitude
            reason = str(e).splitlines()[0][:80]
            if not skipped[reason]:
                print(f"  skip ({reason})")
            skipped[reason] += 1
            continue
        rows.append(row)
        print(f"{n:3d}/{len(starts)} {row['callsign'] or icao:<8} rate={w:+5.2f}/s bank={row['bank_deg']:+5.1f} "
              f"sim turned {row['sim_turned_deg']:+6.1f} (want {w * H:+6.1f})  "
              f"straight={row['straight_horiz']:5.0f}  turn={row['const_turn_horiz']:5.0f}  "
              f"sim={row['sim_banked_horiz']:5.0f} m")

    print(f"\n{H:.0f} s ahead, horizontal miss:")
    report("ALL tested start points", rows)
    if a.select == "all":
        report(f"Estimated TURNING (|rate| >= {a.turn_thresh} deg/s)",
               [r for r in rows if abs(r["turn_rate_dps"]) >= a.turn_thresh])
        report("Estimated STRAIGHT", [r for r in rows if abs(r["turn_rate_dps"]) < a.turn_thresh])
    for reason, c in skipped.items():
        print(f"skipped {c}: {reason}")

    if rows:
        out = ROOT / "data" / f"turn_compare_{int(H)}s.csv"
        keys = list(dict.fromkeys(k for r in rows for k in r))
        with out.open("w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=keys)
            wr.writeheader()
            wr.writerows(rows)
        print(f"\nPer-test results saved to {out}")


if __name__ == "__main__":
    main()
