#!/usr/bin/env python3
"""Replay one real ADS-B track next to the live Elodin sim (db-client style).

Starts the CeRAS sim at the real plane's altitude / speed / track, waits for it,
then streams the real track into the same database as `adsb.world_pos`, shifted
so both planes start at the same point on the same clock. Also writes
`compare.gap_m` (real-to-sim distance) once a second so it can be plotted.

Usage: python adsb/replay.py data/states_XXXX.csv --callsign ACA7043 --seconds 120
Then, in another terminal:  cd ~/elodin-src && elodin.exe editor <WSL-IP>:2240
"""
import argparse, csv, math, os, subprocess, sys, time
from pathlib import Path
import numpy as np
import elodin.db as edb

ROOT = Path(__file__).resolve().parent.parent
SIM = ROOT / "sim"
sys.path.insert(0, str(SIM))
sys.path.insert(0, str(ROOT / "adsb"))
from baseline import load, R
from frames import enu_basis, level_attitude_ecef, quaternion_xyzw_from_matrix

ADDR = "127.0.0.1:2240"
SITE_LAT, SITE_LON = 35.3507, -117.8090  # the sim's origin (Mojave RC field)


def pick_start(callsign, horizon):
    """Use this flight's worst sim miss from sim_compare (the most interesting moment)."""
    path = ROOT / "data" / f"sim_compare_{horizon}s.csv"
    rows = [r for r in csv.DictReader(open(path)) if r["callsign"] == callsign]
    if not rows:
        sys.exit(f"{callsign} not found in {path}")
    r = max(rows, key=lambda r: float(r["sim_horiz"]))
    return r["icao24"], float(r["t0"])


def real_at(track, t):
    """Linear fill of the real track at time t -> (lat, lon, alt, trk)."""
    for a, b in zip(track, track[1:]):
        if a["t"] <= t <= b["t"]:
            w = (t - a["t"]) / (b["t"] - a["t"]) if b["t"] > a["t"] else 0.0
            return tuple(a[k] + w * (b[k] - a[k]) for k in ("lat", "lon", "alt", "trk"))
    return None


def sim_pos_at(client, ts_us):
    """The sim plane's ECEF position nearest to ts_us (or None if not there yet)."""
    try:
        ts, vals = client.time_series("bdx.world_pos", ts_us - 50_000, ts_us + 50_000)
    except RuntimeError:
        return None
    if len(ts) == 0:
        return None
    i = int(np.argmin(np.abs(np.asarray(ts) - ts_us)))
    return np.asarray(vals[i][4:7], dtype=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("csv")
    ap.add_argument("--callsign", default="ACA7043")
    ap.add_argument("--seconds", type=float, default=120)
    ap.add_argument("--horizon", type=int, default=30, help="which sim_compare file to pick from")
    a = ap.parse_args()

    tracks = load(Path(a.csv).resolve())
    icao, t0 = pick_start(a.callsign, a.horizon)
    track = [p for p in tracks[icao] if t0 - 1 <= p["t"] <= t0 + a.seconds + 15]
    p0 = track[0]
    tas = min(p0["gs"], 225.0)
    print(f"{a.callsign} ({icao}) from t0={t0:.0f}: alt {p0['alt']:.0f} m, "
          f"gs {p0['gs']:.1f} m/s, track {p0['trk']:.1f} deg (sim TAS {tas:.1f})")

    # 1. Start the sim at the real plane's conditions; its log goes to a file.
    env = {**os.environ,
           "ELODIN_BDX_PACKAGE": str(SIM / "model" / "ceras_package"),
           "ELODIN_RC_JET_ALTITUDE_M": f"{p0['alt']:.1f}",
           "ELODIN_RC_JET_SPEED_MPS": f"{tas:.2f}",
           "ELODIN_RC_JET_HEADING_DEG": f"{p0['trk']:.2f}",
           "ELODIN_RC_JET_NO_CONTROLLER": "1",
           "ELODIN_ASSETS_DIR": str(Path.home() / "elodin-src" / "assets")}
    log = open(ROOT / "data" / "replay_sim.log", "w")
    sim = subprocess.Popen(["elodin", "run", "main.py"], cwd=SIM, env=env,
                           stdout=log, stderr=subprocess.STDOUT)
    print("sim starting (log: data/replay_sim.log) ...")

    try:
        # 2. Connect the db-client way and wait for the sim plane's first position.
        client = None
        for _ in range(90):
            if sim.poll() is not None:
                sys.exit("sim exited early -- see data/replay_sim.log")
            try:
                client = edb.Client.connect(ADDR)
                start = client.earliest_timestamp()
                ts, vals = client.time_series("bdx.world_pos", start, time.time_ns() // 1000)
                if len(ts):
                    break
            except Exception:
                pass
            time.sleep(1)
        else:
            sys.exit("timed out waiting for the sim")
        sim_t0_us = int(ts[0])
        sim_p0 = np.asarray(vals[0][4:7], dtype=float)
        lat_r, lon_r = math.radians(SITE_LAT), math.radians(SITE_LON)
        E, N, U = np.asarray(enu_basis(lat_r, lon_r), dtype=float)
        print("connected; streaming the real track as adsb.world_pos")

        pos_w = client.table_writer(
            {"adsb.world_pos": edb.f64[7].labeled("q0", "q1", "q2", "q3", "x", "y", "z")})
        gap_w = client.table_writer({"compare.gap_m": edb.f64})

        # 3. Stream: past samples are back-filled at once, then it keeps pace live.
        step = 0.1
        for k in range(int(a.seconds / step) + 1):
            t_rel = k * step
            real = real_at(track, t0 + t_rel)
            if real is None:
                print(f"real track ends at +{t_rel:.0f} s")
                break
            lat, lon, alt, trk = real
            de = math.radians(lon - p0["lon"]) * R * math.cos(math.radians(p0["lat"]))
            dn = math.radians(lat - p0["lat"]) * R
            pos = sim_p0 + de * E + dn * N + (alt - p0["alt"]) * U
            quat = quaternion_xyzw_from_matrix(level_attitude_ecef(lat_r, lon_r, trk))
            ts_us = sim_t0_us + int(t_rel * 1e6)
            wait = ts_us / 1e6 - time.time()
            if wait > 0:
                time.sleep(wait)
            pos_w.write(timestamp_us=ts_us,
                        values={"adsb.world_pos": [*map(float, quat), *map(float, pos)]})
            if k % int(1 / step) == 0:
                sp = sim_pos_at(client, ts_us)
                if sp is not None:
                    gap = float(np.linalg.norm(pos - sp))
                    gap_w.write(timestamp_us=ts_us, values={"compare.gap_m": gap})
                    if k % int(10 / step) == 0:
                        print(f"  t=+{t_rel:4.0f} s  real-vs-sim gap = {gap:6.0f} m")
        pos_w.close()
        gap_w.close()
        print("\nReplay done. Sim still running for the editor -- press Ctrl+C to stop.")
        while sim.poll() is None:
            time.sleep(1)
    except KeyboardInterrupt:
        print("\nstopping")
    finally:
        if sim.poll() is None:
            sim.terminate()
            try:
                sim.wait(timeout=10)
            except subprocess.TimeoutExpired:
                sim.kill()


if __name__ == "__main__":
    main()
