#!/usr/bin/env python3
"""Make the invented recording and arrival paths in sample/.

Nothing here is real: no real aircraft, flights or procedures. The files have the
same format as adsb/record.py and adsb/cifp_extract.py output, so the scripts run
without an OpenSky account or the FAA file.

The planes are chosen to exercise each script:
  - cruise, level and straight, plus one that turns and one that climbs
  - arrivals on published paths that turn, including three paths that share a first
    segment and then split (one straight on, one right, one left)
  - an arrival that matches no path

Usage: python adsb/make_sample.py      (same output every time)
"""
import csv
import json
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "sample"
R = 6371000.0
G = 9.80665
LAT0, LON0 = 39.7173, -86.2944   # same reference point as plan_compare.py
T0 = 1700000000                  # arbitrary start time, not a real recording
POLL, MINUTES = 5, 8
COLUMNS = ["poll_time", "icao24", "callsign", "origin_country", "time_position", "last_contact",
           "lon", "lat", "baro_alt_m", "on_ground", "velocity_mps", "true_track_deg",
           "vertical_rate_mps", "sensors", "geo_alt_m", "squawk", "spi",
           "position_source", "category"]

# Invented arrival paths: metres east and north of the reference point.
FIXES = {
    "SMPAA": (-55000, 12000), "SMPBB": (-20000, 12000), "SMPCC": (12000, 12000),
    "SMPDD": (-12000, -14000), "SMPEE": (-12000, 38000),
    "SMPFF": (50000, -30000), "SMPGG": (22000, -30000), "SMPHH": (22000, 8000),
}
PATHS = {
    "SAMPLE1": ["SMPAA", "SMPBB", "SMPDD"],   # shares SMPAA-SMPBB, then turns right
    "SAMPLE2": ["SMPAA", "SMPBB", "SMPCC"],   # shares SMPAA-SMPBB, then straight on
    "SAMPLE3": ["SMPAA", "SMPBB", "SMPEE"],   # shares SMPAA-SMPBB, then turns left
    "SAMPLE4": ["SMPFF", "SMPGG", "SMPHH"],   # on its own, turns right
}


def latlon(x, y):
    return (LAT0 + math.degrees(y / R),
            LON0 + math.degrees(x / (R * math.cos(math.radians(LAT0)))))


def wrap(d):
    return (d + 180.0) % 360.0 - 180.0


def fly(points, speed, alt, climb, bank, delay=0):
    """One position per second along `points`, turning at a fixed bank angle."""
    x, y = points[0]
    rate = math.degrees(G * math.tan(math.radians(bank)) / speed)
    radius = speed / math.radians(rate)
    hdg = math.degrees(math.atan2(points[1][0] - x, points[1][1] - y)) % 360
    leg, holding, out = 1, False, []
    for t in range(delay, MINUTES * 60 + 1):
        out.append((t, x, y, alt, hdg))
        if leg < len(points) - 1:
            nxt = math.degrees(math.atan2(points[leg + 1][0] - points[leg][0],
                                          points[leg + 1][1] - points[leg][1]))
            lead = radius * math.tan(math.radians(min(abs(wrap(nxt - hdg)), 150)) / 2)
            if math.dist((x, y), points[leg]) <= lead + speed:
                leg += 1
        # Near the last point, hold the heading instead of circling back to it.
        holding = holding or math.dist((x, y), points[-1]) <= 3 * speed
        if not holding:
            want = math.degrees(math.atan2(points[leg][0] - x, points[leg][1] - y))
            hdg = (hdg + max(-rate, min(rate, wrap(want - hdg)))) % 360
        x += speed * math.sin(math.radians(hdg))
        y += speed * math.cos(math.radians(hdg))
        alt += climb
    return out


def planes():
    p = {n: [FIXES[f] for f in fixes] for n, fixes in PATHS.items()}
    # callsign, points, speed m/s, altitude m, climb m/s, bank deg, start delay s
    return [
        ("TEST01", [(-90000, 40000), (90000, 52000)], 232, 10600, 0, 20, 0),
        ("TEST02", [(80000, 60000), (-80000, 20000)], 221, 11200, 0, 20, 0),
        ("TEST03", [(-20000, -90000), (5000, 90000)], 240, 9900, 0, 20, 0),
        ("TEST04", [(-80000, -50000), (-10000, -50000), (50000, -5000)], 228, 10900, 0, 15, 0),
        ("TEST05", [(5000, 5000), (90000, 60000)], 190, 5200, 9, 20, 0),
        ("TEST11", p["SAMPLE1"], 128, 4200, -4, 23, 0),
        ("TEST12", p["SAMPLE1"], 120, 4300, -4, 21, 60),
        ("TEST13", p["SAMPLE2"], 131, 4400, -4, 22, 30),
        ("TEST14", p["SAMPLE2"], 124, 4500, -4, 22, 95),
        ("TEST15", p["SAMPLE3"], 126, 4100, -4, 22, 120),
        ("TEST16", p["SAMPLE4"], 118, 3600, -4, 24, 0),
        ("TEST17", p["SAMPLE4"], 122, 3700, -4, 20, 75),
        ("TEST18", [(-30000, -45000), (-5000, -20000), (-20000, 5000)], 115, 3000, -3, 18, 0),
    ]


def main():
    rng = random.Random(1)
    rows = []
    for i, (callsign, points, speed, alt, climb, bank, delay) in enumerate(planes(), 1):
        track = {s[0]: s for s in fly(points, speed, alt, climb, bank, delay)}
        for poll in range(0, MINUTES * 60 + 1, POLL):
            t = poll - rng.randint(0, 2)          # reports are a little older than the poll
            if t not in track:
                continue
            _, x, y, z, hdg = track[t]
            lat, lon = latlon(x + rng.gauss(0, 12), y + rng.gauss(0, 12))
            z = round(z / 7.62) * 7.62            # real altitudes come in 25 ft steps
            rows.append([T0 + poll, f"f0{i:04x}", callsign, "Sample", T0 + t, T0 + t,
                         f"{lon:.4f}", f"{lat:.4f}", f"{z:.2f}", False,
                         f"{speed + rng.gauss(0, 0.6):.2f}", f"{(hdg + rng.gauss(0, 0.3)) % 360:.2f}",
                         f"{climb + rng.gauss(0, 0.2):.2f}", "", f"{z:.2f}", "", False, 0, 0])
    rows.sort(key=lambda r: (r[0], r[1]))

    OUT.mkdir(exist_ok=True)
    with (OUT / "states_sample.csv").open("w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(rows)

    paths = []
    for name, fixes in PATHS.items():
        pts = []
        for f in fixes:
            lat, lon = latlon(*FIXES[f])
            pts.append({"fix": f, "lat": round(lat, 6), "lon": round(lon, 6), "pt": "TF", "alt_ft": None})
        paths.append({"kind": "STAR", "proc": name, "name": f"{name} {fixes[0]}->{fixes[-1]}", "fixes": pts})
    (OUT / "procedures_sample.json").write_text(json.dumps(paths, indent=1) + "\n", newline="\n")
    print(f"{len(rows)} invented reports from {len(planes())} planes, {len(paths)} paths -> {OUT}")


if __name__ == "__main__":
    main()
