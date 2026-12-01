#!/usr/bin/env python3
"""Record ADS-B state vectors from OpenSky for a small box of sky.

Example: python adsb/record.py --minutes 45 --interval 10
Stop early any time with Ctrl+C; everything recorded so far is kept.
"""
import argparse, csv, json, time
from datetime import datetime, timezone
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent.parent
TOKEN_URL = ("https://auth.opensky-network.org/auth/realms/opensky-network"
             "/protocol/openid-connect/token")
STATES_URL = "https://opensky-network.org/api/states/all"
FIELDS = ["icao24", "callsign", "origin_country", "time_position", "last_contact",
          "lon", "lat", "baro_alt_m", "on_ground", "velocity_mps", "true_track_deg",
          "vertical_rate_mps", "sensors", "geo_alt_m", "squawk", "spi",
          "position_source", "category"]


class Token:
    """Gets an OAuth2 access token and refreshes it before it expires."""
    def __init__(self, cid, secret):
        self.cid, self.secret, self.value, self.expires = cid, secret, None, 0

    def get(self):
        if time.time() > self.expires - 60:
            r = requests.post(TOKEN_URL, timeout=20, data={
                "grant_type": "client_credentials",
                "client_id": self.cid, "client_secret": self.secret})
            r.raise_for_status()
            j = r.json()
            self.value = j["access_token"]
            self.expires = time.time() + j.get("expires_in", 1800)
        return self.value


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--box", nargs=4, type=float,
                   metavar=("LAMIN", "LOMIN", "LAMAX", "LOMAX"),
                   default=[39.0, -87.5, 41.0, -85.0])  # around Indianapolis
    p.add_argument("--interval", type=float, default=10, help="seconds between polls")
    p.add_argument("--minutes", type=float, default=45, help="how long to record")
    a = p.parse_args()

    creds = json.loads((ROOT / "credentials.json").read_text())
    token = Token(creds.get("clientId") or creds.get("client_id"),
                  creds.get("clientSecret") or creds.get("client_secret"))

    out_dir = ROOT / "data"
    out_dir.mkdir(exist_ok=True)
    out = out_dir / f"states_{datetime.now(timezone.utc):%Y%m%d_%H%M}Z.csv"
    lamin, lomin, lamax, lomax = a.box
    params = dict(lamin=lamin, lomin=lomin, lamax=lamax, lomax=lomax, extended=1)

    seen, rows = set(), 0
    end = time.time() + a.minutes * 60
    print(f"Recording box {a.box} every {a.interval}s for {a.minutes} min -> {out}")
    with out.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["poll_time"] + FIELDS)
        try:
            while time.time() < end:
                t0 = time.time()
                try:
                    r = requests.get(STATES_URL, params=params, timeout=30,
                                     headers={"Authorization": f"Bearer {token.get()}"})
                    if r.status_code == 429:
                        wait = int(r.headers.get("X-Rate-Limit-Retry-After-Seconds", 60))
                        print(f"rate limited; sleeping {wait}s")
                        time.sleep(wait)
                        continue
                    r.raise_for_status()
                    data = r.json()
                    states = data.get("states") or []
                    new = 0
                    for s in states:
                        key = (s[0], s[3])          # same plane + same position time = duplicate
                        if s[3] is None or key in seen:
                            continue
                        seen.add(key)
                        s = list(s) + [None] * (len(FIELDS) - len(s))
                        s[1] = (s[1] or "").strip() # callsigns come padded with spaces
                        s[12] = ""                  # receiver IDs: not needed
                        w.writerow([data["time"]] + s[:len(FIELDS)])
                        new += 1
                    f.flush()
                    rows += new
                    print(f"{datetime.now():%H:%M:%S}  aircraft={len(states):3d}  "
                          f"new_rows={new:3d}  total={rows}  "
                          f"credits_left={r.headers.get('X-Rate-Limit-Remaining', '?')}")
                except requests.RequestException as e:
                    print(f"request failed: {e}")
                time.sleep(max(0, a.interval - (time.time() - t0)))
        except KeyboardInterrupt:
            print("\nStopped early.")
    print(f"Done. {rows} rows saved to {out}")


if __name__ == "__main__":
    main()
