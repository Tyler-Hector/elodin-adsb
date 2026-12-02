# Elodin ADS-B Trajectory Prediction

Can a physics-based 6-DOF flight sim predict where a real airliner will be 30 seconds from now? This repo tests that with [Elodin](https://github.com/elodin-sys/elodin): it flies an A320-class model from real ADS-B starting states and compares the result against where the plane actually went, and against a simple straight-line guess.

## Results so far

30 s ahead, A320 family (A319/A320/A321/neo) in cruise, 106 tests from two OpenSky recordings around Indianapolis:

| Method | Median horizontal miss (run 1 / run 2) |
|---|---|
| 6-DOF sim, hands-off | 84 m / 77 m |
| Straight line (dead reckoning) | 81 m / 73 m |

Vertical median miss is about 9 m for both.

**Takeaway:** in cruise the hands-off sim basically ties a straight line. The big misses are shared by both methods and come from turns the sim can't know about. Example: ACA7043 turned about 8°, and the sim was ~440 m off at 30 s and ~3 km off at 2 min.

"Cruise" here means: above 9,000 m, ground speed above 180 m/s, and vertical rate under 2.5 m/s at the start point. Start points are taken every 60 s along each plane's track.

## How it works

- `sim/`: Elodin's rc-jet 6-DOF example, adapted to fly the CeRAS CSR-01 (A320-class) aero/propulsion package. The RC controller can be turned off with `ELODIN_RC_JET_NO_CONTROLLER=1` so the jet flies hands-off in trim.
- `adsb/record.py`: records live state vectors from the OpenSky Network API to a CSV.
- `adsb/baseline.py`: straight-line baseline. Predicts 30 s ahead from speed, track and vertical rate, and scores it against the real track.
- `adsb/sim_compare.py`: for the same start points, runs the 6-DOF sim from the real altitude, speed and track and scores both methods.
- `adsb/replay.py`: starts a live sim and uses Elodin's db-client to stream the real track into it as `adsb.world_pos`, so the real plane and the sim plane fly side by side in the editor. Also writes the distance between them as `compare.gap_m`.

## Setup

Tested on Windows with WSL2 (Ubuntu 24.04) and Elodin v0.21.0. The sim runs in Ubuntu; the editor runs on Windows.

1. Install the Elodin CLI and editor (v0.21.0), and clone the [Elodin repo](https://github.com/elodin-sys/elodin) to `~/elodin-src` for its 3D assets.
2. Clone this repo and set up Python:
   ```bash
   git clone https://github.com/Tyler-Hector/elodin-adsb.git ~/elodin-adsb
   cd ~/elodin-adsb
   python3 -m venv .venv
   source .venv/bin/activate
   pip install elodin requests numpy
   ```
3. OpenSky API credentials: create an API client in your OpenSky account and save it as `credentials.json` in the repo root:
   ```json
   {"clientId": "...", "clientSecret": "..."}
   ```
   This file is in `.gitignore`. Never commit it.
4. Aircraft types: download the aircraft database CSV from OpenSky's Datasets page (OpenSky Metadata Datasets) and save it as `data/aircraft_db.csv`. It's used to find A320-family planes.

## Usage

```bash
# Record ~45 min of traffic (default box is around Indianapolis; change with --box LAMIN LOMIN LAMAX LOMAX)
python adsb/record.py --minutes 45 --interval 10

# Straight-line baseline
python adsb/baseline.py data/states_<timestamp>.csv

# 6-DOF sim vs straight line on the same start points
python adsb/sim_compare.py data/states_<timestamp>.csv

# Watch one real track next to the live sim
python adsb/replay.py data/states_<timestamp>.csv --callsign ACA7043 --seconds 120
# then, in a Windows terminal:
elodin.exe editor 127.0.0.1:2240
```

Run any script with `--help` to see its options.

To fly the CeRAS jet on its own: `./sim/run_ceras.sh`

### WSL networking note

If the editor on Windows can't connect to the sim in WSL, turn on mirrored networking by creating `C:\Users\<you>\.wslconfig` with:

```
[wsl2]
networkingMode=mirrored
```

Then run `wsl --shutdown`, reopen Ubuntu, and connect the editor to `127.0.0.1:2240`.

## Things found along the way

- The rc-jet RC controller holds throttle at ~21%, so the airliner slowly sinks. Fixed by making the controller optional.
- The CeRAS cruise trim table tops out right at Mach 0.78. Jet-stream ground speeds above that are handled by capping sim airspeed and adding the tailwind back along the track.
- `Exec.history()` row 0 is all zeros (recorded before the first tick), so it's skipped.
- db-client in headless mode hit an "Already borrowed" error on v0.21.0, so the replay runs against a live `elodin run`.
- OpenSky's aircraft metadata API returns 410 Gone; the aircraft database CSV is used instead. OpenSky positions use whole-second timestamps, which adds noticeable position noise at cruise speed.

## Next steps

- Turn-aware start: estimate turn rate from the last few ADS-B points and start the sim already banked.
- Test climbs and descents, not just cruise.

## Credits

- [Elodin](https://github.com/elodin-sys/elodin) and its rc-jet example
- CeRAS CSR-01 reference aircraft (RWTH Aachen)
- ADS-B data from [The OpenSky Network](https://opensky-network.org)
