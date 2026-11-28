# Elodin ADS-B Trajectory Prediction

Can a physics-based 6-DOF flight sim predict where a real aircraft will be
30 seconds from now more accurately than a data-driven model (~250 m error)?

## Approach
- Adapt Elodin's rc-jet 6-DOF example to a real aircraft
- Pull real flight tracks from public ADS-B data
- Start the sim from each track's real position and velocity, run 30 s ahead
- Replay real tracks next to the sim with Elodin's db-client
- Measure position error at 30 s vs. a straight-line baseline and the ~250 m reference

## Status
Setup complete: Elodin 0.21.0 running on WSL (Ubuntu 24.04) with the editor on Windows.
