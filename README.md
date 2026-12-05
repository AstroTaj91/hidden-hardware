# Hidden Hardware

**OPERATION ZEUS, Mission 11.** Are some "asteroids" in today's catalogue really spent rocket stages or
dead spacecraft? This repo sweeps the near-Earth asteroid catalogue against the historical record of escape
launches, to find out.

Author: Taj Sarin, Tempus Innovation Corp. Built with Claude (Anthropic). Code MIT; data products CC BY 4.0.

**Status (5 Dec 2026): work in progress. Nothing here is a claim yet.** Pre-registered rules are in
[PROTOCOL.md](PROTOCOL.md) and the plan and run log are in [MISSION.md](MISSION.md).

## How it works
1. **Screen (T1):** JPL's close-approach table since 1957 is matched against every object that left Earth for
   orbit around the Sun (GCAT heliocentric register, J. McDowell, CC BY 4.0), with a null test on shifted
   launch calendars (`python -m hh.t1_screen`).
2. **Departure test (T2):** for each lead, the orbit and its covariance clones are integrated back with a full
   N-body model (REBOUND, JPL DE421 starting states). A real stage must have been at Earth on launch day
   (`python -m hh.t2_departure`).
3. **Method proof:** known artificial objects (2018 CN41 = Tesla Roadster, 2022 UQ1 = Lucy's Centaur,
   2020 SO = Surveyor 2's Centaur) are traced back blind (`python -m hh.approaches`).
4. **Track B:** known-artificial objects with unknown launches (2018 AV2, 2023 NM), with sunlight pressure
   (REBOUNDx) (`python -m hh.track_b`).
5. **Check:** our integrator reproduces JPL close approaches (`python -m hh.check_cad <designations>`).

## Credits
JPL SBDB and close-approach APIs; the Minor Planet Center (MPECs); GCAT by Jonathan McDowell; Bill Gray's
Find_Orb and pseudo-MPECs; REBOUND and REBOUNDx; JPL DE421 via the skyfield-data package.
Prior work: Battle et al. 2024 (2020 SO), Hibberd 2025, ESA ASIPS, and the 2005 VL1 papers (see MISSION.md).
