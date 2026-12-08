# Hidden Hardware

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24915154.svg)](https://doi.org/10.5281/zenodo.24915154)

**OPERATION ZEUS, Mission 11.** Are some "asteroids" in today's catalogue really spent rocket stages or
dead spacecraft? This repo sweeps the near-Earth asteroid catalogue against the historical record of escape
launches, to find out.

Author: Taj Sarin, Tempus Innovation Corp. Built with Claude (Anthropic). Code MIT; data products CC BY 4.0.

**Status (7 Dec 2026): release v1.0.0 with preprint version 1.** No rocket stage has been identified in the
catalogue. The release reports a pre-registered map of how far back a launch can be traced (label T2). Rules
are in [PROTOCOL.md](PROTOCOL.md), amendments A0–A11; the plan and run log are in [MISSION.md](MISSION.md).

## Paper
Sarin, T. 2026, *How far back can a lost rocket stage be traced? A pre-registered injection-recovery map, and
an open pipeline for testing near-Earth objects against launch records*, preprint version 1:
[paper/Sarin2026_hidden_hardware_v1.pdf](paper/Sarin2026_hidden_hardware_v1.pdf). Figures in
[paper/figures](paper/figures). Zenodo: [doi:10.5281/zenodo.24915551](https://doi.org/10.5281/zenodo.24915551)
(all versions: [10.5281/zenodo.24915550](https://doi.org/10.5281/zenodo.24915550)).

**In short (T2, simulation):**
- With the sunlight-pressure term fitted to 10 %, 10/10 and 13/15 synthetic stages with multi-year arcs, and
  9/10 and 11/15 with one-year arcs, trace back to launch day 15–30 and 30–67 years later.
- Gravity-only back-tracing fails for long arcs.
- 0 false matches on 1,190 random dates.
- The JPL close-approach table shows no excess of launch-date matches (p = 0.39).
- A separately written integrator reproduced every key cell within one object, but the pre-registered T3 check
  failed its control criterion on compute timeouts, so the results stay at T2.

Results branches: envelope-results-47564761592 (A2), envelope-results-47573673458 (A8),
t3-final-47661868965 (second integrator). Software DOI for release v1.0.0:
[doi:10.5281/zenodo.24915155](https://doi.org/10.5281/zenodo.24915155) (all versions:
[10.5281/zenodo.24915154](https://doi.org/10.5281/zenodo.24915154)).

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
Find_Orb, sat_id and pseudo-MPECs; REBOUND and REBOUNDx (Rein & Liu 2012); ASSIST (Holman et al. 2023) with
JPL DE440 (Park et al. 2021) and sb441-n16; SciPy and jplephem for the independent integrator; JPL DE421 via
the skyfield-data package.
Prior work: Battle et al. 2024 (2020 SO), Hibberd 2025, ESA ASIPS, and the 2005 VL1 papers (see MISSION.md).
