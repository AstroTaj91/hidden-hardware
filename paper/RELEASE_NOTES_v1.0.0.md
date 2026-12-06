**Hidden Hardware v1.0.0** accompanies the preprint *How far back can a lost rocket stage be traced? A pre-registered injection-recovery map, and an open pipeline for testing near-Earth objects against launch records* (Taj Sarin, Tempus Innovation Corp.). The PDF is in `paper/` and attached here.

**What it shows (T2, simulation):**
- With the sunlight-pressure term fitted to 10 %, synthetic stages trace back to launch day 15–30 and 30–67 years later:
  - multi-year arcs: 10/10 and 13/15;
  - one-year arcs: 9/10 and 11/15.
- Gravity-only back-tracing fails for long arcs.
- 0 false matches on 1,190 random dates.
- JPL's close-approach table shows no excess of launch-date matches with GCAT departures (p = 0.39).
- A separately written integrator reproduced every key cell within one object. The pre-registered T3 check still failed its control criterion on compute timeouts, so results are labelled T2.

**What it does not show:** no rocket stage has been identified in the catalogue, and the method proof on real known stages met 1 of 3 targets.

**Pre-registration:** PROTOCOL.md, amendments A0–A11. Run IDs and results branches are listed in the README and MISSION.md.

**Credits:**
- GCAT by Jonathan McDowell.
- Find_Orb, sat_id and pseudo-MPECs by Bill Gray.
- JPL SBDB, CAD and DE440.
- REBOUND (Rein & Liu) and ASSIST (Holman et al.).
- Prior work by Battle et al. 2024, Spada 2025, McDowell 2025 and ESA's ASIPS team.

**AI disclosure:** built with Claude (Anthropic) as a research agent under an audited build loop. The author approved every rule and claim.
