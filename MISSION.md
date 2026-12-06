# Mission 11: Hidden Hardware (the rocket stage hunt)

**Plan of attack.** Author: Taj Sarin, Tempus Innovation Corp. Prepared with Claude (Anthropic).
**Date:** 5 December 2026, Da Nang.
**Status:** loop steps 1 to 5 done, identifiability gate run (provisional). **Waiting on Taj's go to start Phase 0.**
**Trust level of everything here:** T0/T1 (literature survey and a quick look at live catalogue data). Nothing is claimed.

---

## 0. The idea in plain language

Since 1959, a few hundred rockets and probes have been thrown out of Earth's orbit into orbit around the Sun. Most of the upper stages that did this were never tracked again. Their orbits around the Sun look a lot like Earth's, so every few years one drifts back past us. When a sky survey spots one, it looks exactly like a small asteroid. So some of the "asteroids" in today's catalogue are probably old rocket stages that nobody has recognised.

It has happened before, always one object at a time and usually by luck: 2020 SO turned out to be the Surveyor 2 Centaur stage from 1966, and in January 2025 the Tesla Roadster was designated as asteroid 2018 CN41 and then deleted within a day.

**Our mission:** sweep the *whole* existing catalogue, not one object at a time, and find which "asteroids" are really human hardware, and which launch each one came from.

**Two fingerprints give a stage away:**

1. **It came from Earth on launch day.** Run its orbit backward in time, and a stage should arrive back at Earth, slowly, within days of a known launch.
2. **It is light and hollow.** Sunlight pushes on everything. A rock barely notices, but an empty rocket stage has a lot of surface for very little mass, so sunlight measurably bends its orbit. This shows up as the **area-to-mass ratio (A/m)**.

Short glossary:
- **Non-gravitational terms A1, A2, A3:** extra pushes added to an orbit fit. A1 points away from the Sun, and sunlight pressure shows up there.
- **Arc:** how long an object has been tracked. A longer arc gives a better orbit.
- **Backward integration:** running the orbit back in time on a computer, with the planets' gravity.
- **Clones:** many slightly different copies of the orbit, spread by its uncertainty, used to see how sure a backward run is.
- **GCAT:** Jonathan McDowell's public catalogue of every launch, with a separate register of objects in orbit around the Sun (hcocat).

---

## 1. What is known (baseline)

### 1.1 Documented cases

| Designation | What it really is | How it was found | Status now |
|---|---|---|---|
| J002E3 (2002) | Apollo 12 S-IVB stage (tentative) | Spectrum (paint), backward run to 1971 | Kept its temporary label only |
| 2020 SO | Surveyor 2 Centaur D stage (1966) | Orbit match by Paul Chodas (JPL), sunlight push, stainless-steel spectrum (Battle et al. 2024, PSJ 5, 96) | Deleted by the MPC, MPEC 2021-D62 |
| 2018 CN41 | Tesla Roadster / Falcon Heavy stage (2018) | Orbit match | Announced MPEC 2025-A38, deleted by MPEC 2025-A49 |
| 2022 UQ1 | Lucy mission's Centaur stage | Bill Gray and Davide Farnocchia | Deleted |
| 2007 VN84 | Rosetta spacecraft (Earth flyby) | Trajectory match (D. Denisenko) | Retracted, MPEC 2007-V70 |
| 2010 KQ | Likely a rocket stage; Luna 23's Proton fourth stage was suggested (R. Miles, JBAA 121, 350) | Rocket-like infrared spectrum, Earth approach in early 1975 | **Not in JPL's catalogue today (checked)** |
| 2013 QW1 | Space junk, possibly a booster stage (2010-050B) | Spectrum | Removed from ESA's list |
| WE0913A (2022) | Chang'e 5-T1 Long March 3C stage | Backward run to its 2014 launch, spectrum | Was never designated (on the NEOCP only); PSJ paper |
| WT1190F (2015) | Probably the Lunar Prospector translunar stage (unconfirmed) | Very low density | Burned up over Sri Lanka |
| **2018 AV2** | **Artificial, launch unknown.** "Snoopy" (Apollo 10 lunar module) was suggested and then dropped by Gray | Gray's fit: A/m = 0.0145 ± 0.0009 m²/kg | Not in JPL's catalogue (checked); **an unsolved case** |
| **2023 NM** | **Artificial, launch unknown** | Gray's fit: A/m = 0.0116 ± 0.0003 m²/kg | Retracted; **unsolved** |
| 6Q0B44E, XL8D89E | Artificial, unknown | Very low density | Never asteroids; **unsolved** |

Sources: Battle et al. 2024 (doi:10.3847/PSJ/ad3078); the WE0913A PSJ paper (doi:10.3847/PSJ/acffb8); Gray's pages projectpluto.com/pluto/mpecs/2018av2.htm and .../2023nm.htm; Wikipedia pages for J002E3, 2020 SO, 2018 CN41, 2022 UQ1, 2010 KQ, 6Q0B44E; ESA's 2013 QW1 page.

### 1.2 Contested claims (useful as test cases, not as known answers)

- **2005 VL1 as Venera 2:** proposed by Loeb & Cloete (arXiv:2503.03552) and **rejected by Jonathan McDowell** (arXiv:2503.07972, "2005 VL1 is not Venera-2") and by Spada (arXiv:2503.09137). **Correction:** our 1 December candidate note (claude/Candidate_Areas_Dec2026.md) stated this match as fact. It is disputed.
- **2016 GW221 as Zond 1:** a proposal in Loeb & Cloete; not tested.
- **2010 VL65 as Venera 12:** Hibberd 2025 (arXiv:2506.09478), the strongest of three pairings he proposes between "dark comets" and Venera probes. Note: JPL lists 2010 VL65 with a **5-day arc** (checked), so its orbit, and any pairing, is very uncertain.
- **2025 PN7 as Zond 1:** an informal suggestion (Loeb, blog post); not tested.

### 1.3 Who is already working near this

- **ESA's ASIPS** (ArtSat Information Provision Service, built by Deimos for ESA; SDC9 paper 74, April 2025): checks **new** detections on the confirmation page against known artificial objects. It looks forward, not back at the existing catalogue.
- **Bill Gray (Project Pluto):** sat_id matches new detections to tracked satellites; he publishes "pseudo-MPECs" with fitted A/m for odd objects. He also works one object at a time.
- **The MPC:** removes artificial astrometry it recognises; artificial-satellite observations go to the DASO circulars. MPC's director has said a central repository of artificial objects "has yet to materialize" (The Register, 27 Jan 2025).
- **Arizona group (Battle, Reddy, Campbell):** physical characterisation (spectra, light curves) of individual objects. They are the natural follow-up partners if we find a candidate.
- **Population models** (Jedicke, Fedorets, Granvik): treat artificial objects as contamination of minimoon statistics, and do not identify them.

### 1.4 What the live catalogue shows (checked 5 Dec 2026, JPL SBDB API)

- **1,714** near-Earth asteroids sit on Earth-like orbits (a 0.85–1.15 au, e < 0.2, i < 12°). **1,126** of them have arcs under 30 days and **280** have arcs of a year or more.
- **Only 23 asteroids in the whole JPL catalogue have a fitted A1 (sunlight push).** So JPL's stored fits cannot screen the catalogue. **We must refit orbits ourselves from the raw observations, with a sunlight term.** This is the core of the build.
- Confirmed artificial objects are **deleted** from the catalogue (2020 SO, 2018 CN41, 2022 UQ1, 2018 AV2, 2023 NM, 2010 KQ are all gone). The ones still in there are the ones nobody has recognised.
- **The separation looks large:** the strongest sunlight pushes on Earth-like natural objects (2006 RH120, 2020 CD3, 2020 GE, 2015 TC25) give A/m of about 0.0005–0.0006 m²/kg, while known junk gives 0.01–0.015 m²/kg. That is a factor of about 20. (Conversion: A1 of 2.95e-10 au/d² ≈ A/m of 0.001 m²/kg for reflectivity 1.3; our arithmetic.)
- The MPC observations API works from the workspace (it returns full ADES astrometry, including an `artsat` flag). It returned an error for 2020 SO (deleted), so deleted objects' astrometry must come from MPECs, Gray's pages or DASO.

---

## 2. Gaps

1. **No catalogue-wide sweep has been published.** Every identification so far is one object, usually after someone noticed something odd.
2. **No retroactive check.** Screening (ASIPS, sat_id, the MPC) happens when an object is discovered. Objects found with a few days of data in 2005–2020 could not be checked then; many now have years of data and could be.
3. **Sunlight-push fits are missing for almost everything.** 23 of about 43,000 near-Earth asteroids have A1 in JPL's catalogue.
4. **Nobody has joined the full launch record (GCAT hcocat) to the full asteroid catalogue.** Hibberd 2025 tested one class of objects (dark comets) against one programme (Venera), using an orbit-similarity number rather than a backward run.
5. **Unsolved cases sit in the open:** 2018 AV2, 2023 NM, 6Q0B44E and XL8D89E are known to be artificial, but nobody knows which launch they came from.
6. **No public registry** of artificial objects in orbit around the Sun, matched to asteroid designations.

---

## 3. The niche and the one question

**Niche:** the overlap nobody owns. Space-debris people hold the launch records, asteroid people hold the orbit catalogue, and the join between them is now a laptop-scale computation.

**The one question:**

> Which objects in today's asteroid catalogue are actually rocket stages or spacecraft? For each one, which launch did it come from? Evidence: a backward-run return to Earth within days of a catalogued escape launch, **and** a sunlight push too large for a natural rock.

**What counts as a discovery:** at least one object still carried as a natural asteroid that passes every gate in section 5, with a launch match whose chance probability (from the null test) is under 1%. Its fitted A/m must also be at least about 0.003 m²/kg, or a spectrum must confirm it.

**Three tracks, run in this order of risk:**

- **Track B, cold cases (lowest risk, quick win):** name the launch for the known-artificial unsolved objects (2018 AV2, 2023 NM, 6Q0B44E, XL8D89E, 2010 KQ's suggested Luna 23 link, WT1190F). Then referee the contested claims (2005 VL1, 2016 GW221, 2010 VL65, 2025 PN7) neutrally, with numbers.
- **Track A, the sweep (main discovery):** all near-Earth asteroids with Earth-like orbits and arcs long enough to fit a sunlight term, refit and run backward against the whole launch record.
- **Track C, lost hardware (stretch):** predict where known lost stages are now (Apollo 8–11 S-IVBs and others in GCAT's heliocentric register) and search the MPC's **Isolated Tracklet File** (unlinked detections, reachable from the workspace) for them. High impact if it hits, low odds. Only after A and B.

---

## 4. Novelty check (novelty-sentinel, 5 Dec 2026)

**Claim tested:** a catalogue-wide sweep that matches backward-run Earth departures of catalogued asteroids against the historical launch record, with sunlight-push A/m as a second discriminator.

**Verdict: PARTIAL OVERLAP.** No catalogue-wide sweep was found. Closest work:

| Paper or tool | Overlap (1–5) | What it did | What it did not do |
|---|---|---|---|
| Hibberd 2025, arXiv:2506.09478 | **3** | Tested the "dark comet" class of objects against Venera probes with the Earth Tisserand parameter; proposed 3 pairings | Not the whole catalogue, one launch programme, no backward runs, no A/m |
| ESA ASIPS (SDC9 paper 74, 2025) | 3 | Operational screening of new NEOCP detections against known artificial objects, with SRP orbit fits | Looks forward only; not the existing catalogue; not the launch record |
| Bill Gray: sat_id, pseudo-MPECs | 2–3 | Ongoing identification of new detections; A/m fits for odd objects | One at a time; mostly Earth-orbiting; no published sweep |
| Battle et al. 2024 (2020 SO) | 2 | Backward run, SRP, spectra for one object; frames the catalogue contamination problem | One object |
| Loeb & Cloete 2025; McDowell 2025; Spada 2025 | 2 | One contested object (2005 VL1) | One object |
| Micheli et al. (2009 BD, 2011 MD, 2012 LA) | 2 | A/m from orbit fits for single small asteroids; 2012 LA's possible stage origin discussed | One object each |
| Taylor et al. 2024, ApJ 976, 190 | 1–2 | Population-wide scan of the NEO catalogue for links under non-gravitational forces | Not about artificial objects |

**What is genuinely new:** the whole catalogue against the whole launch record, with our own sunlight-push refits for every long-arc Earth-like object, a measured chance-coincidence rate, and a public registry as output.

**Why unpublished (5b):** reason 3, *nobody has looked yet*, with a real risk of reason 2. Evidence for reason 3: the data sit in two communities with little overlap, ASIPS was built forward-looking, and MPC's director says no central repository exists. Risk of reason 2: Gray or JPL may run informal back-checks and not publish them. **Expert test (honest guess):** "huh, useful" from the asteroid side. Gray or McDowell might say "we check new ones already". That is why the claim is the *retroactive* sweep and the registry, not the screening idea.

**Search log (abridged; full log kept by the search agent, 29 searches):** Firecrawl research index (arXiv), 6 queries plus 2 citation chases; Firecrawl web, 16 queries including Chinese and Russian keywords and a patent query; OpenAlex, 1 query (17 hits); **Google Scholar via Chrome, 2 queries, page 1 each**; full reads of the ASIPS paper and Gray's sat_id pages; abstract reads of arXiv:2506.09478 and 2503.07972.

**Blind spots (must close in Phase 0 before building):** NASA ADS (search page did not render; needs the browser or Taj's ADS key); Semantic Scholar (rate-limited); Scholar beyond page 1 and citation chases of Battle 2024 (8 citers) and Jorgensen 2003; IAA Planetary Defense Conference, ESA NEO and Debris Detection Conference, and AMOS 2023–2026 proceedings; NASA NTRS; the Battle 2024 and Campbell 2023 Arizona theses; McDowell's Jonathan's Space Report; recent pages of the JPL, ESA and Arizona groups.

**Re-check before publishing:** yes, required (and again before any claim goes public).

---

## 5. Identifiability gate (provisional; simulations not yet run)

**Claim with its measurable:** "Catalogued object X is hardware from launch L", measured by (i) the epoch and speed of its backward-run Earth–Moon departure, (ii) its fitted A/m with error bar, (iii) its brightness (H) compared with the hardware's size, and optionally (iv) colours or spectrum and light curve.

| Rival explanation | Group | Discriminator | Size vs error |
|---|---|---|---|
| A natural Earth-like asteroid that happened to pass Earth near a launch date | Natural look-alike | Chance-coincidence rate from the null test (shuffled launch dates; synthetic natural population through the same pipeline); match of the departure direction and speed to the mission's escape | **Unknown until simulated.** This is the main risk |
| Small natural rock with a strong sunlight push (2006 RH120, 2020 CD3, 2020 GE) | Natural look-alike | A/m: natural ≲ 0.0007 vs hardware ≈ 0.01 m²/kg | About 20 times; clear **only** when the A1 error is below about 1e-9 au/d² (long arcs) |
| Lunar ejecta (Kamo'oalewa, 2024 PT5; Mission 9 territory) | Natural look-alike | Departure from the Moon rather than Earth, often before the Space Age; low A/m; rock spectrum | Good with long arcs; departures older than a few decades turn chaotic |
| Outgassing "dark comet" pushes (2005 VL1 class) | Natural look-alike | Direction of the push: sunlight pushes radially (A1 > 0); comet-like pushes often show A2/A3 | Partial; needs A1, A2 and A3 fitted together |
| Orbit-fit artefact (old star-catalogue errors, timing errors, outliers soaking into the push term) | Pipeline | Refit with modern debiasing and outlier rejection; require ≥ 3σ and an arc ≥ 1 year | Testable by injection |
| Chaos in the backward run (close Earth passes amplify errors) | Our processing | Clone spread of the departure date must be narrower than the matching window | Measured per object |
| Selection effect (we chose Earth-like orbits, which favour low-speed Earth encounters) | Selection | The null population goes through the same cuts | Built into the null test |
| Our own slips: time scales (UTC vs TDB, the Rubin lesson), frames, launch dates in GCAT given in UTC, stages that actually crashed into the Moon or burned up | Our processing | Unit tests against known cases; the mission records of where each stage ended up | Testable |

**Population or individual:** individual claims only when **two independent fingerprints agree** (launch match plus A/m, or launch match plus spectrum). Short-arc objects can only enter a **candidate list** for telescope follow-up, never a claim.

**Verdict: IDENTIFIABLE WITH A STATED ASSUMPTION** for objects with long arcs. Assumptions: (1) sunlight pressure modelled as a constant A/m ("cannonball"); (2) GCAT's heliocentric register is complete enough that a missing launch is rare. For short arcs: **ONLY A WEAKER CLAIM** (follow-up candidate). The verdict stays provisional until the null-test simulation in Phase 2 runs; envelope-mapper takes the two assumptions.

---

## 6. How we prove the method (before trusting anything)

All pass marks are written into PROTOCOL.md and pushed **before** the runs they govern.

1. **Blind recovery of known cases (real astrometry):** 2020 SO, 2018 CN41, 2022 UQ1 and J002E3, using astrometry from MPECs, Gray's pages or DASO (the MPC API no longer serves deleted objects). With labels hidden, the pipeline must name the right launch as its top match. **Pass mark: at least 3 of 4,** each with a chance probability under 1%. Fewer than 3: stop and fix, or kill.
2. **A/m reproduction:** recover Gray's published A/m for 2018 AV2 (0.0145 ± 0.0009) and 2023 NM (0.0116 ± 0.0003), and JPL's A1 for 2006 RH120 and 2020 CD3, within 2σ.
3. **Injection test (envelope-mapper):** take JPL Horizons ephemerides of real hardware in orbit around the Sun (for example the Tesla Roadster, Horizons ID −143205), sample them at real survey cadence and error levels, and plant them in the pipeline. Measure the recovery rate against arc length. This sets which part of the catalogue we can actually judge.
4. **Null runs:** shuffled launch dates, plus a synthetic natural population on Earth-like orbits, through the identical pipeline. This gives the false-match rate per object, the single most important number.
5. **Plumbing check:** our backward run of 2020 SO must reach Earth in September 1966 (Surveyor 2 launched 20 September 1966).

---

## 7. Kill criteria

- **K1, prior art:** a catalogue-wide sweep appears in the Phase 0 blind-spot searches or the pre-publication re-check. Pivot to Track B and the registry.
- **K2, method proof fails:** fewer than 3 of 4 known cases recovered blind.
- **K3, chance matches too common:** the null test gives a false-match rate per object high enough that real matches can't stand out (pre-registered threshold: we need under 1% chance probability per claimed object). Then only a population-level statement survives.
- **K4, nothing found:** no object passes every gate. Publish as a negative result with a measured limit ("the long-arc Earth-like catalogue contains fewer than N unrecognised stages larger than size S"). Impact 4. Still useful, and still the first such limit as far as we know.
- **K5, already known:** every candidate is already on Gray's, ESA's or the MPC's lists. Reframe as independent confirmation plus the registry.

---

## 8. The plan of attack

Model routing follows zeus-orchestrator: Fable judges (novelty, gate verdicts, claim wording), Sonnet builds, Opus audits code and runs the modelling, Haiku tags bulk lists. Compute runs on GitHub Actions (JPL's ephemeris files are blocked from this workspace but reachable from Actions), with Taj's desktop as backup. **Expected compute cost: $0** (public-repo Actions minutes).

### Phase 0: Gates and setup (days 1–2)
1. Close the novelty blind spots: ADS through the browser (or Taj's ADS key), Scholar pages 2+, citation chases of Battle 2024 and Jorgensen 2003, PDC, the ESA NEO and Debris Detection Conference, AMOS, NTRS, the two Arizona theses, and McDowell's report. Re-issue the verdict.
2. Register a **Kill Swarm prospective forecast** for the main claim *before* any data is analysed (P1 protocol), so this mission also feeds the calibration record.
3. Create the repo (proposed name **AstroTaj91/hidden-hardware**, MIT licence) with PROTOCOL.md holding the pass marks from sections 6 and 7.
4. Write the claim ledger skeleton (PROVED / MEASURED / ASSUMED / UNTESTED).

### Phase 1: Data (days 2–4)
1. **Natural side:** pull every near-Earth asteroid's orbit and covariance from the JPL SBDB API, and the full astrometry for Earth-like-orbit objects from the MPC observations API (both reachable). Use the broad cut (Earth Tisserand parameter close to 3, low encounter speed), not only the a/e/i box.
2. **Artificial side:** GCAT hcocat, lprcat and deepcat (CC BY 4.0; cite "data from GCAT, J. McDowell, planet4589.org/space/gcat"). Build a table of every object sent onto an escape trajectory since 1959 (payloads **and** stages), with launch time, destination and where it is known to have ended up (lunar impact, re-entry, solar orbit).
3. **Known-answer set:** astrometry for the deleted and unsolved cases (MPECs, Gray's pseudo-MPECs, DASO); Horizons ephemerides for hardware JPL tracks.
4. Freeze the input snapshot with checksums, like the Mission 10 provenance file.

### Phase 2: Build and method proof (days 4–9)
1. **Orbit refitter:** least-squares fit of each object's astrometry with gravity from the planets, Moon and big asteroids (REBOUND with ASSIST on JPL DE441), plus A1/A2/A3 or a direct A/m term. Modern star-catalogue debiasing and outlier rejection.
2. **Backward runner:** a few hundred covariance clones per object, back to 1959, logging every slow pass of the Earth–Moon system (date, speed, direction, Moon or Earth).
3. **Launch matcher:** score each pass against every escape launch on date, speed and direction; compute the chance probability from the null runs.
4. Run the method proof in section 6 (blind recovery, A/m reproduction, injection, null runs). **Opus audit of the code (zeus-orchestrator build loop), then the gate decision.** If K2 or K3 trips, stop here and report.

### Phase 3: Track B, cold cases (days 9–12)
Run 2018 AV2, 2023 NM, 6Q0B44E, XL8D89E, 2010 KQ and WT1190F through the full pipeline, then referee 2005 VL1, 2016 GW221, 2010 VL65 and 2025 PN7. Report neutrally with numbers; no verdict beyond what the data identify. This gives an early, credible result even if the sweep finds nothing.

### Phase 4: Track A, the sweep (days 12–18)
1. Refit every Earth-like object with an arc long enough for the sunlight term (starting from the 280 with arcs over a year; the injection test sets the real cutoff).
2. Backward runs and launch matching for all of them.
3. Rank candidates; apply every gate in section 5. Due-diligence on anything that passes (two independent reproductions, every place it could already be known, kill attempts).

### Phase 5: Independent check, T3 (days 18–22)
1. **Second orbit fit with a different tool:** Bill Gray's open-source Find_Orb (credit him) or OpenOrb.
2. **Second backward run with a different integrator:** JPL Horizons with our fitted elements and its user-set area-to-mass parameter (wording: "reproduced with JPL Horizons", never "verified by JPL"), and/or NASA's open-source GMAT with solar radiation pressure.
3. **Physical check if observable:** if a candidate is bright enough in 2027, ask for colours or a spectrum (the Arizona group, or the amateur networks that observed 2020 SO). Optional for the preprint, needed for a confident identification.

### Phase 6: Publish and share (days 22–28)
1. Zenodo preprint with code, data, search log and claim ledger. Disclose AI help (Claude, Anthropic). Credit GCAT, Gray, the MPC, JPL, Battle et al., Hibberd and the 2005 VL1 authors plainly.
2. **Hidden Hardware Registry:** a public web page (Vercel) and a Zenodo dataset listing every catalogued object we checked, with its verdict and evidence. This is the lasting contribution and the thing people will link to.
3. RNAAS note if the score holds at 6 or more (no fee).
4. **With Taj's go only:** send the candidates to Bill Gray and the MPC, and give Jonathan McDowell a courtesy note on the GCAT matches. LinkedIn post with a graphic, mentioning Zeus lightly.

**Track C (lost Apollo-era stages against the Isolated Tracklet File)** gets its own go/no-go after Phase 4.

---

## 9. Impact score

- **6–7** if at least one unrecognised stage is identified and passes T3, plus the registry. That assumes the null test leaves a clean signal, and the identification survives Gray's and McDowell's scrutiny.
- **5–6** for Track B alone (naming the launch of a known-artificial object such as 2018 AV2, with numbers).
- **4** for a clean negative result with a measured limit plus the registry.
- **8** for Track C, if a named Apollo-era stage turns up in unlinked survey detections. Low odds; don't plan on it.

---

## 10. Links to other missions and tools (IP log)

- **Mission 9 (Moon chips):** lunar ejecta is one of this mission's main rivals, and the same backward runner serves both. Worth building once as an **Earth–Moon origin classifier** (launch hardware, lunar ejecta, or natural), which is a publishable tool in its own right.
- **Sarin Engine:** same ephemeris handling (DE442/DE441 through SPICE), same GMAT habits.
- **Mission 3 (oddrocks):** the Rubin alert stream is where future stages will be found; the registry can feed it.
- **Kill Swarm:** a prospective forecast is registered in Phase 0.

---

## 11. Decisions Taj needs to make

1. **Go on Phases 0–2** (gates, data and method proof). Nothing goes public and nothing costs money in these phases.
2. **Repo and mission name:** "hidden-hardware" and "Mission 11: Hidden Hardware", or a name you prefer.
3. **Early expert contact:** I recommend a short note to Bill Gray **after** the method proof passes (so we have something real to show), asking whether he already back-checks the catalogue. That is the cheapest way to settle the routine-work risk. Drafted for your approval, never sent without it.
4. **ADS access:** an ADS API key (free) closes the biggest blind spot faster. It would be stored as a GitHub secret; I never see it.

---

## 12. Corrections and housekeeping

- claude/Candidate_Areas_Dec2026.md states "2005 VL1 was matched to the Soviet Venera 2 probe". That claim is disputed (McDowell, arXiv:2503.07972; Spada, arXiv:2503.09137) and should be corrected there.
- Correction to Claude's chat reply of 5 Dec: Hibberd's sample was described as "about 14 dark comets". That number was not checked; the abstract says only "a newly defined class of objects".
- Discovery_Missions.md needs a Mission 11 row once Taj gives the go.

---

## 13. Run log

### 5 Dec 2026 (Da Nang evening): Phase 0 to first results. Taj gave the go at 19:09.

**Forecasts first.** Two Kill Swarm prospective forecasts were registered before any matching (cards in AstroTaj91/kill-swarm cards/p1, commit 119ddf2): the sweep claim (p_kill 0.82, unvalidated) and the 2018 AV2 launch claim (re-run after a ledger push race; the race was fixed in swarm-run.yml). Disclosed on the sweep card: before registering, we had listed JPL's stored A1 values for the 23 asteroids that have them.

**Protocol.** PROTOCOL.md A0–A1 (T1 screen rules and null test) written and committed before the match ran (local commit 307b2c1; copy in project doc claude/Mission_11_PROTOCOL.md).

**Launch record.** GCAT hcocat pulled 5 Dec (998 rows, 646 objects with a usable departure date, 1959–2025).

**T1 screen (JPL close-approach table, 1957–2026, NEOs with v_inf ≤ 5 km/s and dist ≤ 0.05 au; 3,344 approaches, 208 departure-like).** 23 objects matched a departure date under the pre-registered rule. The null test (2,000 shifted launch calendars) gives 20.5 ± 4.0 by chance: **population p = 0.30, no excess.** Three objects had a per-object chance rate under 5%: 2012 EP10 (Voyager 1 / Centaur TC-6, 1977), 2016 FZ13 (ExoMars / Briz-M, 2016) and 2021 WR4 (DART / Falcon 9, 2021).

**Integrator check (T2 plumbing).** Our REBOUND N-body integrator (DE421 starting states; no asteroids or relativity) reproduces JPL's close-approach distances to within about 500 km and 3 minutes for 2011 UD21, 2012 EP10, 2014 WX202 and Kamo'oalewa back to 1977. The only exception is 1991 VG before its deep 1991 encounter (51,000–198,000 km), as expected for chaotic passes. ASSIST could not read DE421 here, so it is not used.

**T2 departure test on the three T1 candidates: all three KILLED.** Of 300 covariance clones each, none came within 75,000 km of Earth on launch day; the closest clone was 1.6 million km (2012 EP10), 3.0 million km (2016 FZ13) and 2.6 million km (2021 WR4). They are natural objects that passed Earth days after a launch. Lesson for the T1 rule: a matching date is not enough; the object must actually have been at Earth at launch time.

**Method proof (nominal MPEC orbits, no covariance available for deleted objects): 2 of 3 tried, J002E3 not yet tried.**
- **2018 CN41 (Tesla Roadster): PASS.** Traced back to 7 Feb 2018 02:24 UTC at 8,325 km from Earth's centre. That is the time of the Falcon Heavy upper stage's third burn, about 6 hours after the 6 Feb 20:45 UTC launch.
- **2022 UQ1 (Lucy's Centaur stage): PASS on the date.** Traced back to 16 Oct 2021 06:00 at 479,000 km, the launch day (09:34 UTC). The distance is large because the orbit comes from a 1-day arc (MPC uncertainty U = 8).
- **2020 SO (Surveyor 2 Centaur): FAIL with the discovery orbit.** The 1-month 2020 arc (MPEC 2020-S78) traced back 54 years gives approaches on 22 Jul 1966 (1.5 million km) and 10 Oct 1966 (359,000 km), not the 20 Sep 1966 launch. The published identification used a longer arc with a sunlight term, which the MPC no longer serves.
- **Pre-registered pass mark (3 of 4) not yet met.** The failure points to the main limit: short-arc orbits cannot be traced back for decades. The sweep can only judge objects whose arcs are long enough, or launches recent enough. Envelope mapping (injection of synthetic hardware) is the next step to measure that limit.

**State of the claim:** no candidate stands. Population: no excess at T1. Method: works for recent launches and well-observed objects; fails on a short arc traced 54 years back.

**Next:** J002E3 and 2018 AV2 (Track B) once their astrometry or orbits are found; envelope mapping by injection; our own orbit refits with a sunlight term from MPC astrometry for every long-arc Earth-like object; an independent code audit (running).

### 5 Dec 2026, later: novelty blind spots re-run (Fable judge)

**Verdict: still PARTIAL OVERLAP. K1 (prior art) not tripped.** Ran: Google Scholar pages 1–3 and cited-by chases (Battle 2024: 8; WE0913A paper: 10; Jorgensen 2003 on J002E3: 17; Loeb & Cloete: 7), OpenAlex citers, ESA NEO and Debris 2023 and SDC9 2025 title scans, NTRS, full reads of Hibberd 2025 and McDowell 2025 and McDowell's 2019 IISL paper. **Not run: NASA ADS** (human-verification wall), AMOS, PDC abstract books, Arizona thesis tables of contents, MPML threads.

New facts for the plan:
- **Hibberd 2025** tested 6 dark comets against 17 Venera/Zond probes using the Earth Tisserand parameter. He proposed 2016 NJ33 = Venera 3, 2006 RH120 = Venera 6 and 2010 VL65 = Venera 12 (Blok-L stages). He did no backward integration, no A/m and no null test. All three go on Track B's referee list. 2016 NJ33 is one of the 23 asteroids with a JPL A1 fit (3.3σ).
- **1998 KY26 = Phobos 1** was proposed in 2026 (Hibberd, Crowl, Gómez de Olea & Loeb; arXiv:2606.01288, 2609.24283) and rebutted (arXiv:2611.39768). Add it to Track B. Loeb's reply on 2005 VL1 is arXiv:2503.09668.
- **McDowell 2025 (RNAAS)** counts 345 heliocentric objects in GCAT and calls a search reasonable, but does none. McDowell 2019 (IISL) describes only a small unfunded effort, with no formal link between asteroid observers and the space-tracking side.
- **Routine-work risk, sharper now.** After the Tesla case (Jan 2025), MPC's Payne said the MPC is working with JPL on a system to filter artificial objects outside Earth orbit from its database. Nothing about it has been published. It would most likely match known ephemerides, not trace lost stages back, but it could pre-empt part of the registry. Ask Gray and the MPC before publishing.
- MPC newsletter, Sep 2026: NEOCP object Sar2901 is held undesignated as possibly artificial.

### 5 Dec 2026, evening: independent code audit, fixes, corrected numbers, Track B

**Audit (fresh Opus agent, 19 tests in tests/test_audit.py): 9 defects proven, all fixed; 2 run-log claims corrected.** After the fixes: 17 pass, 2 marked as known limits (strict xfail, reasons below).
- **Fixed: GCAT dates were read in local time (+07, Da Nang), not UTC.** Every departure was 7 h early. **Fixed: the departure date per object** now follows PROTOCOL A1 exactly (earliest day-parseable SDate, else LDate). **Fixed: the match window's upper edge** is now inclusive, as A1 says. **Fixed: T2 launch times** are now true UTC. **Fixed: the integrator** now also runs forward over any window that lies after the orbit epoch. **Fixed: T2 no longer reports a window edge as the close approach**, and `approaches()` now finds minima at the first and last samples.
- **Corrected T1 result (UTC, protocol-faithful; replaces the earlier 23 / 20.5 ± 4.0 / p = 0.30):** 22 matched objects against 20.8 ± 4.1 by chance, **p = 0.39, no excess.** Candidates under 5% chance: **2012 EP10 and 2016 FZ13** (2021 WR4 rises above 5%). The result no longer depends on the machine's time zone (checked).
- **Corrected T2:** with true UTC launch times, 0 of 300 clones depart for every lead; the closest are 1.52 (2012 EP10), 2.93 (2016 FZ13) and 2.47 (2021 WR4) million km. Kills hold. Wording: what's shown is that they were **not at Earth at launch**, not that they are natural.
- **Corrected integrator claim:** times match JPL to ≤ 2 min. Distances mostly match within about 500 km, but 2011 UD21's 1978 and 1979 passes differ by 5,254 and 2,376 km. That is well inside JPL's own 3-sigma uncertainty for those passes. Cause: our model has no asteroid perturbers or relativity, and uses DE421 rather than DE441.
- **Corrected method proof: 1 of 3 passes, and that one only as a plumbing check.**
  - **2018 CN41:** closest pass at 02:33 TDB at 7,016 km (finer sampling), 5.8 h after launch. Its MPEC arc starts 1 day after launch, so this is a short backward step, not a long test.
  - **2022 UQ1: FAIL** under our own departure rule. Closest pass 4 h *before* launch at 478,700 km; 485,000 km at launch; a 1983 pass is almost as close (520,000 km).
  - **2020 SO: FAIL** (1-month arc).
  - **K2 stands:** the pass mark (3 of 4 blind) is not met. The sweep may not claim a launch match on a short-arc object.

**Track B, 2018 AV2: KILLED (identifiability).** Gray's Find_Orb orbit (AMR 0.0145 m²/kg) was run with 100 clones and sunlight pressure (REBOUNDx), back to 1957. The nominal orbit's last slow pass is 28 Sep 1986 (2.08 million km, 0.07 km/s). Clone passes inside 0.003 au scatter from 1961 to 1986 (25 of 100 in 1986). No single launch can be named, as Gray's own pseudo-MPEC also says. **Kill Swarm: resolved killed in the ledger** (kill-swarm fd5a899). The registered forecast was p_kill 0.72 with identifiability as the top cause (0.40), the first prospective P1 forecast to resolve, and its top cause was right.

**Where Mission 11 stands:** no candidate stands. No population excess at T1. The method reaches back only as far as an object's arc allows. Next, in order:
1. **Envelope mapping:** plant synthetic stages from real GCAT launches, with realistic survey arcs, and measure how far back each arc length can reach. This sets which part of the catalogue can be judged at all.
2. **The real sweep:** only the long-arc Earth-like objects (280 with arcs over a year), with our own refits including sunlight pressure.
3. **2023 NM and J002E3; refereeing** 2016 NJ33 / Venera 3, 2006 RH120 / Venera 6, 2010 VL65 / Venera 12 and 1998 KY26 / Phobos 1.
4. **Bill Gray email** (draft in Taj's Tempus Gmail, not sent).

### 5 Dec 2026, ~20:30 Da Nang: envelope build exposes an integrator limit (PROTOCOL A3)

The envelope builder (Sonnet) added a zero-error control: the exact truth orbit, traced back through the same pipeline. For departures older than about 10 years the control **missed Earth by 1e4–1e7 km**. The cause is our N-body model: planets started from DE421 at the discovery epoch drift slightly off the true ephemeris over decades, and Earth encounters amplify the error. The auditor's earlier check (Earth 2,765 km off after 54 years) was right but missed this amplification.

- **Consequence:** the T2 kills (2012 EP10, 2016 FZ13, 2021 WR4) and the 2018 AV2 trace are **PROVISIONAL** until re-run on an ephemeris-driven integrator. The 2018 AV2 Kill Swarm resolution stands, because the chaos that kills it is physical and Gray's own analysis agrees, but it will be re-checked.
- **Fix (A3, pre-registered before the full run):**
  - Switch to ASSIST with JPL DE440 plus 16 asteroids, run on GitHub Actions (public repo, free).
  - Start offset 14,960 km.
  - v_inf read as hyperbolic excess.
  - **Control gate:** a run counts only if the zero-error control is recovered for at least 95% of objects.
- Builder round 2 (ASSIST backend, Actions workflows envelope.yml and rerun-t2.yml) under way; an Opus audit follows before any run is trusted.

## 14. Envelope results and follow-ups (6 Dec 2026)
- **Envelope run 47564761592 (commit d9dab3d, ASSIST/DE440, 20 shards):** valid; control 33/33 with SRP; 0 timeouts; 33 of 60 departures scored.
- **With SRP:** year and multi-year arcs GREEN at 15–30 yr (10/10) and 30–67 yr (14/15); 5–15 yr cells reach 5/6 and 6/6 but stay amber (n < 8).
- **Gravity only:** RED for long arcs at 15–67 yr.
- **Decision rule (A2):** the old-launch sweep is FEASIBLE for ≥1-yr arcs with SRP modelled. T2.
- **Caveats:** the clones use the true A/m (best case); sensitivity only; tight borrowed short-arc covariances; small bins.
- **cells.json label:** `backend: "nbody"` is a label bug in combine (fixed in 5a1dcbe); all 20 shards ran ASSIST.
- **K2 retry (A7) run 47565247146: VOID.** JPL SBDB drops withdrawn artificial objects. The script now exits non-zero.
- **Kill Swarm:** p1-m11-envelope-feasible (p_kill 0.38) resolved survived.
- **Write-ups (project docs):** claude/Mission_11_Envelope_Results.md, claude/Mission_11_Envelope_Novelty.md, claude/Mission_11_Paper_Outline.md.

## 15. A8: realistic A/m and false alarms (6 Dec 2026)
- **Run 47573673458 (commit 6dd904b, ASSIST/DE440, 20 shards):** valid; control 33/33; 0 timeouts. The A2 modes reproduce run 47564761592 cell for cell (0 differences).
- **srp_fitted (A/m error 10 % for year and multi-year, 30 % month, unknown for days):**
  - Year arcs: 15–30 yr GREEN 9/10; 30–67 yr AMBER 11/15.
  - Multi-year arcs: 15–30 yr GREEN 10/10; 30–67 yr GREEN 13/15.
  - Month arcs: 15–30 yr GREEN 8/10.
- **A8(a):** not all four cells green, so the verdict is NARROWED. Multi-year arcs trace back to 67 yr under a realistic A/m fit; 1-yr arcs trace back to 30 yr; beyond 30 yr, a 1-yr arc needs A/m known better than 10 %.
- **A8(b):** false alarms 0 of 1,190 decoy dates in every cell and every mode: SPECIFIC. Limit: random decoy dates rarely fall on any real Earth encounter, so this does not test a launch that coincides with a different real encounter.
- **Kill Swarm:** p1-m11-envelope-realistic (p_kill 0.45) resolved KILLED (identifiability; the year 30–67 yr cell, borderline at n = 15).

## 16. T3 independent-integrator check (A9 to A11), 6 Dec 2026: FAIL by the pre-registered rule; headline stays T2

- **Attempt 1 (A9, run 47584996199): VOID.** The Cowell/DOP853 method proof missed 1991 VG's 1975 JPL close approach by 10,572 km (limit 5,000 km). A force-by-force ASSIST diagnostic (run 47589052455, close-approach data only) traced the miss to the 16 big asteroids and a smaller offset to Earth's J2.
- **Attempt 2 (A10, run 47589622074):**
  - Cowell model a10 adds the 16 asteroids and Earth J2. This fix was chosen after seeing the method-proof misses, and that is disclosed.
  - Method proof PASSED: 16/16 approaches, worst 89 km.
  - 11 of 25 object jobs hit GitHub's 350-minute job limit.
- **A11 (Taj's choice, made before any comparison was opened):** the 11 timed-out objects were rerun in 8 parts each, with the same code, seeds, budget and rule (runs 47625273438 and 47636574331, 88 parts, all succeeded). The merge failed in those runs (no ephemeris loaded) and was redone inside the final combine. This is a disclosed deviation from A10's "final" clause.
- **Final combine (run 47661868965, branch t3-final-47661868965; repeated with a timeout table in run 47662133737, same verdict):**
  - No object missing.
  - All 8 key cell-modes: recovered counts within 1 object of ASSIST and the same colour.

| cell | ASSIST (A8) | Cowell a10 |
|---|---|---|
| year, true A/m, 15–30 yr | 10/10 green | 10/10 green |
| year, true A/m, 30–67 yr | 14/15 green | 13/15 green |
| year, fitted A/m, 15–30 yr | 9/10 green | 9/10 green |
| year, fitted A/m, 30–67 yr | 11/15 amber | 11/15 amber |
| multi-year, true A/m, 15–30 yr | 10/10 green | 10/10 green |
| multi-year, true A/m, 30–67 yr | 14/15 green | 13/15 green |
| multi-year, fitted A/m, 15–30 yr | 10/10 green | 9/10 green |
| multi-year, fitted A/m, 30–67 yr | 13/15 green | 12/15 green |

- **Other numbers:**
  - Object-level agreement: 96/100.
  - Launch-day distance of the estimate: Cowell minus ASSIST, median 0.8 km, 90th percentile 24 km.
- **Why it FAILS:** the zero-error control was recovered for only 23/25 objects; the rule needs at least 95%, which means 24. Both misses (D00163 and D00375) were 600 s per-particle timeouts. ASSIST put both controls about 15,000 km from Earth on launch day.
- **Information only, not a pass mark:**
  - 1,979 of about 10,000 clone integrations (about 20%) timed out in Cowell a10, and a timeout counts as not recovered.
  - All 4 object-level disagreements sit in cells with timeouts. The largest is D00991, multi-year fitted A/m: 97/100 clones timed out, 0.03 vs ASSIST's 1.00.
  - No disagreement was found that is not tied to timeouts. That is not a pass, and it is not reported as one.
- **Paper wording:** "A separately written Cowell integrator reproduces every key cell of the map (within one object, same colour), but the pre-registered T3 check failed its control criterion because 2 of 25 control integrations exceeded the compute budget; results are reported at T2." There is no further rerun (A11 item 6).
