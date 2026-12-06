# Mission 11 (Hidden Hardware): pre-registered protocol

Rules are written here before the data they govern. Amendments are appended, never edited.
Author: Taj Sarin, Tempus Innovation Corp. Prepared with Claude (Anthropic).

## A0. Forecasts (5 Dec 2026, before any matching)
Kill Swarm prospective forecasts: p1-m11-hidden-hardware-sweep (registered, AstroTaj91/kill-swarm ledger)
and p1-m11-2018av2-launch (registered by a re-run after a ledger push race; see kill-swarm history).

## A1. T1 screen with JPL's close-approach table (5 Dec 2026, written before the match is run)
Purpose: a cheap first sweep that uses JPL's own orbit integrations, to pick objects for our own T2 work.
It is a screen, not evidence. Nothing found here is claimed.

Inputs (saved in data/raw with the pull time):
- JPL CAD API: Earth close approaches of NEOs from 1957-10-04 to 2026-12-05 with dist <= 0.05 au and
  v_inf <= 5 km/s (file cad_1957_2026_d0.05_vinf5.json).
- GCAT heliocentric register hcocat (J. McDowell, CC BY 4.0), pulled 5 Dec 2026 (data updated 2026 Dec 5 01:38).
  One departure epoch per catalogued object (JCAT): SDate (start of its heliocentric phase) when it parses
  to a day, else LDate (launch date). Objects with Type starting "C" (debris/components) are kept.

Match rule (fixed before running):
1. An approach is departure-like if dist_min <= 0.003 au (the 3-sigma minimum distance reaches inside
   about 1.2 lunar distances).
2. It matches a departure if |t_CA - t_dep| <= W, where W = 5 days + its 3-sigma time uncertainty
   (t_sigma_f), capped at 60 days.
3. A matched object becomes a T1 candidate.

Null test (fixed before running):
- 2,000 shifts: every departure date moved by the same random offset drawn uniformly from
  [+30, +335] days or [-335, -30] days (keeps the launch-rate history, breaks the true dates).
- Population: p = fraction of shifts with at least as many matched objects as the real run.
- Per object: chance rate = fraction of shifts in which that object gets any match.
- A T1 candidate goes forward to T2 only if its per-object chance rate is under 5%
  (the 1% bar of the main claim applies at T2/T3, after our own integration).

Known limits stated now: CAD includes only approaches JPL computes for catalogued objects; deleted
artificial objects (2020 SO, 2018 CN41, 2022 UQ1) are absent, so this screen cannot be method-proven on
them. The method proof of section 6 of the plan uses our own integrator (T2).

## A1 implementation note (5 Dec 2026, after the independent audit)
The first T1 run read GCAT dates in the shell's local time (+07), took the departure date row by row, and
excluded the window's upper edge. All three were fixed to match A1 as written (UTC; earliest day-parseable
SDate per object, else LDate; both window edges inclusive) and T1 was re-run. The rules of A1 are unchanged.

## A2. Envelope test: how far back can each arc length reach? (5 Dec 2026, written before the code exists)
Purpose: measure where the departure test works, before any sweep claim. Claims are limited to the cells
this test marks green.

Synthetic stages (fixed seed 20261205):
- 60 departures drawn from GCAT hcocat objects with departure dates 1960-2023, 15 from each era
  (1960-79, 1980-99, 2000-09, 2010-23).
- True start state at the departure epoch: Earth's barycentric state plus an offset of 0.0005 au and a
  hyperbolic excess speed v_inf drawn uniformly from 1-4 km/s, both along one isotropic random direction.
  A/m = 0.01 m2/kg (beta = 7.69e-6), sunlight pressure on.
- Integrate forward (sunlight pressure on) to 2026-12-01. The discovery epoch is the last Earth pass under
  0.05 au that comes at least 365 days after departure. Objects with no such pass are counted and excluded.

Orbit error by arc class:
- Four arc classes: "days" (3-10 d), "month" (20-45 d), "year" (300-800 d), "multi-year" (over 2,000 d). For
  each class, the covariance matrix (e, q, tp, node, peri, i) of 5 real Earth-like NEAs from JPL SBDB in that
  class is borrowed (objects chosen by the script with the fixed seed and listed in the output).
- The estimated orbit is truth plus one draw from that covariance. Its 100 clones are the estimate plus 100
  more draws. Stated assumption: a covariance borrowed from another object, at another epoch and geometry,
  stands in for the uncertainty a real arc of that length would give.
- The estimate and clones are integrated back with gravity only (as the sweep does), and separately with the
  true sunlight pressure (best case).

Recovery and cells:
- An object counts as recovered if at least 5% of its clones come within 75,000 km of Earth during
  [departure, departure + 1 day].
- Cells: arc class x years back (0-5, 5-15, 15-30, 30-67).
- A cell is green if recovery is at least 80% with at least 8 objects; red if 20% or less; amber otherwise.

Decision rule (fixed now):
- Sweep claims and registry statements are limited to green cells.
- If no cell with arcs of a year or more is green beyond 5 years back, a catalogue sweep for old launches
  is infeasible with today's data. Mission 11 then narrows to (a) recent launches (5 years or less) and
  (b) a registry and return predictions. The Mission 11 log records this as a kill of the old-launch sweep.

## A3. Envelope test amendments (5 Dec 2026, before the full A2 run)
Written after the builder's smoke run (4 objects, 10 clones; every cell had n <= 2, so no result was seen).
1. **v_inf** in A2 means the hyperbolic excess speed. The start speed relative to Earth is
   sqrt(v_inf^2 + 2 GM_Earth / r0).
2. **Start offset** changes from 0.0005 au (74,799 km) to 0.0001 au (14,960 km). The old offset left only
   201 km of slack under the 75,000 km recovery line, so a perfect orbit could fail by sampling alone.
3. **Integrator.** The smoke run showed that our N-body model (planets started from DE421 at the discovery
   epoch) cannot bring an exact orbit back to Earth for departures older than about 10 years: misses of
   1e4-1e7 km, from planet drift amplified by Earth encounters. Truth and recovery must run on an
   ephemeris-driven integrator: ASSIST (REBOUND) with JPL DE440 and the 16-asteroid file sb441-n16, run on
   GitHub Actions (the workspace cannot download JPL ephemerides). Sunlight pressure enters as ASSIST's
   non-gravitational A1 with an inverse-square law.
4. **Control gate.** Every object carries a zero-error control (the exact truth orbit). A run is valid only
   if the control is recovered for at least 95% of surviving objects in each mode. Otherwise the run is
   reported as failed, and no cells are coloured.
5. **Consequence for earlier results.** The T2 kills of 2012 EP10 (1977), 2016 FZ13 and 2021 WR4, and the
   2018 AV2 trace, were run on the N-body model. They are re-run on ASSIST before anything is published.
   Until then they are provisional.

## A4. Control gate scope (5 Dec 2026, before any ASSIST run)
The truth orbits carry sunlight pressure. A gravity-only trace of an exact truth orbit therefore cannot come
back to Earth for old departures (builder: about 9e6 km off at 20 years). That is a physical result, not a
pipeline failure. So:
1. The 95% control gate of A3 applies to the with-sunlight-pressure mode only. It tests that the integrator
   and pipeline are consistent.
2. The gravity-only mode is still run and reported, with its control recovery rate, as a measured finding:
   how far back a gravity-only sweep can trace a stage with A/m = 0.01 m2/kg. Its cells are coloured by the A2
   rules but marked "model-mismatch mode". No sweep claim may rest on a gravity-only cell older than the age
   where its control recovery drops below 95%.

## A5 implementation note (5 Dec 2026, before any envelope result)
The first ASSIST self-test (4 objects, 10 clones) ran over an hour without finishing. The likely cause is a clone
diving through or near Earth's centre (point mass, plus Earth's J2 in ASSIST), where IAS15 shrinks its step
without limit. An IAS15 step floor of 1e-4 day (8.6 s, about 86 km at 10 km/s) is now set everywhere. That is
negligible against the 75,000 km departure test. No rule of A2-A4 changes.

## A6. Wall-clock budget and sharding (added 6 Dec 2026, before any envelope result was seen)

Why: in the second ASSIST self-test, one object froze for 3.8 h. All particles of a group share one IAS15 step, so one clone caught in a tight geocentric orbit (real physics, as for 2006 RH120) holds the whole group at the A5 step floor for decades of simulated time.

1. Each backward pass gets 900 s of wall-clock time as a group. If it runs over, it is re-run one particle at a time, 60 s each.
2. A particle that runs over its own 60 s counts as **not recovered** (the cautious side). The count is reported per cell as `clones_timed_out`.
3. A cell where more than 5 % of its clones timed out is **uncoloured** (note "A6"), whatever its recovery rate. A timed-out zero-error control counts as a control failure in the A3/A4 gate.
4. Sharding: the 60 departures are drawn exactly as before. Shard I keeps draw positions with index % N == I, chosen before any forward pass. The covariance rotation "by object index" (A2) uses the draw position, which is fixed before any outcome is known. The merged result must equal an unsharded run (tested). A run with a missing, duplicated or failed shard, mixed commits or failing tests is FAILED and is not saved as a result.

## A7. K2 retry with JPL's current orbits (added 6 Dec 2026, before the run)

The method proof (K2) used early MPEC orbits with gravity only. Two of the three known artificial objects (2020 SO, 2022 UQ1) failed, likely because their arcs were short and their sunlight-pressure term was left out.

- **Retry:** JPL's current SBDB orbit for each object, with its fitted non-gravitational terms (A1, A2, A3, where present) sampled jointly with the elements from JPL's covariance. Only the radial A1 term is integrated, as beta = A1 / GM_sun (valid for a 1/r^2 law; any non-standard g(r) is flagged). 300 clones, seed 20261206, ASSIST/DE440.
- **Launch times (UTC):** 2020 SO / Surveyor 2, 1966-09-20 12:32; 2022 UQ1 / Lucy, 2021-10-16 09:34; 2018 CN41 / Falcon Heavy, 2018-02-06 20:45.
- **Pass per object:** at least 5 % of clones within 75,000 km of Earth during [launch, launch + 1 d] with SRP on. **K2 passes if at least 2 of 3 pass.** A gravity-only run is reported beside it for comparison and does not count.
- **Scope:** this tests the integrator and the departure test on the best available orbit. It does not show what discovery-time data can do; that is the envelope (A2). A pass here does not change any A2 rule.

**A7 run 1 (47565247146): VOID.** JPL's SBDB answers "specified object was not found" for 2020 SO, 2022 UQ1 and 2018 CN41: designations of confirmed artificial objects are withdrawn, and JPL keeps no small-body orbit for them. The script now marks such a run VOID and exits with an error, never FAIL. A fair retry needs another long-arc source with an A/m term, such as Bill Gray's Find_Orb fits on Project Pluto. That source and the pass mark above must be fixed before the next run.

## A8. Realistic A/m and false-alarm rate (added 6 Dec 2026, before any A8 result; A2 results were already known)

Why: the A2 run gave the clones the TRUE A/m (best case), and measured only sensitivity (does the cloud pass Earth on the true launch day), not specificity.

1. **New mode `srp_fitted`** (the A2 modes `gravity_only` and `with_srp` are unchanged and must reproduce run 47564761592 exactly):
   - **Year and multi-year arcs:** a fitted A/m with a 10 % relative error. This brackets Gray's 2018 AV2 fit (0.0145 ± 0.0009, 6 %). The estimate is drawn once around the truth, and the clones are drawn around the estimate.
   - **Month arcs:** 30 % relative error.
   - **Days arcs:** A/m is unknown, so the estimate and each clone are drawn independently from uniform [0, 0.02] m²/kg.
   - Negative draws are clipped to 0. The zero-error control keeps the true A/m. Draws use a separate random stream ([seed, 5, object, class]), so the A2 draws are untouched.
2. **False-alarm rate:**
   - For every object, 10 decoy dates are drawn uniformly in [departure + 30 d, discovery epoch − 30 d] (stream [seed, 7, object]). Objects with less than 60 days between the two get no decoys.
   - A decoy "hit" uses the same rule as recovery: at least 5 % of clones within 75,000 km of Earth during [decoy, decoy + 1 d].
   - Each cell reports false_alarm_rate = hits / decoys, for every mode.
3. **Decisions, fixed now:**
   - (a) If the year and multi-year cells at 15–30 and 30–67 yr stay GREEN in `srp_fitted`, the A2 feasibility verdict holds under realistic A/m. If not, it is narrowed to "needs A/m known to better than 10 %".
   - (b) A green cell counts as **specific** if its false-alarm rate is at most 5 %. If it is higher, the paper must say a launch-day match there is not evidence on its own.
4. Everything else as A2–A6 (60 departures, 100 clones, seed 20261205, gate on `with_srp`, A6 budget, 20 shards).

## A9. T3: independent second integrator on the key cells (added 6 Dec 2026, before any A9 result)

1. **Second integrator (hh/cowell.py):**
   - Cowell propagation with SciPy DOP853 (rtol 1e-12, atol 1e-15), written separately; no REBOUND, REBOUNDx or ASSIST.
   - Forces: Sun, 8 planets, the Moon and Pluto from JPL DE440 (de440s.bsp via jplephem) with DE440 GMs; Sun 1PN relativity; sunlight pressure with the same beta.
   - Not modelled (ASSIST has them): the 16 big asteroids, Earth J2–J4, planetary relativity.
2. **Method proof first:**
   - Cowell must reproduce JPL CAD close-approach distances for 1991 VG, 2014 WX202 and 2011 UD21 (every approach before each orbit's epoch) within 5,000 km each.
   - If it fails, the T3 check is VOID and is reported as such.
3. **Scope:** every object in the 15–30 and 30–67 yr bins of run 47573673458 (25 objects); arc classes year and multi-year; modes with_srp and srp_fitted. All 101 particles per class and mode (estimate + 100 clones), plus the zero-error control.
   - Particles are rebuilt with the same functions and seeds; only the backward integration changes.
   - Sampling: the same A2 time grid on [launch, launch + 1 d].
   - The recovery rule is unchanged (≥ 5 % of clones within 75,000 km).
   - A particle that runs over 600 s of wall clock counts as not recovered.
4. **Pass (T3), fixed now:** the check passes if all of these hold:
   - in each of the 8 key cell-modes, the recovered count differs from ASSIST's by at most 1 object, and the cell colour is the same;
   - Cowell recovers the zero-error control for ≥ 95 % of the 25 objects;
   - no object is missing.
   Otherwise the headline stays T2, and the cells that differ are reported.
5. **Also reported, not pass marks:** the per-(object, class, mode) agreement of the recovered flag, and the median and 90th-percentile difference of the estimate's launch-day distance.

## A10. T3 attempt 2: Cowell with the 16 big asteroids and Earth J2 (added 6 Dec 2026, before any A10 result)

1. **Why:** A9 attempt 1 (run 47584996199) was VOID. Its method proof missed 1991 VG's 15 Mar 1975 JPL close approach by 10,572 km (limit 5,000 km); the other 15 approaches passed. Its object jobs were cancelled while running, and no object result from it was read (its combine step never ran).
2. **Diagnosis, on method-proof data only** (JPL CAD approaches of the same three asteroids; no envelope object), `hh/diag_forces.py`, run 47589052455. ASSIST was run with each of its forces switched off in turn:
   - without the 16 asteroids, 1991 VG's 1974 and 1975 approaches move by −2,568 and −9,999 km, matching Cowell's −2,715 and −10,572 km;
   - without Earth's harmonics, 2011 UD21's 1978 and 1979 approaches move by +1,552 and −700 km, matching Cowell's +1,364 and −615 km.
3. **Model change (hh/cowell.py, model "a10", now the default):**
   - adds the 16 sb441-n16 asteroids as point masses, with positions read from sb441-n16.bsp by jplephem and DE441 GMs (the values ASSIST 1.2.3 carries; mapped in run 47589327235);
   - adds Earth's J2 (1.08262545e-3, R = 6378.1366 km, pole along ICRF z).
   - Still independent integration code: no REBOUND, REBOUNDx or ASSIST is imported. Shared with ASSIST: input ephemeris files and constants.
   - Still left out: Earth J3–J4, the Sun's J2, planetary relativity.
4. **Method proof:** unchanged from A9 item 2 (same three asteroids, every pre-epoch approach within 5,000 km). It is no longer blind for 1991 VG and 2011 UD21, because the fix was chosen after seeing their misses; this is stated in the paper.
5. **Scope, sampling, budget and pass rule:** unchanged from A9 items 3–5 (25 objects, key cells, 600 s per particle, recovered count within 1 object and same colour in all 8 key cell-modes, control ≥ 95 %, no object missing).
6. **Attempt 2 is final.** If the method proof fails again, or the pass rule fails, the paper's headline stays T2 and the T3 attempts are reported as they are. There is no attempt 3 for this paper.

## A11. Finishing attempt 2's timed-out objects (added 6 Dec 2026, 07:54 UTC, before any attempt-2 comparison was opened)

1. **What happened:** in attempt 2 (run 47589622074) the method proof passed, but 7 object jobs (0, 6, 7, 9, 13, 15, 19) hit GitHub's 350-minute job limit and were cancelled with no result. By A9 item 4 (no object missing), attempt 2 fails as run. The cause is compute time: the a10 model is about 3 times slower than planned, and one job held about 405 particles.
2. **Decision:** Taj chose to finish the missing objects rather than accept T2. He chose before anyone had opened t3_summary.json, t3_pairs.json or any per-object result from attempt 2, so the choice cannot depend on the results. **This is a disclosed deviation from A10 item 6 ("attempt 2 is final"), and the paper states it.**
3. **What is rerun:** every attempt-2 object that has no result file. That means the 7 above, and any of objects 20, 22, 23 and 24 that also end without a result. Objects with a result file are not rerun.
4. **What does not change:**
   - the code path (hh/cowell.py model a10, hh/t3_check.py job list), seeds, particles and sample grid;
   - the 600 s per-particle budget, where a timeout counts as not recovered;
   - the recovery rule and the A9 item 4 pass rule.
5. **Only the bookkeeping changes:** each object's particles are split into 8 interleaved parts (particle i goes to part i mod 8), each run as its own job (workflow t3-finish.yml). The parts are merged into the same t3_KK.json format (hh/t3_check.py --merge). A test shows that split-then-merge gives exactly the same result as a single run. The merge refuses an object if any particle is missing or appears twice.
6. **Final verdict:** one combine over all 25 objects, taking attempt 2's result files for the objects that finished and the A11 files for the rest, with the A9 item 4 rule unchanged. If any object still has no result, the check fails and the headline stays T2. There is no further rerun.
