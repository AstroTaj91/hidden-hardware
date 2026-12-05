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
