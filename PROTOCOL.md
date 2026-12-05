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
