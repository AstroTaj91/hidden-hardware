"""Independent second integrator for the T3 check (PROTOCOL A9).

Cowell propagation with SciPy's DOP853 (Dormand-Prince 8(5,3)), written separately from the REBOUND/ASSIST code:
no REBOUND, REBOUNDx or ASSIST is imported. Forces on a massless particle, barycentric ICRF, au and days (TDB):
  * point masses: Sun, Mercury, Venus, Earth, Moon, Mars, Jupiter, Saturn, Uranus, Neptune and Pluto systems,
    positions from a JPL SPK file (DE440 short, de440s.bsp, read with jplephem); DE440 GM values;
  * 1PN (Schwarzschild) relativity of the Sun;
  * sunlight pressure as a radial push beta * GM_sun / r^2 from the Sun (beta = 7.69e-4 * A/m, as in the envelope).
Left out (stated in the paper): the 16 big asteroids, Earth J2-J4 and planetary relativity, which ASSIST includes.
"""
import math
import os
import time

import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp

AU_KM = 149597870.7
DAY_S = 86400.0
C_AU_D = 299792.458 * DAY_S / AU_KM
# DE440 GM, km^3/s^2 (planet systems where the SPK gives a barycentre)
_GM_KM = [132712440041.279419, 22031.868551, 324858.592000, 398600.435507, 4902.800118, 42828.375816,
          126712764.100000, 37940584.841800, 5794556.400000, 6836527.100580, 975.500000]
GM = np.array(_GM_KM) * DAY_S ** 2 / AU_KM ** 3
GM_SUN = GM[0]
# SPK chains from the solar-system barycentre (0): Sun, Mercury, Venus, Earth, Moon, Mars ... Pluto
_CHAINS = [[(0, 10)], [(0, 1)], [(0, 2)], [(0, 3), (3, 399)], [(0, 3), (3, 301)], [(0, 4)], [(0, 5)], [(0, 6)],
           [(0, 7)], [(0, 8)], [(0, 9)]]
EARTH = 3


class BudgetExceeded(RuntimeError):
    pass


class Cowell:
    def __init__(self, bsp=None):
        bsp = bsp or os.environ.get("HH_DE440_SPK", "eph/de440s.bsp")
        self.kernel = SPK.open(bsp)
        self._deadline = None
        self.segs = {}
        for chain in _CHAINS:
            for c, t in chain:
                self.segs[(c, t)] = self.kernel[c, t]

    def positions(self, jd):
        """(11, 3) barycentric positions in au at TDB Julian date jd."""
        cache = {}
        out = np.empty((len(_CHAINS), 3))
        for i, chain in enumerate(_CHAINS):
            p = np.zeros(3)
            for key in chain:
                if key not in cache:
                    cache[key] = self.segs[key].compute(jd)
                p = p + cache[key]
            out[i] = p / AU_KM
        return out

    def sun_state(self, jd):
        p, v = self.segs[(0, 10)].compute_and_differentiate(jd)
        return p / AU_KM, v / AU_KM          # au, au/day

    def rhs(self, t, y, beta):
        if self._deadline is not None and time.monotonic() > self._deadline:
            raise BudgetExceeded(f"t={t}")
        P = self.positions(t)
        r, v = y[:3], y[3:]
        d = r - P
        dist2 = np.einsum("ij,ij->i", d, d)
        acc = -(GM[:, None] * d / (dist2 * np.sqrt(dist2))[:, None]).sum(axis=0)
        rs = d[0]
        rn = math.sqrt(dist2[0])
        gr = GM_SUN / (C_AU_D ** 2 * rn ** 3) * ((4.0 * GM_SUN / rn - v @ v) * rs + 4.0 * (rs @ v) * v)
        srp = beta * GM_SUN * rs / rn ** 3
        return np.concatenate([v, acc + gr + srp])

    def launch_day_min_km(self, ep, r_helio, v_helio, beta, dep_jd, sample_times, budget_s=300.0,
                          rtol=1e-12, atol=1e-15):
        """Integrate one particle from ep back to dep_jd and return its minimum distance from Earth's centre
        (km) over sample_times (all inside [dep_jd, dep_jd + 1]). NaN if the wall-clock budget runs out."""
        self._deadline = time.monotonic() + budget_s if budget_s else None
        sr, sv = self.sun_state(ep)
        y0 = np.concatenate([np.asarray(r_helio) + sr, np.asarray(v_helio) + sv])
        b = 0.0 if beta is None else float(beta)
        try:
            leg1 = solve_ivp(self.rhs, (ep, dep_jd + 2.0), y0, method="DOP853", rtol=rtol, atol=atol, args=(b,))
            if leg1.status != 0:
                return float("nan")
            leg2 = solve_ivp(self.rhs, (dep_jd + 2.0, dep_jd), leg1.y[:, -1], method="DOP853", rtol=rtol,
                             atol=atol, args=(b,), dense_output=True)
            if leg2.status != 0:
                return float("nan")
        except BudgetExceeded:
            return float("nan")
        finally:
            self._deadline = None
        best = float("inf")
        for t in sample_times:
            r = leg2.sol(t)[:3]
            e = self.positions(t)[EARTH]
            best = min(best, float(np.linalg.norm(r - e)) * AU_KM)
        return best

    def min_dist_near(self, ep, r_helio, v_helio, jd, half=1.0, step=0.002, rtol=1e-12, atol=1e-15):
        """For the CAD method proof: minimum distance from Earth (au) within jd +/- half days, and its time."""
        self._deadline = None
        sr, sv = self.sun_state(ep)
        y0 = np.concatenate([np.asarray(r_helio) + sr, np.asarray(v_helio) + sv])
        t_far = jd + half if jd < ep else jd - half
        leg1 = solve_ivp(self.rhs, (ep, t_far), y0, method="DOP853", rtol=rtol, atol=atol, args=(0.0,))
        t_end = jd - half if jd < ep else jd + half
        leg2 = solve_ivp(self.rhs, (t_far, t_end), leg1.y[:, -1], method="DOP853", rtol=rtol, atol=atol,
                         args=(0.0,), dense_output=True)
        ts = np.arange(min(t_far, t_end), max(t_far, t_end) + step / 2, step)
        dd = [np.linalg.norm(leg2.sol(t)[:3] - self.positions(t)[EARTH]) for t in ts]
        k = int(np.argmin(dd))
        return float(dd[k]), float(ts[k])
