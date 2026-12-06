"""Independent second integrator for the T3 check (PROTOCOL A9).

Cowell propagation with SciPy's DOP853 (Dormand-Prince 8(5,3)), written separately from the REBOUND/ASSIST code:
no REBOUND, REBOUNDx or ASSIST is imported. Forces on a massless particle, barycentric ICRF, au and days (TDB):
  * point masses: Sun, Mercury, Venus, Earth, Moon, Mars, Jupiter, Saturn, Uranus, Neptune and Pluto systems,
    positions from a JPL SPK file (DE440 short, de440s.bsp, read with jplephem); DE440 GM values;
  * 1PN (Schwarzschild) relativity of the Sun;
  * sunlight pressure as a radial push beta * GM_sun / r^2 from the Sun (beta = 7.69e-4 * A/m, as in the envelope).
A10 model (default since 6 Dec 2026; HH_COWELL_MODEL=a9 restores the A9 model above):
  * plus the 16 most massive main-belt asteroids as point masses: heliocentric positions from JPL's sb441-n16.bsp
    (read with jplephem, segment chosen by date), GMs from DE441 (the values ASSIST 1.2.3 carries for this file);
  * plus Earth's J2 (J2 = 1.08262545e-3, R = 6378.1366 km), pole along the ICRF z axis.
Still left out: Earth J3-J4, the Sun's J2 and planetary relativity (ASSIST has them). Shared with ASSIST: the
input ephemeris files and constants, not the integration code. Origin: PROTOCOL A9 was VOID because 1991 VG's
1974-75 close approaches moved by 2,568 and 9,999 km when ASSIST's asteroids were switched off (diag_forces).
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
# A10: sb441-n16.bsp NAIF id -> GM in au^3/day^2 (DE441), as ASSIST 1.2.3 carries them (run 47589327235)
AST_GM = {2000107: 3.219139207587859e-15, 2000001: 1.396451812308107e-13, 2000065: 2.091717595513368e-15,
          2000511: 8.683625349228654e-15, 2000015: 4.510779905143679e-15, 2000031: 2.406701221893758e-15,
          2000052: 5.982431526486984e-15, 2000010: 1.254253076164081e-14, 2000704: 6.311034342087889e-15,
          2000007: 2.541601497347150e-15, 2000003: 4.282343967799501e-15, 2000002: 3.047114633004320e-14,
          2000016: 3.544500284248898e-15, 2000087: 4.834560654610552e-15, 2000088: 2.652943661035635e-15,
          2000004: 3.854800022525790e-14}
J2_EARTH = 1.08262545e-3
R_EARTH_AU = 6378.1366 / AU_KM


def j2_accel(d, gm=None, j2=J2_EARTH, re=R_EARTH_AU):
    """Acceleration (au/day^2) on a particle at d = r_particle - r_earth (au) from Earth's J2, pole = +z."""
    gm = GM[EARTH] if gm is None else gm
    x, y, z = d
    r2 = x * x + y * y + z * z
    r = math.sqrt(r2)
    k = -1.5 * j2 * gm * re * re / (r2 * r2 * r)
    f = 5.0 * z * z / r2
    return k * np.array([x * (1.0 - f), y * (1.0 - f), z * (3.0 - f)])


class BudgetExceeded(RuntimeError):
    pass


class Cowell:
    def __init__(self, bsp=None, model=None, ast_bsp=None):
        bsp = bsp or os.environ.get("HH_DE440_SPK", "eph/de440s.bsp")
        self.model = (model or os.environ.get("HH_COWELL_MODEL", "a10")).lower()
        if self.model not in ("a9", "a10"):
            raise ValueError(f"unknown Cowell model {self.model!r}")
        self.kernel = SPK.open(bsp)
        self._deadline = None
        self.segs = {}
        for chain in _CHAINS:
            for c, t in chain:
                self.segs[(c, t)] = self.kernel[c, t]
        self.ast_ids, self.ast_gm, self.ast_segs = [], np.zeros(0), {}
        if self.model == "a10":
            ast_bsp = ast_bsp or os.environ.get("HH_EPH_ASTEROIDS", "eph/sb441-n16.bsp")
            ak = SPK.open(ast_bsp)
            for seg in ak.segments:
                if seg.center != 10:
                    raise ValueError(f"sb441 segment {seg.target} not Sun-centred")
                self.ast_segs.setdefault(seg.target, []).append(seg)
            if set(self.ast_segs) != set(AST_GM):
                raise ValueError(f"asteroid file targets {sorted(self.ast_segs)} != AST_GM keys")
            self.ast_ids = sorted(AST_GM)
            self.ast_gm = np.array([AST_GM[i] for i in self.ast_ids])
            self._ast_cur = {}

    def asteroid_positions(self, jd, sun):
        """(16, 3) barycentric asteroid positions in au; sun = Sun's barycentric position (au)."""
        out = np.empty((len(self.ast_ids), 3))
        for n, tid in enumerate(self.ast_ids):
            seg = self._ast_cur.get(tid)
            if seg is None or not (seg.start_jd <= jd <= seg.end_jd):
                seg = next(g for g in self.ast_segs[tid] if g.start_jd <= jd <= g.end_jd)
                self._ast_cur[tid] = seg
            out[n] = np.asarray(seg.compute(jd))[:3] / AU_KM + sun
        return out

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
        if self.model == "a10":
            da = r - self.asteroid_positions(t, P[0])
            da2 = np.einsum("ij,ij->i", da, da)
            acc = acc - (self.ast_gm[:, None] * da / (da2 * np.sqrt(da2))[:, None]).sum(axis=0)
            acc = acc + j2_accel(d[EARTH])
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
