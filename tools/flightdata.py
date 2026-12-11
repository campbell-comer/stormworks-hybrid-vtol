"""Load one SV-1 FCS recording and rebuild what the flight code was doing.

Stormworks: Build and Rescue (sandbox video game); offline analysis of
in-game telemetry of a player-built VTOL.

Shared by fit_plant.py (fitting the plant model) and fit_jets.py. One place
for: column names, the mixer inverted (the FCS records its outputs; its
internal commands are rebuilt from them), units, derivatives.

Conventions (the FCS's own): angles and rates in turns in the recording,
converted here to radians (rad, rad/s, rad/s^2); +pitch nose up, +roll left side
down, +yaw nose right; speeds m/s; gravity 30 m/s^2; 60 samples/s.
Mixer constants are the script's (src/hybrid-fcs.lua); they have not moved
since the first INDI build, which is also the first to record the body rates.
"""
import csv
import math

import numpy as np

HZ, GRAV = 60, 30.0
NULL_R = 0.715            # rear deflector fore/aft null (defNeutralR)
DIFF_COL_K = -0.3         # rollCol = DIFF_COL_K * rollOut
JET_FRONT_K = 0.5         # tF = -JET_FRONT_K * jetP


def load_csv(path):
    with open(path, newline='') as f:
        rows = list(csv.reader(f))
    head, body = rows[0], rows[1:]

    def num(x):
        return 1.0 if x in ('true', 'True') else 0.0 if x in ('false', 'False', '') else float(x)
    a = np.array([[num(x) for x in r] for r in body if len(r) == len(head)])
    if len(a) < 200:
        raise ValueError('%s: %d samples, too short to analyse' % (path, len(a)))
    return {h: a[:, i] for i, h in enumerate(head)}, len(a)


# Recordings left out of every fit, with the reason.
EXCLUDE = {
    '2026-11-22_20-43-30': 'automatic ID build (flight 19): its own telemetry columns and random steps; tools/fit_id.py',
    '2026-11-23_14-40-15': 'automatic ID 2 (flight 28): its own telemetry columns, the collective held at -1..0.6 at speed; tools/fit_id2.py',
    '2026-11-19_22-32-14': 'eval build of POD SWEEP 5: rear deflectors read 1.0 at full thrust (another mixer)',
    '2026-11-22_22-46-02': 'flight 22, direct lift: the collective at -1 with the cyclic on its stop; the cyclic REVERSES with the rotors\' thrust (flight 28), a term these fits do not have; sim/plant_id2.lua',
}


def _era(archive, keep):
    import glob
    import os
    out = []
    for f in sorted(glob.glob(os.path.join(str(archive), 'data_2026-1[12]-*_hybrid-fcs*.csv'))):
        if os.path.basename(f)[5:24] in EXCLUDE or not keep(os.path.basename(f)[5:24], f):
            continue
        try:
            fl = Flight(f)
        except ValueError:
            continue
        if fl.has_rates:
            out.append(fl)
    return out


def indi_era(archive):
    """The recordings whose mixer matches the current FCS (the INDI builds
    onward): the mixer-inverted fields (rollOut, jetP ...) are valid."""
    return _era(archive, lambda stamp, f: stamp >= '2026-11-19_16-33-00' and '-id_' not in f)


def id_era(archive):
    """The single-actuator identification runs: body rates, lateral speed and
    angle of attack recorded, one actuator stepped at a time. Only the physical
    actuator fields are valid for these."""
    return _era(archive, lambda stamp, f: '-id_' in f)


def smooth(x, w):
    return np.convolve(x, np.ones(w) / w, mode='same') if w > 1 else x


def trail(x, w):
    """Sum over the last w samples (causal)."""
    return np.convolve(x, np.ones(w))[:len(x)]


def lag(x, k):
    """x delayed by k samples (k < 0 advances it)."""
    if k == 0:
        return x
    if k > 0:
        return np.concatenate((np.full(k, x[0]), x[:-k]))
    return np.concatenate((x[-k:], np.full(-k, x[-1])))


def ddt(x):
    """Central-difference time derivative."""
    return np.gradient(x) * HZ


def first_order(x, tau):
    """x through a first-order lag of tau ticks (an actuator's spool-up, never a sensor)."""
    y = np.empty(len(x))
    s = x[0]
    for i, v in enumerate(x):
        s += (v - s) / tau
        y[i] = s
    return y


def runs(mask, min_len=1, gap=0):
    """[(start, end)] of the True stretches, end exclusive; stretches closer than gap are merged."""
    m = np.concatenate(([0], mask.astype(int), [0]))
    e = np.flatnonzero(np.diff(m))
    out = []
    for a, b in zip(e[::2], e[1::2]):
        if out and a - out[-1][1] <= gap:
            out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return [(a, b) for a, b in out if b - a >= min_len]


class Flight:
    """A recording, by name. Missing columns read as zero (the recorder omits
    a column that was zero / false for the whole run)."""

    def __init__(self, path):
        self.path = str(path)
        self.d, self.n = load_csv(path)
        c = self.get
        self.t = np.arange(self.n) / HZ
        # ---- states
        self.v, self.vz = c('horizSpd'), c('vertSpd')
        self.pitch, self.roll = c('ptch') * math.tau, c('roll') * math.tau
        self.has_rates = 'pitchRate' in self.d and 'rollRate' in self.d
        self.p, self.q, self.r = (c('rollRate') * math.tau, c('pitchRate') * math.tau,
                                  c('yawRate') * math.tau)
        self.pRef, self.qRef = c('rollRef') * math.tau, c('pitchRef') * math.tau
        self.lat = c('latSpd')                                 # body lateral speed (ID runs only)
        self.aoa_meas = c('aoa') * math.tau                    # measured angle of attack (ID runs only)
        # ID runs: which single-actuator test is active (1 jets, 2 cyclic, 3 collective, 4 diff
        # collective, 5 rear trim diff, 6 diff cyclic, 7 rear couple, 8 rear common, 9 front diff,
        # 10 pivot; 21-24 stick doublets) and the program phase (2/6 hover, 4 transition, 5 plane)
        if 'idPhTest' in self.d:
            self.idcode, self.idphase = c('idPhTest') % 64, c('idPhTest') // 64
        else:
            self.idcode = sum(c('tst%d' % b) * b for b in (1, 2, 4, 8, 16, 32))
            self.idphase = c('ph1') + 2 * c('ph2') + 4 * c('ph4')
        self.pc = c('planeCmd')
        # ---- the physical actuators (what the craft sees, whatever the build's mixer)
        self.jetF = c('tF')                                    # front jet vertical trim
        self.jetR = (c('tRL') + c('tRR')) / 2                  # rear jet trims, common
        self.jetRd = (c('tRL') - c('tRR')) / 2                 # rear jet trims, differential
        self.cold = (c('colL') - c('colR')) / 2                # differential collective
        self.cycd = (c('cycL') - c('cycR')) / 2                # differential cyclic (0 in the INDI builds)
        # ---- the mixer, inverted (valid for the INDI builds on)
        self.jetP = -c('tF') / JET_FRONT_K                    # jet pitch pattern
        self.rollOut = (c('colL') - c('colR')) / 2 / DIFF_COL_K
        self.coll = (c('colL') + c('colR')) / 2               # collective, common
        self.thr = (c('colL') * np.abs(c('colL')) + c('colR') * np.abs(c('colR'))) / 2   # rotor thrust shape, signed
        self.cyc = c('cycL')
        self.defRL = (c('rLdefL') + c('rLdefR')) / 2
        self.defRR = (c('rRdefL') + c('rRdefR')) / 2
        self.rearC = (self.defRL + self.defRR) / 2            # rear common (thrust / brake)
        self.rearYaw = (self.defRR - self.defRL) / 2          # yaw couple
        self.strR = (c('rLdefL') - c('rLdefR')) / 2           # rear strafe differential
        self.frontC = (c('fdefL') + c('fdefR')) / 2
        self.strF = (c('fdefL') - c('fdefR')) / 2             # front strafe differential
        self.lever, self.boost = c('fanThr'), c('boostValve')
        self.pivot = c('pivotL')
        self.grip = np.minimum(c('podClutchL'), c('podClutchR'))
        self.pods = c('podSP') * (self.grip >= 0.999)         # RPS setpoint the fans see
        self.air = (c('onGnd') < 0.5) & (c('rotorClutch') > 0.5)
        # ---- derivatives
        self.dv, self.dvz = ddt(self.v), ddt(self.vz)
        self.dp, self.dq, self.dr = ddt(self.p), ddt(self.q), ddt(self.r)
        self.sign = self._direction()
        self.vf = self.sign * self.v                           # signed speed along the heading
        self.ffwd = self.sign * self.dv * np.cos(self.pitch) + (self.dvz + GRAV) * np.sin(self.pitch)
        self.gamma = np.arctan2(self.vz, np.maximum(self.vf, 1e-3))
        self.vtot = np.hypot(self.v, self.vz)
        self.alt = np.cumsum(self.vz) / HZ                     # height above the first sample
        sp, sr = np.sin(self.pitch), np.sin(self.roll)
        self.inv = self._inverted(sp, sr)                      # flying upside down (loops in agility)
        ud = np.where(self.inv, -1.0, 1.0)
        uy = ud * np.sqrt(np.clip(1 - sp ** 2 - sr ** 2, 1e-6, 1))   # the craft's up axis, vertical part
        self.tilt = np.degrees(np.arccos(uy))
        self.fnrm = ud * (-self.sign * self.dv * sp + (self.dvz + GRAV) * np.cos(self.pitch))
        # angle of attack at any bank, no sideslip assumed: the velocity then lies in the craft's
        # fwd/up plane, so sin(gamma) = sin(pitch) cos(a) - uy sin(a). Wings level: pitch - gamma
        self.alpha = ud * np.arccos(np.clip(np.sin(self.gamma) / np.hypot(sp, uy), -1, 1)) - np.arctan2(uy, sp)

    def get(self, name):
        return self.d.get(name, np.zeros(self.n))

    # The recording carries the elevations of the nose and of the right wing, which read the same
    # upright and inverted. The body rates settle it: d(sin pitch)/dt = q * up.y + r * right.y, so
    # wherever the pitch rate is large enough the sign of up.y follows; it is held in between.
    def _inverted(self, sp, sr):
        inv = np.zeros(self.n, bool)
        if not self.has_rates:
            return inv
        est = (ddt(sp) - self.r * sr) / np.where(np.abs(self.q) > 0.15, self.q, np.inf)
        state = False
        for i in range(self.n):
            if abs(est[i]) > 0.3:
                state = est[i] < 0
            inv[i] = state
        return inv

    # horizSpd is a magnitude: split the run at its near-zero minima and vote
    # each piece from what attitude and jets were pushing (where drag is small).
    def _direction(self):
        v = smooth(self.v, 5)
        push = (-GRAV * np.tan(np.clip(self.pitch, -1.2, 1.2))
                + 450 * (NULL_R - self.rearC) + 70 * self.frontC + 150 * self.lever)
        cuts = [0] + [i for i in range(2, self.n - 2)
                      if v[i] < 3 and v[i] <= v[i - 1] and v[i] < v[i + 1]] + [self.n]
        sign = np.ones(self.n)
        self.pieces = []
        for a, b in zip(cuts[:-1], cuts[1:]):
            if b - a < 6:
                continue
            w = (np.abs(push[a:b]) > 3) & (v[a:b] < 25)
            vote = float(np.sum(push[a:b][w] * self.dv[a:b][w]))
            s = -1 if vote < 0 and v[a:b].max() < 40 else 1
            sign[a:b] = s
            self.pieces.append((a, b, s))
        return sign
