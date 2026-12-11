"""Read one flight of the automatic identification build (src/hybrid-fcs-id.lua +
src/input-processor-id.lua).

Stormworks: Build and Rescue (sandbox video game); offline analysis of an in-game telemetry
recording of a player-built VTOL.

    python tools/fit_id4.py [recording.csv] [section ...]
        sections: flight (default), act, coll, thrust, laws, all

The build flies a fixed order of segments (PROG in src/input-processor-id.lua, read from there) with
random sticks, levers and actuator excitation inside each. The recording carries the program
clock with the seed (idClk = seed x 10000 + tick), the body velocity at the CoM, the nose and
right-wing elevation and the inverted flag (so the whole gravity vector), the pitch-rate reference,
and every actuator. Sections:
  flight  per segment: where it flew, what it covered, departures
  act     actuator effectiveness by regime, every group moved apart by the excitation; both sides
          high-passed (0.5 s), the actuators 5.5 ticks old (the dead time)
  coll    the rotors' lift against the delay by regime; the pods' pivots with the pods steady at 1000 RPS
  thrust  the pods' switching jolts, and the speed each thrust stage settles at
  laws    what the laws did with it: agility rate tracking and the AoA floor, releases, the plane
          law's AoA, the brake, position hold, zero-g's drift
"""
import csv
import math
import pathlib
import re
import sys

import numpy as np

HZ, G, TAU = 60, 30.0, math.tau
DEG = 360.0
ROOT = pathlib.Path(__file__).resolve().parent.parent


def prog(path=None):
    """the segment start ticks and names from the build that flew the recording: an older program
    (kept outside this repo) for a recording without the podRamp bool, else src's"""
    src = ROOT / 'src' / 'input-processor-id.lua'
    if path:
        with open(path, newline='') as f:
            if 'podRamp' not in f.readline():
                src = ROOT / 'sim' / 'ref' / 'input-processor-id-flight30.lua'
    txt = src.read_text(encoding='utf-8')
    rows = re.findall(r'^\s*\{\s*(\d+),.*?\},\s*--\s*(.*)$', txt, re.M)
    end = re.search(r'^PEND = (\d+)', txt, re.M)
    return [int(a) for a, _ in rows], [b.strip() for _, b in rows], int(end.group(1)) if end else 5520


def load(path):
    with open(path, newline='') as f:
        rows = list(csv.reader(f))
    head, body = rows[0], rows[1:]

    def num(x):
        return 1.0 if x in ('true', 'True') else 0.0 if x in ('false', 'False', '') else float(x)
    a = np.array([[num(x) for x in r] for r in body if len(r) == len(head)])
    d = {h: a[:, i] for i, h in enumerate(head)}
    return lambda k: d.get(k, np.zeros(len(a))), len(a)


def smooth(x, w):
    return np.convolve(x, np.ones(w) / w, mode='same')


def hp(x, w=31):
    return x - smooth(x, w)


def ddt(x):
    return np.gradient(x) * HZ


def lag(x, k):
    return np.concatenate((np.full(k, x[0]), x[:-k])) if k > 0 else x


def dly(x):
    """the actuator as the craft feels it: 5.5 ticks old"""
    return (lag(x, 5) + lag(x, 6)) / 2


def runs(mask, min_len=1):
    m = np.concatenate(([0], mask.astype(int), [0]))
    e = np.flatnonzero(np.diff(m))
    return [(a, b) for a, b in zip(e[::2], e[1::2]) if b - a >= min_len]


def fit(y, cols, names, m, w=6):
    A = np.column_stack([c[m] for c in cols])
    sd = A.std(axis=0)
    keep = sd > 1e-4
    A, names = A[:, keep], [n for n, k in zip(names, keep) if k]
    if m.sum() < 60 or A.shape[1] == 0:
        return {}, 0.0, int(m.sum())
    c, *_ = np.linalg.lstsq(A, y[m], rcond=None)
    res = y[m] - A @ c
    r2 = 1 - (res ** 2).sum() / max(((y[m] - y[m].mean()) ** 2).sum(), 1e-12)
    cov = np.linalg.pinv(A.T @ A) * (res ** 2).sum() / max(len(res) / w - len(c), 1)
    return dict(zip(names, zip(c, np.sqrt(np.abs(np.diag(cov)))))), r2, int(m.sum())


def show(title, out, r2, n, unit):
    print('  %-30s R^2 %.2f  n %4d  (%s)' % (title, r2, n, unit))
    for k, (c, se) in out.items():
        flag = '' if abs(c) > 2 * se else '   (not resolved)'
        print('      %-26s %+10.1f  +- %-8.1f%s' % (k, c, se, flag))


class Rec:
    def __init__(self, path):
        c, n = load(path)
        self.c, self.n, self.path = c, n, path
        clk = c('idClk')
        self.T, self.seed = clk % 10000, np.floor(clk / 10000)
        self.P0, self.NAMES, self.PEND = prog(path)
        self.seg = np.array([max([i for i, p in enumerate(self.P0) if t > p] or [-1]) if 0 < t <= self.PEND
                             else (len(self.P0) if t > self.PEND else -1) for t in self.T])
        # rates deg/s, body velocity, flow angles
        self.p, self.q, self.r = c('rollRate') * DEG, c('pitchRate') * DEG, c('yawRate') * DEG
        self.vx, self.vy, self.vz = c('latSpd'), c('upSpd'), c('fwdSpd')
        self.V = np.sqrt(self.vx ** 2 + self.vy ** 2 + self.vz ** 2)
        vf = np.maximum(np.abs(self.vz), 1.0)
        self.al = np.degrees(np.arctan2(-self.vy, vf))
        self.be = np.degrees(np.arctan2(self.vx, vf))
        # gravity: world-up in body axes (right, up, forward)
        self.ux, self.uz = np.sin(c('ptch') * 0 + c('roll') * TAU), np.sin(c('ptch') * TAU)
        self.uy = np.where(c('inv') > 0.5, -1, 1) * np.sqrt(np.clip(1 - self.ux ** 2 - self.uz ** 2, 0, 1))
        wx, wy, wz = -np.radians(self.q), np.radians(self.r), np.radians(self.p)
        # specific force along the body axes (m/s^2): what the actuators and the air push
        self.fx = ddt(self.vx) + (wy * self.vz - wz * self.vy) + G * self.ux
        self.fy = ddt(self.vy) + (wz * self.vx - wx * self.vz) + G * self.uy
        self.fz = ddt(self.vz) + (wx * self.vy - wy * self.vx) + G * self.uz
        self.vup = self.vx * self.ux + self.vy * self.uy + self.vz * self.uz          # world vertical speed
        self.h = np.cumsum(self.vup) / HZ
        self.dp, self.dq, self.dr = ddt(self.p), ddt(self.q), ddt(self.r)
        # actuators
        cL, cR = c('colL'), c('colR')
        self.col = (cL + cR) / 2
        self.thrL, self.thrR = cL * np.abs(cL), cR * np.abs(cR)
        self.thr = (self.thrL + self.thrR) / 2
        self.cyc = (c('cycL') + c('cycR')) / 2
        self.cycd = (c('cycL') - c('cycR')) / 2
        self.tF = c('tF')
        self.rC, self.rD = (c('tRL') + c('tRR')) / 2, (c('tRL') - c('tRR')) / 2
        self.dRL = (c('rLdefL') + c('rLdefR')) / 2
        self.dRR = (c('rRdefL') + c('rRdefR')) / 2
        self.strR = (c('rLdefL') - c('rLdefR') + c('rRdefL') - c('rRdefR')) / 4
        self.rearC = (self.dRL + self.dRR) / 2
        self.couple = (self.dRR - self.dRL) / 2
        self.pivC = (c('pivotL') + c('pivotR')) / 2
        self.pivD = (c('pivotL') - c('pivotR')) / 2
        self.pods = (c('podSP') / 1000) ** 2 * (np.minimum(c('podClutchL'), c('podClutchR')) > 0.999)
        self.pc = c('planeCmd')
        self.air = (c('onGnd') < 0.5) & (self.T > 0)


def sec_flight(R):
    c = R.c
    print('FLIGHT  seed %d, enable at sample %d, program clock to %d (%s)'
          % (R.seed[R.T > 0][0], np.argmax(R.T > 0), R.T.max(),
             'complete' if R.T.max() >= R.PEND else 'NOT complete'))
    print('  %-24s %5s %11s %11s %6s %13s %6s %13s %8s %10s %10s %5s %5s'
          % ('segment', 's', 'height m', 'V m/s', 'inv s', 'AoA (V>40)', 'slip', 'collective', 'peak', 'tilt st',
             'fan thr', 'exc', 'hold'))
    for i in range(len(R.NAMES) + 1):
        m = R.seg == i
        if m.sum() < 2:
            continue
        nm = R.NAMES[i] if i < len(R.NAMES) else 'after the program'
        f = m & (R.V > 40)
        aoa = '%+5.1f..%+5.1f' % (R.al[f].min(), R.al[f].max()) if f.sum() else '      -      '
        slip = '%5.1f' % np.abs(R.be[f]).max() if f.sum() else '   - '
        pk = np.max(np.abs(np.column_stack((R.p[m], R.q[m], R.r[m]))))
        print('  %2d %-21s %5.1f %5.0f..%-5.0f %4.0f..%-4.0f %5.1f %13s %6s %+5.2f..%+5.2f %5.0f d/s %4.2f..%4.2f %4.2f..%4.2f %4.0f%% %4.0f%%'
              % (i + 1, nm[:21], m.sum() / HZ, R.h[m].min(), R.h[m].max(), R.V[m].min(), R.V[m].max(),
                 c('inv')[m].sum() / HZ, aoa, slip, R.col[m].min(), R.col[m].max(), pk, R.pc[m].min(), R.pc[m].max(),
                 c('fanThr')[m].min(), c('fanThr')[m].max(), 100 * c('exc')[m].mean(), 100 * c('posHold')[m].mean()))
    big = np.max(np.abs(np.column_stack((R.p, R.q, R.r))), axis=1)
    dep = runs(big > 300, 2)
    print('  rates over 300 deg/s: ' + (', '.join('t=%d-%d (%s, peak %.0f)' % (R.T[a], R.T[b - 1], R.NAMES[R.seg[a]] if 0 <= R.seg[a] < len(R.NAMES) else '-',
                                                                         big[a:b].max()) for a, b in dep) or 'none'))
    lo = R.T > 1440
    print('  lowest after 24 s: %.0f m above the enable (t=%d); top speed %.0f m/s; highest %.0f m'
          % (R.h[lo].min(), R.T[lo][np.argmin(R.h[lo])], R.V.max(), R.h.max()))


def regress(R, m, title):
    """every actuator group, high-passed, by axis, over mask m"""
    H, D = hp, dly
    V2 = np.where(R.vz > 0, (R.vz / 100) ** 2, 0)
    V1 = R.V / 100
    hng = lambda d, k: np.maximum(0, d - k)
    print()
    print('=== %s   %.1f s, V %.0f..%.0f m/s, collective %+.2f..%+.2f, pods %s, inverted %.1f s'
          % (title, m.sum() / HZ, R.V[m].min(), R.V[m].max(), R.col[m].min(), R.col[m].max(),
             'at 1000 RPS %.1f s' % ((R.pods[m] > 0.5).sum() / HZ), R.c('inv')[m].sum() / HZ))
    cyc, thr = D(R.cyc), D(R.thr)
    show('PITCH', *fit(H(R.dq), [H(D(R.tF)), H(D(R.rC)), H(cyc), H(cyc * thr), H(D(R.cycd)), H(thr),
                                 H(D(R.pivC) * D(R.pods)), H(D(R.pivC) * (1 - D(R.pods))),
                                 H(V2 * R.al), H(V1 * R.q), H(R.p * R.r / 100)],
                     ['front trim', 'rear trims', 'cyclic', 'cyclic x c|c|', 'cyclic L-R', 'rotor thrust',
                      'pivot x pods 1000', 'pivot (hover pods)', 'V2 x AoA', 'V x q', 'p x r /100'], m), 'deg/s^2 per unit')
    show('ROLL', *fit(H(R.dp), [H(D(R.rD)), H(D(R.thrL - R.thrR) / 4), H(D(R.cycd)), H(D(R.cycd) * thr), H(D(R.strR)),
                                H(D(R.pivD) * D(R.pods)), H(V2 * R.be), H(V1 * R.p)],
                     ['rear trims apart', 'rotor thrust apart /4', 'cyclic L-R', 'cyclic L-R x c|c|', 'strafe diff',
                      'pivot apart x pods', 'V2 x slip', 'V x p'], m), 'deg/s^2 per unit')
    dRL, dRR = D(R.dRL), D(R.dRR)
    show('YAW', *fit(H(R.dr), [H(dRR - dRL), H(hng(dRR, 0.6) - hng(dRL, 0.6)), H(D(R.strR)), H(D(R.cycd)),
                               H(D(R.cycd) * thr), H(D(R.pivD) * D(R.pods)), H(D(R.pivD) * (1 - D(R.pods))),
                               H(V2 * R.be), H(V1 * R.r)],
                     ['couple (dRR-dRL)', 'couple above 0.6', 'strafe diff', 'cyclic L-R', 'cyclic L-R x c|c|',
                      'pivot apart x pods', 'pivot apart (hover)', 'V2 x slip', 'V x r'], m), 'deg/s^2 per unit')
    show('UP-FORCE', *fit(H(R.fy), [H(D(R.tF)), H(D(R.rC)), H(thr), H(cyc), H(D(R.pivC) * D(R.pods)), H(V2 * R.al)],
                          ['front trim', 'rear trims', 'rotor thrust', 'cyclic', 'pivot x pods', 'V2 x AoA'], m), 'm/s^2 per unit')
    show('SIDE FORCE', *fit(H(R.fx), [H(D(R.strR)), H(D(R.cycd)), H(D(R.pivD) * D(R.pods)), H(D(R.thrL - R.thrR)),
                                      H(V2 * R.be)],
                            ['strafe diff', 'cyclic L-R', 'pivot apart x pods', 'rotor thrust apart', 'V2 x slip'], m),
         'm/s^2 per unit')


def sec_act(R):
    a = R.air & (R.T > 300) & (R.T <= R.PEND)
    exc = R.c('exc') > 0.5
    zg = R.c('zeroG') > 0.5
    print()
    print('ACTUATORS (high-passed 0.5 s, actuators 5.5 ticks old; excitation segments only)')
    blocks = (('hover posture, slow (<25 m/s)', a & exc & ~zg & (R.pc < 0.05) & (R.V < 25)),
              ('hover posture, 25-120 m/s', a & exc & ~zg & (R.pc < 0.05) & (R.V >= 25)),
              ('partial tilt (0.05-0.95)', a & exc & ~zg & (R.pc >= 0.05) & (R.pc < 0.95)),
              ('plane posture', a & exc & ~zg & (R.pc >= 0.95)),
              ('zero-g at speed (>60 m/s)', a & exc & zg & (R.V > 60)),
              ('zero-g, hover (<60 m/s)', a & exc & zg & (R.V <= 60)))
    for nm, m in blocks:
        if m.sum() > 120:
            regress(R, m, nm)


def main(argv):
    S = ('flight', 'act', 'coll', 'thrust', 'laws', 'all')
    path = argv[1] if len(argv) > 1 and argv[1] not in S else 'data/data.csv'
    secs = [s for s in argv[1:] if s in S] or ['flight']
    R = Rec(path)
    print(path)
    if 'flight' in secs or 'all' in secs:
        sec_flight(R)
    if 'act' in secs or 'all' in secs:
        sec_act(R)
    if 'coll' in secs or 'all' in secs:
        sec_coll(R)
    if 'thrust' in secs or 'all' in secs:
        sec_thrust(R)
    if 'laws' in secs or 'all' in secs:
        sec_laws(R)


def sec_coll(R):
    """the rotors' lift against the delay, by regime, and the pods' pivots with the pods steady"""
    print()
    print('ROTOR LIFT by regime, per unit thrust shape (c|c|), against the delay (ticks): fast (0.5 s) / slow (1 s) high-pass')
    V2 = np.where(R.vz > 0, (R.vz / 100) ** 2, 0)
    L = lambda x, k: (lag(x, k) + lag(x, k + 1)) / 2
    exc, zg = R.c('exc') > 0.5, R.c('zeroG') > 0.5
    base = R.air & exc & (R.T <= R.PEND)
    for nm, m in (('hover posture <25 m/s', base & ~zg & (R.pc < 0.05) & (R.V < 25)),
                  ('hover posture 25-120', base & ~zg & (R.pc < 0.05) & (R.V >= 25)),
                  ('plane posture >200 m/s', base & ~zg & (R.pc >= 0.95) & (R.V > 200)),
                  ('zero-g <60 m/s', base & zg & (R.V < 60))):
        if m.sum() < 120:
            continue
        for w in (31, 61):
            s = []
            for k in (3, 5, 7, 9, 12, 16, 20):
                o, r2, n = fit(hp(R.fy, w), [hp(L(R.thr, k), w), hp(dly(R.rC), w), hp(V2 * R.al, w)], ['thr', 'jets', 'aoa'], m)
                s.append('%d:%+4.0f' % (k + .5, o.get('thr', (0, 0))[0]))
            print('  %-24s hp %.1f s  %s   (R^2 %.2f)' % (nm, w / 60, '  '.join(s), r2))
    on = (R.pods > 0.5).astype(float)
    m = R.air & exc & (R.pc >= 0.95) & (np.convolve(on, np.ones(150))[:R.n] >= 150) & (R.T <= R.PEND)
    print()
    print('POD PIVOTS with the pods at 1000 RPS for 2.5 s or more: %.1f s, V %s; pivots 6.5 ticks old (best fit; jets 5.5)'
          % (m.sum() / HZ, '%.0f..%.0f' % (R.V[m].min(), R.V[m].max()) if m.sum() else '-'))
    if m.sum() > 60:
        P = lambda x: (lag(x, 6) + lag(x, 7)) / 2
        show('PITCH', *fit(hp(R.dq), [hp(P(R.pivC)), hp(dly(R.rC)), hp(dly(R.cyc) * dly(R.thr)), hp(V2 * R.al), hp(R.V / 100 * R.q)],
                           ['pivots together', 'rear trims', 'cyclic x c|c|', 'V2 x AoA', 'V x q'], m), 'deg/s^2 per unit')
        show('ROLL', *fit(hp(R.dp), [hp(P(R.pivD)), hp(dly(R.rD)), hp(dly(R.thrL - R.thrR) / 4), hp(R.V / 100 * R.p)],
                          ['pivots apart', 'rear trims apart', 'rotor thrust apart /4', 'V x p'], m), 'deg/s^2 per unit')
        show('YAW', *fit(hp(R.dr), [hp(P(R.pivD)), hp(dly(R.couple)), hp(dly(R.strR)), hp(V2 * R.be), hp(R.V / 100 * R.r)],
                         ['pivots apart', 'couple', 'strafe diff', 'V2 x slip', 'V x r'], m), 'deg/s^2 per unit')


def sec_thrust(R):
    """the thrust stages at speed: the pods' switching jolts, and the speed each stage settles at"""
    c = R.c
    print()
    print('POD SWITCHES (podSP 6 <-> 1000, through 500): the speed jump that follows (ticks to its peak, peak m/s^2,'
          ' change over 0.25 s / 1 s); RAMPED = the ID build slewed the setpoint (podRamp)')
    sp = c('podSP')
    for i in np.flatnonzero((sp[1:] > 500) != (sp[:-1] > 500)) + 1:
        b = min(i + 60, R.n - 1)
        dv = ddt(R.V)[i:b]
        k = int(np.argmax(np.abs(dv)))
        print('  t=%5d pods %s%s at %3.0f m/s: peak %+5.0f m/s^2 at +%d ticks; %+5.1f m/s in 0.25 s, %+5.1f in 1 s; pitch rate %+4.0f..%+4.0f deg/s'
              % (R.T[i], 'ON ' if sp[i] > 500 else 'OFF', ' RAMPED' if c('podRamp')[i] > 0.5 else '', R.V[i - 1], dv[k], k, R.V[min(i + 15, R.n - 1)] - R.V[i - 1],
                 R.V[b] - R.V[i - 1], R.q[i:b].min(), R.q[i:b].max()))
    dV = smooth(ddt(R.V), 30)
    gam = np.degrees(np.arcsin(np.clip(R.vup / np.maximum(R.V, 1), -1, 1)))
    st = R.air & (R.pc >= 0.95) & (c('zeroG') < 0.5) & (c('brake') < 0.5) & (np.abs(dV) < 4) & (R.V > 150) & (np.abs(R.al) < 4)
    print('STEADY SPEED by stage (plane posture, |dV/dt| < 4 for 0.5 s): fan throttle, boost, pods -> speed, flight path angle')
    for a, b in runs(st, 30):
        print('  fan %.2f  boost %d  pods %d  ->  %5.1f m/s at %+5.1f deg  (%.1f s, t=%d)'
              % (c('fanThr')[a:b].mean(), c('boostValve')[a:b].mean() > 0, sp[a:b].mean() > 500, R.V[a:b].mean(),
                 gam[a:b].mean(), (b - a) / HZ, R.T[a]))


def holds(R, on, m, minlen):
    """stretches where the boolean stick channel `on` is held, inside mask m"""
    return [(a, b) for a, b in runs(on & m, minlen)]


def sec_laws(R):
    c = R.c
    agl = (c('inAgl') > 0.5) & (c('zeroG') < 0.5) & R.air
    print()
    print('AGILITY (not zero-g): stick holds of 0.4 s or more, the last 0.25 s of each; release = 15 ticks after')
    floor = lambda V: np.interp(V, (200, 350), (-7, -4))
    for nm, ch, sgn in (('W', 'stkW', -1), ('S', 'stkS', 1)):
        rows = []
        for a, b in holds(R, c(ch) > 0.5, agl & (R.V > 150), 24):
            w = slice(b - 15, b)
            rel = min(b + 15, R.n - 1)
            free = c('stkW')[b:rel].max() + c('stkS')[b:rel].max() + c('stkUp')[b:rel].max() + c('stkDn')[b:rel].max() == 0
            rows.append((R.V[a], R.q[w].mean(), R.al[a:b].min(), R.al[a:b].max(), c('aoaOn')[a:b].mean(),
                         R.q[rel] if free else np.nan, (b - a) / HZ, c('pitchRef')[w].mean() * DEG, floor(R.V[a])))
        if rows:
            print('  %s  %d holds   V m/s   q deg/s  ref     AoA min..max (floor)   floor on   q 0.25 s after release   hold s' % (nm, len(rows)))
            for r in rows:
                print('        %5.0f   %+6.1f  %+6.1f   %+5.1f..%+5.1f (%+4.1f)    %3.0f%%      %s     %.2f'
                      % (r[0], r[1], r[7], r[2], r[3], r[8], 100 * r[4], '%+6.1f' % r[5] if r[5] == r[5] else '  (busy)', r[6]))
    for nm, chs in (('roll (A/D)', ('stkA', 'stkD')), ('yaw', ('stkYawL', 'stkYawR'))):
        rows = []
        for ch in chs:
            for a, b in holds(R, c(ch) > 0.5, agl & (R.V > 150), 30):
                rows.append((R.V[a], np.abs(R.p[a:b]).max(), np.abs(R.r[a:b]).max(), np.abs(R.be[a:b]).max(), (b - a) / HZ,
                             (c('stkW')[a:b] + c('stkS')[a:b]).max() > 0))
        if rows:
            r = np.array(rows, float)
            print('  %-11s %2d holds at %3.0f-%3.0f m/s: peak roll rate %3.0f deg/s (mean of peaks %3.0f), peak yaw rate %3.0f, sideslip to %4.1f deg; %d with W/S'
                  % (nm, len(r), r[:, 0].min(), r[:, 0].max(), r[:, 1].max(), r[:, 1].mean(), r[:, 2].max(), r[:, 3].max(), r[:, 5].sum()))
    trk = agl & (R.V > 150)
    e = R.q - c('pitchRef') * DEG
    print('  pitch tracking at speed: rms (q - pitchRef) %.1f deg/s fast (0.5 s high-pass), %.1f overall; AoA %.1f..%.1f deg, below the floor %.2f s (worst %.1f deg past)'
          % (np.sqrt((hp(e)[trk] ** 2).mean()), np.sqrt((e[trk] ** 2).mean()), R.al[trk].min(), R.al[trk].max(),
             (trk & (R.al < floor(R.V))).sum() / HZ, (floor(R.V) - R.al)[trk].max()))

    pl = R.air & (c('inAgl') < 0.5) & (c('zeroG') < 0.5) & (R.pc >= 0.95)
    print()
    print('PLANE LAW: AoA by speed band (min / max deg), and the W/S inputs there')
    for lo, hi in ((60, 150), (150, 250), (250, 400)):
        m = pl & (R.V >= lo) & (R.V < hi)
        if m.sum() > 10:
            print('  %3d-%3d m/s %4.1f s: AoA %+5.1f..%+5.1f, |q| to %3.0f deg/s, W held %.1f s, S held %.1f s, collective %+.2f..%+.2f'
                  % (lo, hi, m.sum() / HZ, R.al[m].min(), R.al[m].max(), np.abs(R.q[m]).max(), (m & (c('stkW') > 0.5)).sum() / HZ,
                     (m & (c('stkS') > 0.5)).sum() / HZ, R.col[m].min(), R.col[m].max()))

    print()
    print('SHAKE: the strongest rate oscillation 3-8 Hz by regime (rms of the 3-8 Hz band, deg/s, and its peak frequency)')
    for nm, m in (('hover posture', R.air & (R.pc < 0.05) & (c('zeroG') < 0.5)), ('partial tilt', R.air & (R.pc >= 0.05) & (R.pc < 0.95) & (c('zeroG') < 0.5)),
                  ('plane law', pl), ('agility', agl)):
        out = []
        for ax, x in (('roll', R.p), ('pitch', R.q), ('yaw', R.r)):
            best = (0, 0)
            for a, b in runs(m, 128):
                seg = x[a:b] - x[a:b].mean()
                F = np.abs(np.fft.rfft(seg * np.hanning(len(seg)))) ** 2
                f = np.fft.rfftfreq(len(seg), 1 / HZ)
                band = (f >= 3) & (f <= 8)
                if band.any():
                    rms = math.sqrt(2 * F[band].sum() / (np.hanning(len(seg)) ** 2).sum() / len(seg))
                    if rms > best[0]:
                        best = (rms, f[band][np.argmax(F[band])])
            out.append('%s %.1f at %.1f Hz' % (ax, best[0], best[1]))
        print('  %-14s %s' % (nm, ', '.join(out)))

    print()
    print('HANDOVERS (agility / zero-g off -> the attitude laws): attitude at the switch and the peak rate in the next second')
    sw = np.flatnonzero((c('inAgl')[:-1] > 0.5) & (c('inAgl')[1:] < 0.5)) + 1
    for i in sw:
        j = min(i + 60, R.n)
        print('  t=%d (%s): pitch %+5.1f, roll %+5.1f deg%s, V %3.0f m/s -> peak roll %4.0f, pitch %4.0f deg/s; posture %.2f'
              % (R.T[i], R.NAMES[R.seg[i]] if 0 <= R.seg[i] < len(R.NAMES) else '-', c('ptch')[i] * DEG, c('roll')[i] * DEG,
                 ' INVERTED' if c('inv')[i] > 0.5 else '', R.V[i], np.abs(R.p[i:j]).max(), np.abs(R.q[i:j]).max(), R.pc[i]))

    print()
    br = runs((c('brake') > 0.5) & R.air, 10)
    for a, b in br:
        j = min(b + 240, R.n)
        print('BRAKE t=%d-%d: %3.0f -> %3.0f m/s forward in %.1f s (%.0f m/s^2), backwards at most %.1f m/s in the next 4 s, posture %.2f -> %.2f'
              % (R.T[a], R.T[b - 1], R.vz[a], R.vz[b - 1], (b - a) / HZ, (R.vz[a] - R.vz[b - 1]) / max((b - a) / HZ, 0.01),
                 max(0, -R.vz[b:j].min()), R.pc[a], R.pc[min(j, R.n - 1)]))
    hold = runs((c('posHold') > 0.5) & R.air & (R.T > 240), 60)
    for a, b in hold:
        print('POSITION HOLD t=%d-%d (%.1f s): speed %.1f -> %.1f m/s, vertical %+.1f -> %+.1f m/s, |roll|,|pitch| to %.0f, %.0f deg'
              % (R.T[a], R.T[b - 1], (b - a) / HZ, R.V[a], R.V[b - 1], R.vup[a], R.vup[b - 1],
                 np.abs(c('roll')[a:b]).max() * DEG, np.abs(c('ptch')[a:b]).max() * DEG))
    zgm = (c('zeroG') > 0.5) & R.air
    nob = zgm & (c('stkUp') < 0.5) & (c('stkDn') < 0.5)
    print()
    print('ZERO-G: no burn %.1f s of %.1f; while not burning, vertical speed drifts %.1f m/s/s rms, the speed magnitude %.1f m/s/s rms (0.5 s means)'
          % (nob.sum() / HZ, zgm.sum() / HZ, np.sqrt((smooth(ddt(R.vup), 30)[nob] ** 2).mean()),
             np.sqrt((smooth(ddt(R.V), 30)[nob] ** 2).mean())))
    for nm, m in (('hover (<40 m/s)', nob & (R.V < 40)), ('at speed', nob & (R.V >= 40))):
        if m.sum() > 30:
            print('  %-16s %.1f s: vertical drift %+.1f m/s/s mean, inverted %.0f%% of it; upright %+.1f, inverted %+.1f m/s/s'
                  % (nm, m.sum() / HZ, smooth(ddt(R.vup), 30)[m].mean(), 100 * c('inv')[m].mean(),
                     smooth(ddt(R.vup), 30)[m & (c('inv') < 0.5)].mean() if (m & (c('inv') < 0.5)).any() else 0,
                     smooth(ddt(R.vup), 30)[m & (c('inv') > 0.5)].mean() if (m & (c('inv') > 0.5)).any() else 0))


if __name__ == '__main__':
    main(sys.argv)
