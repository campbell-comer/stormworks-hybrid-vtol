"""Fit the SV-1's motion model from the recording archive.

Stormworks: Build and Rescue (sandbox video game); offline identification of
how a player-built VTOL responds to its actuators, from in-game telemetry
recordings.

    python tools/fit_plant.py            fit, print the report, write sim/plant_fit.lua
    python tools/fit_plant.py --report   fit and print only

What is fitted, and from what
  Regressors are the physical actuators as recorded (jet trims, collective,
  cyclic, deflectors), so one fit covers every build's mixer.

  1 Dead time between an output write and the acceleration it causes.
  2 Effectiveness (fast part): angular / vertical acceleration per unit of each
    actuator, from every recording with rate channels (the INDI-era flights and
    the single-actuator ID runs). Both sides are high-passed (0.5 s) so
    trim, drag and every slow disturbance drop out, and with them the bias that
    closed-loop data puts on a plain regression. Pitch carries the airframe's
    own answer in the same fit (angle of attack and pitch rate): at speed the
    static stability acts inside the high-pass band, and left out it is booked
    against the jets (they then read 631 per unit at 350 m/s instead of 2013).
  3 Slow part: lift budget and standing moments, from the low-passed signals
    with (2) removed.
  4 Forward force: the rear jets' thrust curve is the yaw curve's shape (a yaw
    couple is differential fore/aft thrust) scaled on the three static rig
    points; boost, pods and drag are then fitted around it on the later
    flights. Two fan arrangements exist in the archive and are fitted apart:
    an older 63 RPS governor on the pod controller, and the fan on its own
    controller, driven by the lever.

  Every coefficient is printed with a jackknife standard error over flights and
  the fit's leave-one-flight-out R^2 (cv): a term that does not survive on
  flights it was not fitted on does not belong in the model.

Units: the report prints deg/s^2 (and m/s^2) per unit of actuator, the FCS's own
bookkeeping; sim/plant_fit.lua stores the same numbers (the simulator converts).
"""
import glob
import math
import os
import pathlib
import sys

import numpy as np

from flightdata import EXCLUDE, HZ, Flight, first_order, id_era, indi_era, lag, smooth, trail

ROOT = pathlib.Path(__file__).resolve().parent.parent
ARCH = ROOT / 'data' / 'archive'
D = np.degrees
NULL_R = 0.715       # rear deflector fore/aft null
DELAY = 5.5          # ticks, output write -> acceleration (section 1 checks it)
GOV = ('2026-11-18_20', '2026-11-21_02')   # the fan governor's era (recording stamps)
PODS_PIVOT = -23480  # deg/s^2 per (RPS/1000)^2 per unit of pivot (measured in pod cruise tests)
BOOST_KNEE = 2.0     # V/100 beyond which the boost's thrust no longer falls (form choice, see forward())
OWN_FROM = '2026-11-21_02'   # first build with the fan on its own controller, throttle = the recorded fanThr
FAN_SAT = 0.012      # fan throttle by which its low-speed thrust is nearly all there (from a slow throttle ramp)
FAN_TAU = 20         # ticks: the fan's spool-up as a first-order lag on its throttle
STATIC = ((0.50, 83.6), (0.70, 5.7), (0.75, -21.3))   # static rig: rear common -> m/s^2 (front at 0)


def ident(x):
    return x


def hp(x, w=31):
    return x - smooth(x, w)


def delayed(x, ticks=DELAY):
    """x delayed by a fractional number of ticks (linear interpolation)."""
    a = int(math.floor(ticks))
    w = ticks - a
    return (1 - w) * lag(x, a) + w * lag(x, a + 1)


def hinge(d, k):
    return np.maximum(0, d - k)


def free(f):
    """Zero-g and agility: free rotation, where pitch - path angle is not the angle of attack
    (rolling at incidence turns it into sideslip, which no recording carries)."""
    return (f.get('zeroG') > 0.5) | (f.get('inAgl') > 0.5)


class Data:
    """All flights end to end, with a flight id per sample."""

    def __init__(self, flights):
        self.fl = flights
        self.fid = self.cat(lambda f: np.full(f.n, flights.index(f)))
        self.air = self.cat(lambda f: f.air & self.sane(f))

    @staticmethod
    def sane(f):
        """False within 0.5 s of anything that is not flight: an impact or a tumble
        (rates past 150 deg/s, angular acceleration past 2500 deg/s^2), a jet trim on
        its stop, the water (the submerged flag, or speed collapsing at more than 150 m/s^2:
        rotors and fans are cut under water)."""
        bad = ((np.abs(D(f.p)) > 150) | (np.abs(D(f.q)) > 150) | (np.abs(D(f.r)) > 150)
               | (np.abs(D(f.dp)) > 2500) | (np.abs(D(f.dq)) > 2500) | (np.abs(D(f.dr)) > 2500)
               | (np.abs(f.jetR) > 0.97) | (np.abs(f.jetF) > 0.97) | (np.abs(f.dv) > 150) | (f.get('inSub') > 0.5))
        return smooth(bad.astype(float), 61) == 0

    def cat(self, fn):
        return np.concatenate([fn(f) for f in self.fl])

    def fit(self, y, cols, mask):
        """Least squares on the masked samples. Returns ([(name, coef, se)], r2, cv, n)."""
        cols = [(k, x) for k, x in cols if k == '1' or x[mask].std() > 1e-6]
        X = np.column_stack([x[mask] for _, x in cols])
        yy, ids = y[mask], self.fid[mask]
        c = np.linalg.lstsq(X, yy, rcond=None)[0]
        r2 = 1 - (yy - X @ c).var() / yy.var()
        cs, num, den = [], 0.0, 0.0
        for k in np.unique(ids):
            te = ids == k
            if te.sum() < 100:
                continue
            ck = np.linalg.lstsq(X[~te], yy[~te], rcond=None)[0]
            cs.append(ck)
            num += ((yy[te] - X[te] @ ck) ** 2).sum()
            den += ((yy[te] - yy[te].mean()) ** 2).sum()
        se = np.std(cs, axis=0) * math.sqrt(max(len(cs) - 1, 1)) if len(cs) > 1 else np.zeros(len(c))
        return [(k, ci, si) for (k, _), ci, si in zip(cols, c, se)], r2, (1 - num / den if den else float('nan')), int(mask.sum())


def line(title, res, unit=D):
    terms, r2, cv, n = res
    print('  %-36s R2 %.3f  cv %.3f  n %6d' % (title, r2, cv, n))
    for k, c, s in terms:
        print('      %-22s %+10.2f  +- %.2f' % (k, unit(c), unit(s)))
    return {k: float(unit(c)) for k, c, _ in terms}


def rotation(ds):
    """Sections 1-3: dead time, effectiveness, slow part. Angular terms come back in deg/s^2."""
    cat = ds.cat
    pc = cat(lambda f: f.pc)
    hov = 1 - pc
    V1 = cat(lambda f: f.vtot / 100)
    V2 = V1 ** 2
    col = cat(lambda f: delayed(f.coll))
    aft = np.clip((NULL_R - cat(lambda f: delayed(f.rearC))) / NULL_R, 0, 1)
    uy = cat(lambda f: np.cos(np.radians(f.tilt)))
    U = {k: cat(lambda f, k=k: delayed(getattr(f, k))) for k in
         ('jetR', 'jetRd', 'cold', 'cycd', 'cyc', 'coll', 'strR', 'defRL', 'defRR', 'pivot')}
    H = {k: cat(lambda f, k=k: hp(delayed(getattr(f, k)))) for k in
         ('jetR', 'jetRd', 'cold', 'cycd', 'cyc', 'coll', 'strR', 'rearYaw')}
    Y = {k: cat(lambda f, k=k: hp(getattr(f, k))) for k in ('dp', 'dq', 'dr', 'dvz')}
    ok = ds.air & (np.abs(cat(lambda f: f.cold)) < 0.345) & (np.abs(cat(lambda f: f.cyc)) < 0.98)
    idw = cat(lambda f: smooth(np.isin(f.idcode, (1, 2, 3)).astype(float), 31) > 0)
    P = {}

    print('\n1 DEAD TIME (ticks from the output write to the acceleration): R^2 at lag 3..9')
    for name, ykey, ukey, m in (('diff collective -> roll', 'dp', 'cold', ok),
                                ('rear couple -> yaw', 'dr', 'rearYaw', ok & (pc < 0.05) & cat(lambda f: f.v >= 40))):
        r2s = []
        for L in range(3, 10):
            u = cat(lambda f: hp(lag(getattr(f, ukey), L)))
            b = (u[m] @ Y[ykey][m]) / (u[m] @ u[m])
            r2s.append(1 - (Y[ykey][m] - b * u[m]).var() / Y[ykey][m].var())
        print('  %-26s %s' % (name, ' '.join('%.2f' % r for r in r2s)))

    print('\n2 EFFECTIVENESS (deg/s^2, or m/s^2 for heave, per unit of the physical actuator)')
    # Roll: differential collective and the rear trim differential move in a fixed ratio in normal
    # flight too, so the jets' share comes from the windows where each was stepped alone.
    idr = cat(lambda f: smooth(np.isin(f.idcode, (4, 5)).astype(float), 31) > 0)
    rid = line('ROLL, single-actuator windows', ds.fit(Y['dp'], [('cold*col', H['cold'] * col), ('jetRd', H['jetRd'])], ok & idr))
    P['roll'] = line('ROLL, rotors, all flights', ds.fit(Y['dp'] - np.radians(rid['jetRd']) * H['jetRd'],
                     [('cold*col', H['cold'] * col), ('cold*hov*V2', H['cold'] * hov * V2), ('strR', H['strR'])], ok))
    P['roll']['jetRd'] = rid['jetRd']
    # Pitch. The jets and the cyclic move in a fixed ratio except where one of them is on a stop,
    # so the samples at the cyclic's stop are kept: they are what separates the two at speed (the
    # ID windows only do it in the hover). The airframe's static stability and damping are fitted
    # in the same pass (see the header). The collective's small moment is the ID windows'.
    pid = line('PITCH, single-actuator windows (hover)', ds.fit(
        Y['dq'], [('jetR', H['jetR']), ('cyc', H['cyc']), ('col', H['coll'])], ok & idw))
    ha = cat(lambda f: hp(np.where((f.v > 25) & (f.sign > 0), D(f.alpha), 0) * (f.vtot / 100) ** 2))
    hq = cat(lambda f: hp(f.q * f.vtot / 100))
    air = [('V2*aoa', ha), ('V*q', hq)]
    rest = Y['dq'] - np.radians(pid['col']) * H['coll']
    # upright, inside 20 deg of incidence, and not in zero-g or agility (see free())
    okp = ds.air & ~cat(lambda f: f.inv | ((f.v > 25) & (np.abs(D(f.alpha)) > 20)) | free(f))
    pj = line('PITCH, all flights', ds.fit(rest, [('jetR', H['jetR']), ('cyc', H['cyc']), ('cyc*V2', H['cyc'] * V2)] + air, okp))
    print('      the jets by speed, plane posture: ' + '  '.join(
        '%d-%d m/s %+.0f' % (lo * 100, hi * 100, D(ds.fit(rest, [('jetR', H['jetR']), ('cyc', H['cyc'])] + air,
                                                              okp & (pc > 0.9) & (V1 >= lo) & (V1 < hi))[0][0][1]))
        for lo, hi in ((1.5, 2.2), (2.8, 3.2), (3.2, 3.7))))
    P['pitch'] = {'jetR': pj['jetR'], 'cyc': pj['cyc'], 'cyc*V2': pj['cyc*V2'], 'col': pid['col']}
    hd = {k: cat(lambda f, k=k: hp(hinge(delayed(f.defRR), k) - hinge(delayed(f.defRL), k))) for k in (-9, 0.6, 0.7)}
    P['yaw'] = line('YAW', ds.fit(Y['dr'], [('dDef', hd[-9]), ('dDef>0.6', hd[0.6]), ('dDef>0.7', hd[0.7]),
                                           ('strR', H['strR']), ('cycd*col', H['cycd'] * col)], ok))
    # rotor thrust shape: collective x |collective| per rotor (f.thr; negative collective pushes
    # down). In hover posture it grows with airspeed.
    col2 = cat(lambda f: hp(delayed(f.thr, 6)))
    col1 = cat(lambda f: hp(delayed(f.coll, 6)))
    lvl = ok & (uy > 0.94)
    jets = [('jetR', H['jetR'] * uy), ('jetR*tilt', H['jetR'] * pc * uy)]
    P['heave'] = line('HEAVE, rotor thrust ~ col x |col|', ds.fit(Y['dvz'], [('col^2', col2 * uy), ('col^2*hov*V2', col2 * hov * V2 * uy)] + jets, lvl), unit=ident)
    line('HEAVE, rotor thrust ~ col (compare)', ds.fit(Y['dvz'], [('col', col1 * uy), ('col*hov*V2', col1 * hov * V2 * uy)] + jets, lvl), unit=ident)

    print('\n3 SLOW PART (what is left once the actuators are taken out)')
    S = {k: cat(lambda f, k=k: smooth(getattr(f, k), 15)) for k in ('dp', 'dq', 'dr', 'fnrm')}
    fwd = cat(lambda f: f.sign) > 0
    ald = D(cat(lambda f: np.where(f.v > 25, f.alpha, 0))) * fwd
    roll, pq, pp, pr = cat(lambda f: f.roll), cat(lambda f: f.q), cat(lambda f: f.p), cat(lambda f: f.r)
    one = np.ones_like(V1)
    thr6 = cat(lambda f: delayed(f.thr, 6))
    hovpods = cat(lambda f: (f.grip > 0.5) * (f.get('podSP') < 30) * (f.get('podSP') / 10) ** 2) * np.sin(U['pivot'] * math.pi / 2)
    pods = cat(lambda f: (delayed(f.pods, 30) / 1000) ** 2)
    lev = cat(lambda f: delayed(f.lever, 8))
    bst = cat(lambda f: (trail(lag((f.boost > 0).astype(float), 7), 90) > 0).astype(float))
    m = ds.air & (np.abs(roll) < 0.35) & (np.abs(ald) < 20) & ~cat(lambda f: f.inv | free(f))
    hv = m & (V1 < 0.15) & (pc < 0.05)
    hj, hjt = P['heave']['jetR'], P['heave']['jetR*tilt']
    lift_y = S['fnrm'] / np.cos(roll) - (hj + hjt * pc) * U['jetR']
    P['hover'] = line('LIFT in the hover (m/s^2)', ds.fit(lift_y, [('1', one), ('col^2', thr6), ('hover pods', hovpods),
                                                                  ('vz', cat(lambda f: f.vz))], hv), unit=ident)
    hb = P['hover']
    aero_y = lift_y - hb['1'] - (hb['col^2'] + P['heave']['col^2*hov*V2'] * hov * V2) * thr6 - hb['hover pods'] * hovpods
    P['lift'] = line('LIFT from the airflow (m/s^2)', ds.fit(aero_y, [('V2', V2 * fwd), ('V2*aoa', V2 * ald), ('V2*aoa|aoa|', V2 * ald * np.abs(ald)),
                                                                     ('cruise pods', pods)], m & (V1 > 0.3)), unit=ident)
    r = P['roll']
    yp = (S['dp'] - np.radians(r['cold*col'] * col + r['cold*hov*V2'] * hov * V2) * U['cold']
          - np.radians(r['jetRd']) * U['jetRd'] - np.radians(r['strR']) * U['strR'])
    pt = P['pitch']
    yq = S['dq'] - np.radians(pt['jetR']) * U['jetR'] - np.radians(pt['cyc'] + pt['cyc*V2'] * V2) * U['cyc']
    yw = P['yaw']
    dd = U['defRR'] - U['defRL']
    yr = S['dr'] - np.radians(yw['dDef'] * dd + yw['dDef>0.6'] * (hinge(U['defRR'], .6) - hinge(U['defRL'], .6))
                              + yw['dDef>0.7'] * (hinge(U['defRR'], .7) - hinge(U['defRL'], .7)) + yw['strR'] * U['strR'])
    # The pods' pitch moment and the pivot trim that cancels it move together in every cruise, so
    # only their sum is in the data: the pivot's slope is held at its separately measured value.
    yq = yq - np.radians(PODS_PIVOT) * pods * U['pivot']
    stand = [('1', one), ('aft', aft), ('lever', lev), ('boost', bst), ('cruise pods', pods)]
    line('PITCH, static stability left free (compare)', ds.fit(yq, stand + [('V2*aoa', V2 * ald), ('V*q', V1 * pq)], m))
    yq = yq - np.radians(pj['V2*aoa']) * V2 * ald - np.radians(pj['V*q']) * V1 * pq
    P['pitchSlow'] = line('PITCH, standing moments (deg/s^2)', ds.fit(yq, stand, m))
    P['pitchSlow'].update({'V2*aoa': pj['V2*aoa'], 'V*q': pj['V*q'], 'pods*pivot': PODS_PIVOT})
    P['rollSlow'] = line('ROLL (deg/s^2)', ds.fit(yp, [('1', one), ('V*p', V1 * pp)], m))
    P['yawSlow'] = line('YAW (deg/s^2)', ds.fit(yr, [('1', one), ('V*r', V1 * pr)], m))
    lat = cat(lambda f: f.lat)
    beta = D(np.arcsin(np.clip(lat / np.maximum(V1 * 100, 20), -1, 1)))
    mb = m & cat(lambda f: np.full(f.n, 'latSpd' in f.d)) & (V1 > 0.4)
    yrb = yr - np.radians(P['yawSlow']['V*r']) * V1 * pr
    ypb = yp - np.radians(P['rollSlow']['V*p']) * V1 * pp
    P['beta'] = {'yaw': line('YAW vs sideslip (1 ID run)', ds.fit(yrb, [('1', one), ('V2*beta', V2 * beta)], mb))['V2*beta'],
                 'roll': line('ROLL vs sideslip (1 ID run)', ds.fit(ypb, [('1', one), ('V2*beta', V2 * beta)], mb))['V2*beta']}
    return P


def jet_curve(yaw):
    """One rear jet's fore/aft thrust curve (m/s^2 of craft acceleration): the yaw curve's
    slopes, scaled so that both jets together pass through the static rig points."""
    s = np.array([yaw['dDef'], yaw['dDef>0.6'], yaw['dDef>0.7']])

    def shape(c):          # both jets at common c, in yaw-curve units
        return -2 * (s[0] * (c - NULL_R) + s[1] * (max(0, c - .6) - (NULL_R - .6)) + s[2] * (max(0, c - .7) - (NULL_R - .7)))
    x = np.array([shape(c) for c, _ in STATIC])
    y = np.array([f for _, f in STATIC])
    k = float(x @ y / (x @ x))
    print('\n4 FORWARD FORCE')
    print('  rear jets: thrust curve = %.3f m/s^2 per deg/s^2 of the yaw curve; static points' % k)
    for (c, f), xi in zip(STATIC, x):
        print('      common %.2f: measured %+6.1f  curve %+6.1f' % (c, f, k * xi))
    print('      full aft (both at 0): %+.0f m/s^2;  full brake (both at 1): %+.0f m/s^2' % (k * shape(0), k * shape(1)))
    return {'k': k, 's': [float(v) for v in s * k]}


def forward(jc):
    files = sorted(glob.glob(str(ARCH / 'data_2026-11-1[4-9]*_hybrid-fcs*.csv')) + glob.glob(str(ARCH / 'data_2026-11-2*_hybrid-fcs*.csv')))
    fl = []
    for f in files:
        try:
            F = Flight(f)
        except ValueError:
            continue
        F.stamp = os.path.basename(f)[5:24]
        if F.v.max() >= 40 and F.stamp not in EXCLUDE:
            fl.append(F)
    ds = Data(fl)
    cat = ds.cat
    gov = cat(lambda f: np.full(f.n, GOV[0] <= f.stamp < GOV[1]))
    s = jc['s']

    def fj(d):
        return -(s[0] * (d - NULL_R) + s[1] * (hinge(d, .6) - (NULL_R - .6)) + s[2] * (hinge(d, .7) - (NULL_R - .7)))
    jets = cat(lambda f: fj(delayed(f.defRL)) + fj(delayed(f.defRR)))
    V1 = cat(lambda f: f.vtot / 100)
    V2 = V1 ** 2
    ald = D(cat(lambda f: np.where(f.v > 25, f.alpha, 0)))
    lev = cat(lambda f: delayed(f.frontC))        # front common = the thrust demand (lever) in every build
    bst = cat(lambda f: (trail(lag((f.boost > 0).astype(float), 7), 90) > 0).astype(float))
    pods = cat(lambda f: (delayed(f.pods, 30) / 1000) ** 2 * np.cos(delayed(f.pivot) * math.pi / 2))
    wind = cat(lambda f: ((f.grip > 0.5) & (f.pods < 30)).astype(float))
    y = cat(lambda f: smooth(f.ffwd, 15)) - jets
    m = (ds.air & (cat(lambda f: f.sign) > 0) & (np.abs(cat(lambda f: f.roll)) < 0.6) & (V1 > 0.15) & (np.abs(ald) < 25)
         & ~cat(lambda f: f.inv | free(f)))
    print('  %d flights from 2026-11-14 on; %d samples with the governed fan, %d with the fan on its own controller'
          % (len(fl), (m & gov).sum(), (m & ~gov).sum()))
    # Boost and pods are both on in nearly every sample above 200 m/s, so their split there is not
    # in the data (linear, kneed and quadratic boost laws all fit at cv 0.84 with drag anywhere
    # from 15 to 39 per (100 m/s)^2). The form kept is the physical one: a boost that fades with
    # airspeed up to BOOST_KNEE and is flat beyond, pods and drag coefficient constant.
    cols = [('lever', lev), ('boost', bst), ('boost*V', bst * np.minimum(V1, BOOST_KNEE)), ('pods', pods),
            ('drag', -V2), ('windmill', -wind * V2)]
    g = line('pod-control fan governor era (m/s^2), jets removed', ds.fit(y, cols, m & gov), unit=ident)
    g['boostKnee'] = BOOST_KNEE
    # The fan on its own controller (the front jets ride along with the lever and are in the same
    # numbers), on the recordings from its first build on, with the boost, pods and drag above
    # held. Its throttle mostly sets how fast it still pushes, not how hard: 1.2% of throttle is
    # already ~90 m/s^2 at low speed and nothing by ~170 m/s; 28% still pushes at 230. So it is
    # kept as a table: thrust a + b x V/100 at each throttle setting that was flown (idle band,
    # 0.28, full), linear in throttle between and below the first. Only the idle band was flown
    # over a range of speeds (15-155 m/s), so its slope b is used for the other two as well.
    own = m & ~gov & cat(lambda f: np.full(f.n, f.stamp >= OWN_FROM))
    thr = cat(lambda f: first_order(f.lever, FAN_TAU))
    yo = (y - g['boost'] * bst - g['boost*V'] * bst * np.minimum(V1, BOOST_KNEE) - g['pods'] * pods
          + g['drag'] * V2 + g['windmill'] * wind * V2)
    g['fan'] = []
    for name, lo, hi, node in (('to 0.06', 0.002, 0.06, FAN_SAT), ('0.2-0.4', 0.2, 0.4, 0.28), ('full', 0.9, 1.01, 1.0)):
        sat = np.minimum(thr / node, 1)
        b = own & (thr > lo) & (thr <= hi)
        if not g['fan']:
            r = line('fan + front jets, throttle %s (m/s^2)' % name, ds.fit(yo, [('1', sat), ('V', sat * V1)], b), unit=ident)
        else:
            r = line('fan + front jets, throttle %s, slope held' % name, ds.fit(yo - g['fan'][0][2] * sat * V1, [('1', sat)], b), unit=ident)
            r['V'] = g['fan'][0][2]
        g['fan'].append([node, r['1'], r['V']])
    g['fanTau'] = FAN_TAU
    full = 2 * sum(k * w for k, w in zip(s, (NULL_R, NULL_R - .6, NULL_R - .7)))
    top = max(v for v in np.arange(2, 5, 0.01) if full + g['fan'][-1][1] + g['fan'][-1][2] * v + g['boost'] + g['boost*V'] * BOOST_KNEE
              + g['pods'] - g['drag'] * v * v > 0)
    print('      rear jets at full aft %+.0f; terminal speed at full lever with the pods on: %.0f m/s (flown: 344-350)' % (full, top * 100))
    return g


def lua(v, ind=1):
    if isinstance(v, dict):
        pad = '    ' * ind
        return '{\n' + ''.join('%s["%s"] = %s,\n' % (pad, k, lua(x, ind + 1)) for k, x in v.items()) + '    ' * (ind - 1) + '}'
    if isinstance(v, (list, tuple)):
        return '{' + ', '.join(lua(x) for x in v) + '}'
    return repr(round(float(v), 6))


def main(argv):
    ds = Data(indi_era(ARCH) + id_era(ARCH))
    n_id = sum(1 for f in ds.fl if '-id_' in f.path)
    print('%d flights with rate channels (%d single-actuator ID runs), %d samples, %.0f min airborne and usable'
          % (len(ds.fl), n_id, len(ds.fid), ds.air.sum() / HZ / 60))
    P = rotation(ds)
    P['jets'] = jet_curve(P['yaw'])
    P['forward'] = forward(P['jets'])
    P['delay'] = DELAY
    if '--report' not in argv:
        out = ROOT / 'sim' / 'plant_fit.lua'
        out.write_text('-- GENERATED by tools/fit_plant.py from the recording archive: do not edit.\n'
                       '-- Game-context note: Stormworks sandbox VTOL; fitted response of the craft to its\n'
                       '-- actuators (deg/s^2 and m/s^2 per unit; speeds as V/100 m/s; angles in degrees).\n'
                       'return ' + lua(P) + '\n', encoding='utf-8')
        print('\nwrote %s' % out)


if __name__ == '__main__':
    main(sys.argv[1:])
