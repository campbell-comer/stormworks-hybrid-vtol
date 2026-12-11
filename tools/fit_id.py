"""Fit the craft from one flight of an earlier automatic identification build (the predecessor
of src/hybrid-fcs-id.lua).

Stormworks: Build and Rescue (sandbox video game); offline analysis of an in-game telemetry
recording of a player-built VTOL.

    python tools/fit_id.py [recording.csv]        (default: data/data.csv)
    python tools/fit_id.py <recording.csv> --model    write sim/plant_id.lua: what the simulator takes from it

The ID build throws independent random steps onto nine actuator groups while a built-in program
flies hover, plane flight, agility bursts and zero-g at any attitude, and it records the body
velocity and which way up the craft is. So, unlike a stick-flown recording:
  * front and rear jet trims move apart: each is fitted alone, in pitch and in lift
  * the collective goes over its whole range, positive and negative, also at speed
  * the flow direction is known at every attitude (angle of attack, sideslip, inflow through
    the rotors), so forces are fitted on the craft's own axes whatever its orientation

Per block of the program, with the actuators 5.5 ticks earlier:
    pitch / roll / yaw acceleration (deg/s^2)  and  force along craft-up / right (m/s^2,
    gravity taken out)  =  sum of coefficient x term
Rotation and the actuator part of the forces are fitted on both sides high-passed (0.5 s), the
airframe's own part of the up-force on the raw signals.
"""
import csv
import math
import pathlib
import sys

import numpy as np

HZ, G, TAU = 60, 30.0, math.tau
DEG = 360.0                      # turns -> degrees
BLOCKS = (('hover', 200, 1080), ('transition', 1080, 1500), ('plane', 1500, 3300),
          ('zero-g at speed', 3300, 3900), ('zero-g, hover', 4320, 5220))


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
    return np.concatenate((np.full(k, x[0]), x[:-k]))


def dly(x):
    """the actuator as the craft feels it: 5.5 ticks old"""
    return (lag(x, 5) + lag(x, 6)) / 2


def fit(y, cols, names, m):
    A = np.column_stack([c[m] for c in cols])
    sd = A.std(axis=0)
    keep = (sd > 1e-4) | ((sd == 0) & (np.abs(A).max(axis=0) > 0))      # moving columns, and a constant
    A, names = A[:, keep], [n for n, k in zip(names, keep) if k]
    c, *_ = np.linalg.lstsq(A, y[m], rcond=None)
    res = y[m] - A @ c
    r2 = 1 - (res ** 2).sum() / max(((y[m] - y[m].mean()) ** 2).sum(), 1e-12)
    # standard errors, with the residual's own correlation time taken as 6 ticks
    cov = np.linalg.pinv(A.T @ A) * (res ** 2).sum() / max(len(res) / 6 - len(c), 1)
    return dict(zip(names, zip(c, np.sqrt(np.abs(np.diag(cov)))))), r2, int(m.sum())


def show(title, out, r2, n, unit):
    print('  %-28s R^2 %.2f  n %d  (%s)' % (title, r2, n, unit))
    for k, (c, se) in out.items():
        print('      %-22s %+10.2f  +- %.2f' % (k, c, se))


def main(path):
    c, n = load(path)
    T = c('idT')
    p, q, r = c('rollRate') * DEG, c('pitchRate') * DEG, c('yawRate') * DEG       # deg/s
    vx, vy, vz = c('latSpd'), c('upSpd'), c('fwdSpd')                              # body, m/s
    V = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2)
    V1, V2 = V / 100, (V / 100) ** 2
    # world-up in body axes; specific force = body acceleration with gravity taken out
    ux, uy = np.sin(c('roll') * TAU), c('upY')
    wx, wy, wz = -np.radians(q), np.radians(r), np.radians(p)                      # body rate vector
    fx = ddt(vx) + (wy * vz - wz * vy) + G * ux
    fy = ddt(vy) + (wz * vx - wx * vz) + G * uy
    # flow angles (deg): attack and sideslip in forward flight, bounded for the fit
    vf = np.maximum(np.abs(vz), 1.0)
    al = np.degrees(np.arctan2(-vy, vf))
    be = np.degrees(np.arctan2(vx, vf))
    fwd = (vz > 40) & (np.abs(al) < 25) & (np.abs(be) < 25)
    Vf2 = np.where(vz > 0, (vz / 100) ** 2, 0.0)
    # actuators, as felt
    tF, rC, rD = dly(c('tF')), dly((c('tRL') + c('tRR')) / 2), dly((c('tRL') - c('tRR')) / 2)
    cL, cR = c('colL'), c('colR')
    tL, tR = cL * np.abs(cL), cR * np.abs(cR)
    lagc = dly                       # the rotors: 5.5 ticks like the rest (measured; sim/plant.lua has 6.5)
    thr = lagc((tL + tR) / 2)
    thrP, thrN = lagc((np.maximum(tL, 0) + np.maximum(tR, 0)) / 2), lagc((np.minimum(tL, 0) + np.minimum(tR, 0)) / 2)
    thrD = dly(tL - tR) / 4
    colLin = lagc((cL + cR) / 2)
    cold = dly((cL - cR) / 2)
    cyc = dly(c('cycL'))
    dRL, dRR = dly((c('rLdefL') + c('rLdefR')) / 2), dly((c('rRdefL') + c('rRdefR')) / 2)
    strR = dly((c('rLdefL') - c('rLdefR') + c('rRdefL') - c('rRdefR')) / 4)
    h = lambda d, k: np.maximum(0, d - k)
    dq, dp, dr = ddt(q), ddt(p), ddt(r)
    print(path)
    print('%d samples; program clock %d..%d' % (n, T.min(), T.max()))
    for name, a, b in BLOCKS:
        m = (T >= a) & (T < b) & (c('onGnd') < 0.5)
        if m.sum() < 200:
            continue
        print()
        print('=== %s   %.1f s   speed %.0f..%.0f m/s   collective %+.2f..%+.2f   inverted %.1f s   incidence beyond 25 deg %.1f s'
              % (name, m.sum() / HZ, V[m].min(), V[m].max(), ((cL + cR) / 2)[m].min(), ((cL + cR) / 2)[m].max(),
                 (uy[m] < 0).sum() / HZ, (m & (V > 40) & ~fwd).sum() / HZ))
        H = lambda x: hp(x)
        aero = [H(Vf2 * al), H(V1 * q)]
        show('PITCH', *fit(H(dq), [H(tF), H(rC), H(cyc), H(cyc * V2), H(thr), H(colLin)] + aero,
                           ['front trim', 'rear trims', 'cyclic', 'cyclic x V2', 'rotor thrust', 'collective (linear)',
                            'V2 x AoA', 'V x q'], m), 'deg/s^2 per unit')
        show('ROLL', *fit(H(dp), [H(rD), H(thrD), H(cold), H(strR), H(Vf2 * be), H(V1 * p)],
                          ['rear trims apart', 'rotor thrust apart /4', 'collective apart', 'strafe diff', 'V2 x slip',
                           'V x p'], m), 'deg/s^2 per unit')
        show('YAW', *fit(H(dr), [H(dRR - dRL), H(h(dRR, 0.6) - h(dRL, 0.6)), H(h(dRR, 0.7) - h(dRL, 0.7)), H(strR),
                                 H(Vf2 * be), H(V1 * r)],
                         ['deflector couple', '  above 0.6', '  above 0.7', 'strafe diff', 'V2 x slip', 'V x r'], m),
             'deg/s^2 per unit')
        # (vz x pitch acceleration: the body rate and the body velocity are sampled a fraction of a
        # tick apart by the game's own integration; at speed that fraction times vz times the pitch
        # acceleration reads as up-force exactly when a jet trim steps. Fitted, in ticks, not assumed)
        up, r2, k = fit(H(fy), [H(tF), H(rC), H(thrP), H(thrN), H(colLin), H(cyc), H(vy), H(vy * np.abs(vy)), H(Vf2 * al),
                                H(Vf2 * al * np.abs(al)), H(vz * ddt(wx)) / HZ],
                        ['front trim', 'rear trims', 'rotors, c|c| > 0', 'rotors, c|c| < 0', 'collective (linear)', 'cyclic',
                         'v along craft-up', 'v|v| along craft-up', 'V2 x AoA', 'V2 x AoA|AoA|', 'sampling offset (ticks)'], m)
        show('UP-FORCE, actuators', up, r2, k, 'm/s^2 per unit, high-passed')
        show('SIDE-FORCE', *fit(H(fx), [H(strR), H(dRR - dRL), H(rD), H(vx), H(Vf2 * be)],
                                ['strafe diff', 'deflector couple', 'rear trims apart', 'v to the right', 'V2 x slip'], m),
             'm/s^2 per unit, high-passed')
        # the airframe's own part of the up-force, raw, with the actuators as fitted above
        act = sum(up[k][0] * x for k, x in (('front trim', tF), ('rear trims', rC), ('rotors, c|c| > 0', thrP),
                                             ('rotors, c|c| < 0', thrN), ('collective (linear)', colLin), ('cyclic', cyc))
                  if k in up)
        mm = m & (fwd | (V < 40))
        if mm.sum() > 200:
            show('UP-FORCE, the rest (raw)', *fit(fy - act, [np.ones(n), vy * (V < 40), Vf2 * fwd, Vf2 * al * fwd,
                                                             Vf2 * al * np.abs(al) * fwd],
                                                  ['standing (jets)', 'v along craft-up, slow', 'V2', 'V2 x AoA', 'V2 x AoA|AoA|'],
                                                  mm), 'm/s^2')
        # the two jet patterns the flight control needs
        pit, _, _ = fit(H(dq), [H(tF), H(rC)] + aero, ['front trim', 'rear trims', 'a', 'b'], m)
        sig = lambda d, k: k in d and abs(d[k][0]) > 3 * d[k][1]
        if sig(pit, 'front trim') and sig(up, 'front trim') and sig(up, 'rear trims'):
            MF, MR, ZF, ZR = pit['front trim'][0], pit['rear trims'][0], up['front trim'][0], up['rear trims'][0]
            kL, kP = -MR / MF, -ZR / ZF
            print('  JET PATTERNS   lift without pitch: front = %+.2f x rear (%+.0f m/s^2 per unit rear)' % (kL, ZR + kL * ZF))
            print('                 pitch without lift: front = %+.2f x rear (%+.0f deg/s^2 per unit rear)' % (kP, MR + kP * MF))
            print('                 flown today:        front = -0.50 x rear (%+.0f deg/s^2, %+.0f m/s^2)'
                  % (MR - 0.5 * MF, ZR - 0.5 * ZF))
        else:
            print('  JET PATTERNS   front trim: pitch %+.0f +- %.0f, lift %+.1f +- %.1f; rear: pitch %+.0f, lift %+.1f. One of them is '
                  'within its error of zero: no pattern to solve here'
                  % (pit['front trim'] + up.get('front trim', (0, 0)) + (pit['rear trims'][0], up.get('rear trims', (0, 0))[0])))
        # a collective step: thrust in the first ticks after it against the steady law
        st = np.abs(np.diff((cL + cR) / 2, prepend=((cL + cR) / 2)[0]))
        big = np.flatnonzero((st > 0.25) & m)
        if len(big) > 5:
            ratio = []
            for i in big:
                if i + 12 < n and i > 8:
                    d0 = (tL[i] + tR[i]) / 2 - (tL[i - 1] + tR[i - 1]) / 2
                    got = fy[i + 6:i + 9].mean() - fy[i:i + 4].mean()
                    if abs(d0) > 0.15:
                        ratio.append(got / d0)
            if ratio:
                print('  COLLECTIVE STEPS  %d steps over 0.25: up-force in ticks 6-8 per unit of c|c| stepped: median %+.0f, '
                      'quartiles %+.0f..%+.0f m/s^2 (the steady law above for comparison)'
                      % (len(ratio), np.median(ratio), np.percentile(ratio, 25), np.percentile(ratio, 75)))


# ------------------------------------------------------------------------------------------------
# --model: what sim/plant.lua takes from this flight (sim/plant_id.lua). Only what the ID flight
# measures better than the stick-flown archive: the airframe against the measured flow direction,
# the rotors over their whole range and under steps, the rear trims' lift, the side force.
# ------------------------------------------------------------------------------------------------
def med(x):
    return float(np.median(x)) if len(x) else 0.0


def archive_fit():
    """sim/plant_fit.lua (tools/fit_plant.py) as {section: {term: value}}: the terms the tables sit on."""
    import re
    txt = (pathlib.Path(__file__).resolve().parent.parent / 'sim' / 'plant_fit.lua').read_text(encoding='utf-8')
    out, sec = {}, None
    for line in txt.split('\n'):
        m = re.match(r'\s*\["([^"]+)"\] = \{\s*$', line)
        if m:
            sec = out.setdefault(m.group(1), {})
            continue
        m = re.match(r'\s*\["([^"]+)"\] = (-?[\d.]+),', line)
        if m and sec is not None:
            sec[m.group(1)] = float(m.group(2))
    return out


def stages(c, n):
    """boost (0/1) and pod thrust share ((RPS/1000)^2) per sample, as sim/plant.lua runs them."""
    valve, grip, sp = c('boostValve'), np.minimum(c('podClutchL'), c('podClutchR')), c('podSP')
    boost, pods = np.zeros(n), np.zeros(n)
    vt, on, rps = 1e9, 0, 0.0
    for i in range(n):
        j = max(i - 5, 0)
        vt = 0 if valve[j] > 0.0004 else vt + 1
        boost[i] = 1.0 if (vt < 90 and on >= 7) else 0.0
        on = on + 1 if vt < 90 else 0
        tgt = sp[j] if grip[j] >= 0.999 else rps * 0.98
        rps += min(max(tgt - rps, -8), 8)
        pods[i] = (rps / 1000) ** 2
    return boost, pods


def write_model(path, out):
    c, n = load(path)
    T = c('idT')
    p, q, r = c('rollRate') * DEG, c('pitchRate') * DEG, c('yawRate') * DEG
    vx, vy, vz = c('latSpd'), c('upSpd'), c('fwdSpd')
    V = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2)
    V1, V2 = V / 100, (V / 100) ** 2
    Vp2 = (vy ** 2 + vz ** 2) / 1e4                       # speed in the pitch plane, (100 m/s)^2
    ux, uy = np.sin(c('roll') * TAU), c('upY')
    wx, wy, wz = -np.radians(q), np.radians(r), np.radians(p)
    fx = ddt(vx) + (wy * vz - wz * vy) + G * ux
    fy = ddt(vy) + (wz * vx - wx * vz) + G * uy
    ang = np.degrees(np.arctan2(-vy, np.maximum(np.abs(vz), 1.0)))      # flow off the nose in the pitch plane, -90..90
    be = np.degrees(np.arctan2(vx, np.maximum(np.abs(vz), 1.0)))
    rC, rD = dly((c('tRL') + c('tRR')) / 2), dly((c('tRL') - c('tRR')) / 2)
    cL, cR = c('colL'), c('colR')
    tL, tR = cL * np.abs(cL), cR * np.abs(cR)
    thr, col, cyc = dly((tL + tR) / 2), dly((cL + cR) / 2), dly(c('cycL'))
    strR = dly((c('rLdefL') - c('rLdefR') + c('rRdefL') - c('rRdefR')) / 4)
    dq = ddt(q)
    air = c('onGnd') < 0.5
    calm = (np.abs(q) < 150) & (np.abs(p) < 250) & (np.abs(r) < 120)
    blk = lambda a, b: (T >= a) & (T < b) & air
    H = hp
    M = {}
    notes = []

    # ---- rear trims and rotors at low speed (hover block + zero-g in the hover), high-passed
    slow = (blk(200, 1080) | blk(4320, 5220)) & calm & (V < 70)
    up, r2, k = fit(H(fy), [H(rC), H(np.maximum(thr, 0)), H(np.minimum(thr, 0)), H(vy)], ['rear', 'rot+', 'rot-', 'vy'], slow)
    M['rearHeave'] = up['rear'][0]
    M['rotorNeg'] = up['rot-'][0] / up['rot+'][0]
    notes.append('rear trims lift %.1f +- %.1f, rotors c|c| + %.1f +- %.1f, - %.1f +- %.1f (hover + zero-g hover, high-passed, R^2 %.2f, n %d)'
                 % (up['rear'] + up['rot+'] + up['rot-'] + (r2, k)))
    # steady rotor thrust, raw, hover block (no negative collective there)
    hov = blk(200, 1080) & calm & (V < 70)
    raw, r2, k = fit(fy, [np.ones(n), np.maximum(thr, 0), rC, vy], ['standing', 'rot+', 'rear', 'vy'], hov)
    M['rotorSteady'] = raw['rot+'][0]
    M['standing'] = raw['standing'][0]
    notes.append('steady: standing %.1f +- %.1f, rotors %.1f +- %.1f per unit c|c| (hover, raw, R^2 %.2f)' % (raw['standing'] + raw['rot+'] + (r2,)))

    # ---- the rotor's step response: up-force per unit of c|c| stepped, by ticks after the step
    def step_resp(m, extra):
        ks = list(range(2, 15))
        base = (tL + tR) / 2
        cols = [H(lag(base, kk) - lag(base, kk + 1)) for kk in ks]
        A = np.column_stack([x[m] for x in cols + extra])
        co, *_ = np.linalg.lstsq(A, H(fy)[m], rcond=None)
        resp = np.array(co[:len(ks)])
        resp = resp - resp[:3].mean()                 # ticks 2-4: before anything lands (the high-pass's offset)
        return dict(zip(ks, resp))
    rs_h = step_resp(slow, [H(rC), H(vy)])
    fast = blk(1500, 3300) & calm & (vz > 60) & (np.abs(ang) < 14)
    rs_p = step_resp(fast, [H(rC), H(V2 * ang), H(vz * ddt(wx)) / HZ])
    for nm, rs in (('hover', rs_h), ('plane', rs_p)):
        notes.append('rotor step response, %s (ticks after: m/s^2 per unit c|c|): ' % nm + ' '.join('%d:%+.0f' % kv for kv in rs.items()))
    # two stages: a first level (ticks 6-8) and a bump (ticks 9-11) over the level after it (12-14)
    def burst(rs):
        first, bump, late = np.mean([rs[6], rs[7], rs[8]]), np.mean([rs[9], rs[10], rs[11]]), np.mean([rs[12], rs[13], rs[14]])
        return (bump - late) / max(late, 1e-6), first / max(late, 1e-6)
    bh, fh = burst(rs_h)
    bp, fp = burst(rs_p)
    M['rotorBurst'] = (bh + bp) / 2
    notes.append('rotor bump at ticks 9-11 over the settled level: hover %+.2f, plane %+.2f (first level / settled: %.2f, %.2f)' % (bh, bp, fh, fp))

    # the bump against the size of the step: isolated big steps of the mean collective in plane flight
    base = (tL + tR) / 2
    colm = (cL + cR) / 2
    dcol = colm - lag(colm, 2)
    big = {}
    for sgn in (1, -1):
        idx = [i for i in np.flatnonzero(blk(1500, 3300) & (sgn * dcol >= 0.3)) if 10 < i < n - 16 and abs(dcol[i - 1]) < 0.3
               and np.abs(dcol[i + 3:i + 13]).max() < 0.25]
        if len(idx) >= 6:
            du = np.array([base[i + 2] - base[i - 3] for i in idx])
            resp = np.array([[fy[i + kk] - fy[i - 4:i].mean() for kk in range(15)] for i in idx]) / du[:, None]
            m_ = np.median(resp, axis=0)
            first, bump, late = m_[6:9].mean(), m_[9:12].mean(), m_[12:14].mean()
            big[sgn] = ((bump - late) / max(late, 1e-6), float(np.abs(du).mean()), len(idx))
            notes.append('isolated %s steps in plane flight: n %d, mean |step in c|c|| %.2f: bump %.2f of the settled level'
                         % ('up' if sgn > 0 else 'down', len(idx), big[sgn][1], big[sgn][0]))
    g_big, d_big = max((v[0], v[1]) for v in big.values()) if big else (M['rotorBurst'], 1.0)
    M['rotorBurstBig'] = max(0.0, (g_big - M['rotorBurst']) / d_big)        # extra bump per unit of step
    notes.append('bump = step x (%.2f + %.2f x |step|)' % (M['rotorBurst'], M['rotorBurstBig']))

    # ---- rotors at speed: per unit collective and per unit c|c|
    sp, r2, k = fit(H(fy), [H(np.maximum(thr, 0)), H(np.minimum(thr, 0)), H(rC), H(V2 * ang), H(vz * ddt(wx)) / HZ],
                    ['rot+', 'rot-', 'rear', 'aoa', 'off'], fast)
    sl, r2l, _ = fit(H(fy), [H(col), H(rC), H(V2 * ang), H(vz * ddt(wx)) / HZ], ['col', 'rear', 'aoa', 'off'], fast)
    M['rotorSpeed'] = (sp['rot+'][0] + sp['rot-'][0]) / 2
    M['rearHeaveFast'] = sp['rear'][0]
    lin = sl['col'][0]
    notes.append('at speed (plane block, %d samples, mean V %.0f): rotors c|c| + %.1f +- %.1f, - %.1f +- %.1f (R^2 %.2f); linear %.1f +- %.1f per unit collective (R^2 %.2f); rear trims lift %.1f +- %.1f'
                 % ((k, V[fast].mean()) + sp['rot+'] + sp['rot-'] + (r2,) + sl['col'] + (r2l,) + sp['rear']))

    # ---- pitch: actuators at speed, then the airframe's own moment against the flow angle
    pit, r2, k = fit(H(dq), [H(rC), H(cyc), H(thr), H(V2 * ang), H(V1 * q)], ['rear', 'cyc', 'rot', 'aoa', 'damp'], fast)
    ps, r2s_, _ = fit(H(dq), [H(rC), H(cyc), H(thr)], ['rear', 'cyc', 'rot'], hov)
    M['cycSlow'], M['cycFast'] = ps['cyc'][0], pit['cyc'][0]
    M['rotorPitchSlow'], M['rotorPitchFast'] = ps['rot'][0], pit['rot'][0]
    notes.append('pitch in the hover: rear %.0f +- %.0f, cyclic %.0f +- %.0f, rotors %.0f +- %.0f (R^2 %.2f)'
                 % (ps['rear'] + ps['cyc'] + ps['rot'] + (r2s_,)))
    notes.append('pitch at speed: rear %.0f +- %.0f, cyclic %.0f +- %.0f, rotors %.0f +- %.0f, V2 x AoA %.1f +- %.1f (R^2 %.2f)'
                 % (pit['rear'] + pit['cyc'] + pit['rot'] + pit['aoa'] + (r2,)))
    # what the archive's model already says about the slow pitch moment (its constant, the rear
    # deflectors, the lever, boost, the pods and their pivot) comes out too: the table is the rest
    AF = archive_fit()
    PS = AF['pitchSlow']
    boost, pods = stages(c, n)
    aft = np.clip((0.715 - dly((c('rLdefL') + c('rLdefR') + c('rRdefL') + c('rRdefR')) / 4)) / 0.715, 0, 1)
    slowM = (PS['1'] + PS['aft'] * aft + PS['lever'] * dly((c('fdefL') + c('fdefR')) / 2) + PS['boost'] * boost
             + (PS['cruise pods'] + PS['pods*pivot'] * dly(c('pivotL'))) * pods)
    damp = PS['V*q'] * math.pi / 180                        # the archive fit's V x q, per (V/100 x deg/s): kept
    mom = dq - pit['rear'][0] * rC - pit['cyc'][0] * cyc - pit['rot'][0] * thr - damp * V1 * q - slowM
    notes.append('the archive\'s slow pitch terms over the plane block: mean %+.0f deg/s^2 (%+.1f per (V/100)^2)'
                 % (slowM[fast].mean(), (slowM[fast] / V2[fast]).mean()))
    pl = blk(1500, 3300) & (vz > 100) & (np.abs(be) < 15)
    edges = [-45, -30, -20, -15, -11, -8, -5, -2, 1, 4, 7, 10, 13, 17]
    tab = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = pl & (ang >= lo) & (ang < hi)
        if mm.sum() >= 8:
            tab.append((med(ang[mm]), med(mom[mm] / V2[mm]), int(mm.sum())))
    # the nose-down cliff: the one tumble (tick 1650 on), not calm, a few ticks per bin. Kept apart:
    # it is where the moment went once, at 350 m/s, not a curve
    tum = blk(1640, 1700) & (vz > 40)
    cliff = []
    for lo, hi in ((-90, -60), (-60, -45), (-45, -30), (-30, -20), (-20, -13)):
        mm = tum & (ang >= lo) & (ang < hi)
        if mm.sum() >= 2:
            cliff.append((med(ang[mm]), med(mom[mm] / V2[mm]), int(mm.sum())))
    calm_tab = [t for t in tab if -13 < t[0] < 0]
    at0 = float(np.interp(0.0, [t[0] for t in tab], [t[1] for t in tab]))
    calm_tab.append((0.0, at0, 0))                       # nose up from here: the archive's straight line
    cliff.sort()
    M['pitchM'], M['pitchCliff'] = calm_tab, cliff
    notes.append('nose UP the same residual read ' + ' '.join('%+.1f:%+.0f(%d)' % t for t in tab if t[0] > 0)
                 + ' (two bursts; the model keeps the archive\'s line there)')
    notes.append('pitch moment of the airframe per (V/100)^2 by flow angle, on top of the archive\'s slow terms (deg: deg/s^2, n); below -13 deg the tumble: '
                 + ' '.join('%+.1f:%+.0f(%d)' % t for t in M['pitchCliff'] + M['pitchM']))

    # ---- lift along craft-up against the flow angle: rotors and the jets' standing lift taken out
    stand = AF['hover']['1']                              # the jets' standing lift, as the model has it
    rest = fy - lin * col - stand - AF['lift']['cruise pods'] * pods
    tabL = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        mm = pl & (ang >= lo) & (ang < hi) & calm
        if mm.sum() >= 8:
            tabL.append((med(ang[mm]), med(rest[mm] / Vp2[mm]), int(mm.sum())))
    # the flow far off the nose (zero-g at speed, the stop): any attitude, V > 60
    far = air & (T > 1500) & (V > 60) & calm & (np.abs(vx) < 0.5 * V) & (vz > -0.2 * V)
    for lo, hi in ((-90, -60), (-60, -40), (-40, -25), (25, 40), (40, 60), (60, 90)):
        mm = far & (ang >= lo) & (ang < hi)
        if mm.sum() >= 10:
            tabL.append((med(ang[mm]), med((fy - 60 * col - stand)[mm] / Vp2[mm]), int(mm.sum())))
    tabL = [t for t in tabL if not (-45 < t[0] < -15 and t[2] < 30)]      # the tumble's few ticks: not a lift measurement
    tabL.sort()
    M['liftT'] = tabL
    notes.append('lift per (V/100)^2 in the pitch plane by flow angle (deg: m/s^2, n): ' + ' '.join('%+.1f:%+.1f(%d)' % t for t in tabL))

    # ---- sideways
    sd, r2, k = fit(H(fx), [H(strR), H(V2 * be), H(vz * ddt(wy)) / HZ], ['str', 'slip', 'off'], fast)
    ss, r2s, _ = fit(H(fx), [H(strR), H(vx)], ['str', 'vx'], slow)
    M['strafeSide'] = ss['str'][0]
    M['sideSlip'] = sd['slip'][0]
    notes.append('side force: strafe %.0f +- %.0f (low speed, R^2 %.2f), %.0f +- %.0f (plane); per degree of sideslip x V2 %.2f +- %.2f'
                 % (ss['str'] + (r2s,) + sd['str'] + sd['slip']))
    yw = dly((c('rRdefL') + c('rRdefR')) / 2 - (c('rLdefL') + c('rLdefR')) / 2)
    ya, r2, k = fit(H(ddt(r)), [H(yw), H(strR), H(V2 * be), H(V1 * r)], ['couple', 'str', 'slip', 'damp'], fast & (np.abs(be) < 14))
    M['yawSlip'] = ya['slip'][0]
    notes.append('yaw per degree of sideslip x V2 %.2f +- %.2f (R^2 %.2f)' % (ya['slip'] + (r2,)))

    L = ['-- GENERATED by tools/fit_id.py --model from the automatic-ID recording: do not edit.',
         '-- Game-context note: Stormworks sandbox VTOL; fitted response of the craft, from one in-game',
         '-- identification flight. sim/plant.lua takes these where the stick-flown archive could not tell.',
         '-- source: ' + path.replace('\\', '/').split('/')[-1]]
    L += ['-- ' + x for x in notes]
    L.append('return {')
    M['rotorGrow'] = (M['rotorSpeed'] / up['rot+'][0] - 1) / float(np.mean(V2[fast]))     # per (V/100)^2, high-passed both
    for k in ('rearHeave', 'rearHeaveFast', 'rotorSteady', 'rotorNeg', 'rotorSpeed', 'rotorGrow', 'rotorBurst', 'rotorBurstBig', 'rotorPitchSlow',
              'rotorPitchFast', 'cycSlow', 'cycFast', 'standing', 'strafeSide', 'sideSlip', 'yawSlip'):
        L.append('    %s = %.4f,' % (k, M[k]))
    L.append('    pitchM = {' + ', '.join('{%.2f, %.2f}' % (a, m) for a, m, _ in M['pitchM']) + '},')
    L.append('    pitchCliff = {' + ', '.join('{%.2f, %.2f}' % (a, m) for a, m, _ in M['pitchCliff']) + '},')
    L.append('    liftT = {' + ', '.join('{%.2f, %.2f}' % (a, m) for a, m, _ in M['liftT']) + '},')
    L.append('}')
    pathlib.Path(out).write_text('\n'.join(L) + '\n', encoding='utf-8')
    print('\n'.join(notes))
    print('wrote', out)


if __name__ == '__main__':
    args = [x for x in sys.argv[1:] if x != '--model']
    src = args[0] if args else 'data/data.csv'
    if '--model' in sys.argv:
        write_model(src, str(pathlib.Path(__file__).resolve().parent.parent / 'sim' / 'plant_id.lua'))
    else:
        main(src)
