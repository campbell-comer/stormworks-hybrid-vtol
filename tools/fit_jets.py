"""Front jet against rear jets, and the rotors: what each gives in pitch and in lift.

Stormworks: Build and Rescue (sandbox video game); offline analysis of an in-game telemetry
recording flown with an identification build.

    python tools/fit_jets.py [recording.csv ...]        (default: data/data.csv)

The identification build adds doublets to the front trim alone, the rear pair alone and the
collective while the sticks are at zero. This fits, per flight regime, with the actuators 5.5
ticks earlier and both sides high-passed:

    pitch acceleration (deg/s^2) = MF x front + MR x rear + cyclic + rotors (+ airframe at speed)
    lift along craft-up (m/s^2)  = ZF x front + ZR x rear + rotors          (+ airframe at speed)

and from the four jet numbers the two patterns the flight control needs:
    lift   (no pitch):  front = kL x rear with MR + kL x MF = 0
    pitch  (no lift):   front = kP x rear with ZR + kP x ZF = 0
against the one it flies today (front = -1/2 x rear: 1877 deg/s^2 and -109 / -219 m/s^2 per unit).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_plant import delayed, hp          # noqa: E402
from flightdata import Flight, smooth      # noqa: E402

D = np.degrees


def fit(y, cols, names, m):
    """Least squares on the masked samples: [(name, coefficient, standard error)], R^2, n."""
    X = np.column_stack([c[m] for c in cols])
    yy = y[m]
    k, *_ = np.linalg.lstsq(X, yy, rcond=None)
    res = yy - X @ k
    n, p = X.shape
    cov = np.linalg.pinv(X.T @ X) * (res @ res) / max(1, n - p)
    r2 = 1 - (res @ res) / max(1e-12, (yy - yy.mean()) @ (yy - yy.mean()))
    return [(nm, float(c), float(np.sqrt(max(0, v)))) for nm, c, v in zip(names, k, np.diag(cov))], r2, n


def show(title, rows, r2, n):
    print('    %-9s R2 %.2f  n %d' % (title, r2, n))
    for nm, c, se in rows:
        print('        %-22s %+9.1f  +- %.1f' % (nm, c, se))
    return {nm: (c, se) for nm, c, se in rows}


def one(path):
    F = Flight(path)
    tF, tR = F.jetF, F.jetR
    off = tF + 0.5 * tR                                # zero while the fixed pattern is flown
    free = (np.abs(tF) < 0.98) & (np.abs(F.get('tRL')) < 0.98) & (np.abs(F.get('tRR')) < 0.98)   # a clipped trim is off the pattern too
    card = smooth(((np.abs(off) > 0.01) & free).astype(float), 451) > 0.02      # the card's stretches, collective phase included
    V2 = (F.vtot / 100) ** 2
    print('=' * 100)
    print(os.path.basename(path))
    print('  card found on %.1f s of %.1f s airborne (front + rear/2 off the pattern by up to %.3f)' % (
        (card & F.air).sum() / 60, F.air.sum() / 60, np.abs(off[F.air]).max() if F.air.any() else 0))
    if (card & F.air).sum() < 300:
        print('  no identification card in this recording: fly src/hybrid-fcs-id.lua hands off (tools/make_id_build.py)')
        return
    aF, aR, aC, aT = hp(delayed(tF)), hp(delayed(tR)), hp(delayed(F.cyc)), hp(delayed(F.thr))
    yq, yz = hp(D(F.dq)), hp(F.fnrm)
    sane = F.air & card & (np.abs(D(F.roll)) < 30) & (np.abs(D(F.pitch)) < 35) & (np.abs(D(F.dq)) < 3000)
    regimes = [('HOVER POSTURE (tilt < 0.05, under 30 m/s)', sane & (F.pc < 0.05) & (F.vtot < 30), False)]
    for lo, hi in ((40, 120), (120, 220), (220, 400)):
        regimes.append(('PLANE POSTURE (tilt > 0.95), %d-%d m/s' % (lo, hi), sane & (F.pc > 0.95) & (F.vtot >= lo) & (F.vtot < hi), True))
    for name, m, fast in regimes:
        if m.sum() < 240:
            continue
        print('  ' + name + '   mean speed %.0f m/s, mean collective %.2f' % (F.vtot[m].mean(), F.coll[m].mean()))
        pc, pn = [aF, aR, aC, aT], ['front trim', 'rear trims', 'cyclic', 'rotors (c|c|)']
        zc, zn = [aF, aR, aT], ['front trim', 'rear trims', 'rotors (c|c|)']
        if fast:                                       # the airframe answers inside the band at speed
            al = hp(D(F.alpha) * V2)
            pc, pn = pc + [al, hp(D(F.q) * F.vtot / 100)], pn + ['AoA x (V/100)^2', 'pitch rate x V/100']
            zc, zn = zc + [al], zn + ['AoA x (V/100)^2']
        P = show('pitch', *fit(yq, pc, pn, m))
        Z = show('lift', *fit(yz, zc, zn, m))
        MF, MR, ZF, ZR = P['front trim'][0], P['rear trims'][0], Z['front trim'][0], Z['rear trims'][0]
        print('    as flown today (front = -1/2 rear): pitch %+.0f deg/s^2 and lift %+.0f m/s^2 per unit' % (MR - 0.5 * MF, ZR - 0.5 * ZF))
        if abs(MF) > 5 * P['front trim'][1] and abs(MF) > 50:
            kL = -MR / MF
            lim = min(1, 1 / abs(kL))                  # the rear's travel when the front reaches its stop
            print('    LIFT, no pitch:   front = %+.2f x rear  ->  %+.0f m/s^2 per unit rear, %+.0f at the stops' % (kL, ZR + kL * ZF, (ZR + kL * ZF) * lim))
        else:
            print('    LIFT pattern: the front trim\'s pitch is not resolved (%.0f +- %.0f)' % (MF, P['front trim'][1]))
        if abs(ZF) > 5 * Z['front trim'][1] and abs(ZF) > 5:
            kP = -ZR / ZF
            lim = min(1, 1 / abs(kP))
            print('    PITCH, no lift:   front = %+.2f x rear  ->  %+.0f deg/s^2 per unit rear, %+.0f at the stops' % (kP, MR + kP * MF, (MR + kP * MF) * lim))
        else:
            print('    PITCH pattern: the front trim\'s lift is not resolved (%.1f +- %.1f)' % (ZF, Z['front trim'][1]))
        print('    rotors: %+.1f m/s^2 of lift and %+.0f deg/s^2 of pitch per unit of c|c|' % (Z['rotors (c|c|)'][0], P['rotors (c|c|)'][0]))


if __name__ == '__main__':
    paths = sys.argv[1:] or [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'data.csv')]
    for p in paths:
        one(p)
