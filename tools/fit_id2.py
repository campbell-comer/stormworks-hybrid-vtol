"""The AoA x collective block of the ID 2 flight (an earlier identification build): what the
rotors, the jets and the airframe do together at speed.

Stormworks: Build and Rescue (sandbox video game); offline analysis of an in-game telemetry
recording of a player-built VTOL.

    python tools/fit_id2.py [recording.csv] [--model]   (default: data/data.csv; --model writes sim/plant_id2.lua)

The block (program clock 1260-4500, agility, full tilt) moves three things independently: the
angle of attack (an AoA law, a new target every second, from the nose-down limit to +9 deg), the
collective (held 2.5 s at 0.6 / -1 / 0.2 / -0.6 / -0.2 in turn, +-0.15 of random steps on top) and
the roll (full rolls at a held AoA, random steps). Two passes, in this order:
  1 Fast (both sides high-passed 0.5 s, so slow moments of the thrust stages cannot bias it): the
    actuators' authority. The cyclic is fitted flat and x the rotors' thrust shape c|c| (a rotor's
    cyclic tilts its thrust, so its moment follows the thrust and reverses with it), and by
    collective level.
  2 Held (0.5 s smoothed balance, the actuators fixed at pass 1's values): what the collective does
    held, per speed segment (its pitch moment beyond the cyclic, its lift), and the airframe's pitch
    moment against the AoA (relative to its value at +1 deg: the segment constants carry the rest).
  3 Roll per unit rotor-thrust difference by collective level.  4 The AoA law: what it held.
(Fitting everything raw and searching a lag for the rotors' moment returns the model on the
model's own flight, but on the craft it read the jets at 720 for 1,780: the craft's slow moments
were not in its terms. Pass 2 keeps only what pass 1 cannot see.)
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from fit_id import load, hp, ddt, dly, fit, show, HZ, G, DEG          # noqa: E402

BLOCK = (1260, 4500)
SEGS = ((1260, 2340, 'lever 1'), (2340, 3420, 'lever 0.4'), (3420, 4500, 'lever 0.05'))
KNOTS = (-10, -7, -5, -3, -1, 1, 3, 5, 7, 10)


def hats(al, scale):
    """the airframe as a piecewise-linear curve in the AoA (one column per knot), x scale"""
    cols = []
    for i, k in enumerate(KNOTS):
        lo = KNOTS[i - 1] if i > 0 else k - 30
        hi = KNOTS[i + 1] if i + 1 < len(KNOTS) else k + 30
        h = np.where(al < k, (al - lo) / (k - lo), (hi - al) / (hi - k))
        cols.append(np.clip(h, 0, 1) * scale)
    return cols, ['AoA %+d' % k for k in KNOTS]


def first_order(x, tau_s):
    """x through a first-order lag of tau_s seconds, per sample."""
    y, k, out = x[0], 1.0 / max(tau_s * HZ, 1.0), np.empty_like(x)
    for i, v in enumerate(x):
        y += (v - y) * k
        out[i] = y
    return out


def g(d, k):
    return d.get(k, (0.0, 0.0))[0]


def main(path):
    c, n = load(path)
    T = c('idT')
    p, q, r = c('rollRate') * DEG, c('pitchRate') * DEG, c('yawRate') * DEG
    vx, vy, vz = c('latSpd'), c('upSpd'), c('fwdSpd')
    V = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2)
    V1, V2 = V / 100, (V / 100) ** 2
    Vf2 = np.where(vz > 0, (vz / 100) ** 2, 0.0)
    Vp2 = (vy ** 2 + vz ** 2) / 1e4
    wx, wz = -np.radians(q), np.radians(p)
    fy = ddt(vy) + (wz * vx - wx * vz) + G * c('upY')
    al = np.degrees(np.arctan2(-vy, np.maximum(np.abs(vz), 1.0)))
    be = np.degrees(np.arctan2(vx, np.maximum(np.abs(vz), 1.0)))
    tF, rC, rD = dly(c('tF')), dly((c('tRL') + c('tRR')) / 2), dly((c('tRL') - c('tRR')) / 2)
    cL, cR = c('colL'), c('colR')
    tL, tR = cL * np.abs(cL), cR * np.abs(cR)
    shape = dly((tL + tR) / 2)
    colm = dly((cL + cR) / 2)
    thrD = dly(tL - tR) / 4
    cyc = dly(c('cycL'))
    strR = dly((c('rLdefL') - c('rLdefR') + c('rRdefL') - c('rRdefR')) / 4)
    defc = dly((c('rLdefL') + c('rLdefR') + c('rRdefL') + c('rRdefR')) / 4)
    dp, dq = ddt(p), ddt(q)
    air = c('onGnd') < 0.5
    W = 30
    sm = lambda x: np.convolve(x, np.ones(W) / W, mode='same')
    blk = (T >= BLOCK[0]) & (T < BLOCK[1]) & air & (vz > 80) & (np.abs(al) < 15) & (np.abs(be) < 10)
    fast = blk & (np.abs(p) < 60)
    held = (T >= BLOCK[0] + 30) & blk & (sm(np.abs(p)) < 120)
    seg = [((T >= a) & (T < b)).astype(float) for a, b, _ in SEGS]
    one = np.ones(n)
    print(path)
    print('AoA x COLLECTIVE block: %.1f s in forward flight of %.1f; speed %.0f..%.0f m/s; AoA %+.1f..%+.1f deg; collective %+.2f..%+.2f'
          % (blk.sum() / HZ, (BLOCK[1] - BLOCK[0]) / HZ, V[blk].min(), V[blk].max(), al[blk].min(), al[blk].max(),
             colm[blk].min(), colm[blk].max()))
    if blk.sum() < 600:
        print('too little of the block in the recording')
        return

    # ---- 1 fast: the actuators
    H = hp
    print()
    pf, r2, k = fit(H(dq), [H(rC), H(tF), H(cyc), H(cyc * shape), H(shape * V2), H(V2 * al), H(V1 * q)],
                    ['rear trims', 'front trim', 'cyclic (flat)', 'cyclic x c|c|', 'rotors c|c| x V2', 'V2 x AoA', 'V x q'], fast)
    show('1 PITCH, FAST (high-passed, roll under 60 deg/s)', pf, r2, k, 'deg/s^2 per unit')
    JET, CF, CS = g(pf, 'rear trims'), g(pf, 'cyclic (flat)'), g(pf, 'cyclic x c|c|')
    print('   the cyclic: %+.0f + %+.0f x c|c| per unit, i.e. %+.0f at collective +0.6, %+.0f at 0, %+.0f at -1'
          % (CF, CS, CF + CS * 0.36, CF, CF - CS))
    # the same law over the hover and the transition too (for the model: one law in every posture)
    hov = (T >= 360) & (T < 1260) & air & (np.abs(p) < 60)
    ph, r2h, kh = fit(H(dq), [H(rC), H(tF), H(cyc), H(cyc * shape), H(shape * V2), H(V2 * al), H(V1 * q)],
                      ['rear trims', 'front trim', 'cyclic (flat)', 'cyclic x c|c|', 'rotors c|c| x V2', 'V2 x AoA', 'V x q'], hov)
    pa, r2a, ka = fit(H(dq), [H(rC), H(tF), H(cyc), H(cyc * shape), H(shape * V2), H(V2 * al), H(V1 * q)],
                      ['rear trims', 'front trim', 'cyclic (flat)', 'cyclic x c|c|', 'rotors c|c| x V2', 'V2 x AoA', 'V x q'], hov | fast)
    print('   hover + transition alone: cyclic %+.0f +- %.0f %+.0f +- %.0f x c|c| (R^2 %.2f, n %d); both blocks: %+.0f +- %.0f %+.0f +- %.0f x c|c|'
          % (ph['cyclic (flat)'] + ph['cyclic x c|c|'] + (r2h, kh) + pa['cyclic (flat)'] + pa['cyclic x c|c|']))
    R: dict = {'cyc': (pa['cyclic (flat)'], pa['cyclic x c|c|'])}
    print('   by collective level (cyclic and rear trims, high-passed):')
    for lo, hi in ((-1.05, -0.6), (-0.6, -0.1), (-0.1, 0.3), (0.3, 0.8), (0.8, 1.05)):
        mm = fast & (colm >= lo) & (colm < hi)
        if mm.sum() >= 200:
            ob, r2b, kb = fit(H(dq), [H(rC), H(cyc), H(shape * V2), H(V2 * al), H(V1 * q)], ['rear', 'cyc', 'rot', 'aoa', 'vq'], mm)
            print('     collective %+.2f..%+.2f (c|c| %+.2f, %3.0f m/s): cyclic %+5.0f +- %3.0f   rear trims %+5.0f +- %3.0f   (R^2 %.2f, n %d)'
                  % (lo, hi, shape[mm].mean(), V[mm].mean(), ob['cyc'][0], ob['cyc'][1], ob['rear'][0], ob['rear'][1], r2b, kb))

    # ---- 2 held: the balance with the actuators fixed
    hP, hN = hats(al, Vp2)
    y = sm(dq - JET * rC - CF * cyc - CS * cyc * shape)
    print()
    print('2 HELD (0.5 s balance; jets %.0f, cyclic %+.0f %+.0f x c|c| fixed): the collective held, per speed segment' % (JET, CF, CS))
    print('   pitch beyond the cyclic, per unit collective x (V/100)^2; lift per unit collective (fast = high-passed, for comparison)')
    R['colPitch'] = []
    for (a, b, nm) in ((BLOCK[0], BLOCK[1], 'all'),) + SEGS:
        mm = held & (T >= a) & (T < b)
        if mm.sum() < 300:
            continue
        op, r2p, _ = fit(y, [sm(x) for x in [colm * Vf2, V1 * q, defc] + hP] + [one], ['col', 'Vq', 'defc'] + hN + ['1'], mm)
        if nm != 'all':
            R['colPitch'].append((float(V[mm].mean()),) + tuple(op['col']))
        ol, r2l, _ = fit(sm(fy), [sm(x) for x in [colm, rC] + hP] + [one], ['col', 'rear'] + hN + ['1'], mm)
        of, r2f, _ = fit(H(fy), [H(colm), H(rC), H(Vp2 * al)], ['col', 'rear', 'aoa'], mm)
        v2 = V2[mm].mean()
        print('   %-10s %3.0f m/s  pitch %+6.1f +- %4.1f (0.6 -> -1: %+5.0f deg/s^2)   lift held %+5.1f +- %3.1f, fast %+5.1f +- %3.1f'
              ' (0.6 -> -1 held: %+4.0f m/s^2 = %+5.1f deg/s of path rate)'
              % (nm, V[mm].mean(), op['col'][0], op['col'][1], -1.6 * op['col'][0] * v2, ol['col'][0], ol['col'][1],
                 of['col'][0], of['col'][1], -1.6 * ol['col'][0], -1.6 * ol['col'][0] / V[mm].mean() * 57.3))
    mm = held & (al < -1)
    op, _, k = fit(y, [sm(x) for x in [colm * Vf2, V1 * q, defc] + hP] + [one], ['col', 'Vq', 'defc'] + hN + ['1'], mm)
    print('   AoA below -1 deg only: pitch %+.1f +- %.1f per unit collective x V2 (0.6 -> -1 at 250 m/s: %+.0f deg/s^2; n %d)'
          % (op['col'][0], op['col'][1], -1.6 * op['col'][0] * 6.25, k))
    print()
    print('   THE AIRFRAME\'s pitch moment per (V/100)^2 against the AoA, relative to its value at +1 deg (n = samples within 1 deg)')
    print('   (NOT CONFIRMED: the replay prefers flight 19\'s curve on 38 of 40 recordings; flight 28 entry)')
    print('   knot                ' + ''.join('%7d' % kk for kk in KNOTS))
    for (a, b, nm) in ((BLOCK[0], BLOCK[1], 'all speeds'),) + SEGS:
        mm = held & (T >= a) & (T < b)
        op, _, _ = fit(y, [sm(x) for x in [colm * Vf2, V1 * q, defc] + hP] + [one], ['col', 'Vq', 'defc'] + hN + ['1'], mm)
        nk = [int((mm & (np.abs(al - kk) < 1)).sum()) for kk in KNOTS]
        ref = g(op, 'AoA +1')
        print('   %-10s %3.0f m/s ' % (nm, V[mm].mean())
              + ''.join('%7s' % ('%+.0f' % (g(op, h) - ref) if nk_ >= 30 else '-') for h, nk_ in zip(hN, nk)))
        if nm == 'all speeds':
            # nose down, relative to +1 deg, the knots with data (for the model)
            R['pitchDown'] = [(kk, g(op, h) - ref, op[h][1], nk_) for kk, h, nk_ in zip(KNOTS, hN, nk) if kk < 0 and nk_ >= 30]
            print('     +-              ' + ''.join('%7s' % ('%.0f' % op[h][1] if nk_ >= 30 else '-') for h, nk_ in zip(hN, nk)))
            print('     n               ' + ''.join('%7d' % nk_ for nk_ in nk))

    # the rotors' held lift in plane posture against the speed: per unit of the model's thrust shape
    # (c|c|, x rotorNeg when negative: sim/plant_id.lua), a + b (V/100)^2 over the block; the fast
    # (high-passed) law beside it
    neg = rotor_neg()
    sh6 = dly((np.where(cL < 0, neg, 1.0) * tL + np.where(cR < 0, neg, 1.0) * tR) / 2)
    segc = [((T >= a) & (T < b)).astype(float) for a, b, _ in SEGS]
    lh, r2l, kl = fit(sm(fy), [sm(x) for x in [sh6, sh6 * V2, rC] + hP] + segc, ['shape', 'shape x V2', 'rear'] + hN + ['s1', 's2', 's3'], held)
    lfst, r2lf, _ = fit(H(fy), [H(sh6), H(sh6 * V2), H(rC), H(Vp2 * al)], ['shape', 'shape x V2', 'rear', 'aoa'], held)
    R['rotorPlane'] = [(v, g(lh, 'shape') + g(lh, 'shape x V2') * (v / 100) ** 2) for v in (150, 250, 350)]
    print()
    print('   THE ROTORS\' LIFT in plane posture, per unit thrust shape (negative x %.2f): HELD %.1f +- %.1f %+.2f +- %.2f x (V/100)^2'
          ' (R^2 %.2f); fast %.1f +- %.1f %+.2f +- %.2f x (V/100)^2'
          % ((neg,) + lh['shape'] + lh['shape x V2'] + (r2l,) + lfst['shape'] + lfst['shape x V2']))
    print('   held at ' + ', '.join('%d m/s %.1f' % vv for vv in R['rotorPlane'])
          + '   (NOT CONFIRMED: the replay prefers the growing law on both ID flights; flight 28 entry)')
    R['notes'] = {
        'cyc': 'cyclic, high-passed, hover + transition + AoA block: %+.1f +- %.1f %+.1f +- %.1f x c|c| (AoA block alone %+.0f %+.0f; '
               'hover + transition alone %+.0f %+.0f)' % (pa['cyclic (flat)'] + pa['cyclic x c|c|'] + (CF, CS, g(ph, 'cyclic (flat)'),
                                                                                                 g(ph, 'cyclic x c|c|'))),
        'col': 'held collective pitch beyond the cyclic, per unit collective x (V/100)^2, by THRUST segment (V, k, +-): '
               + ' '.join('%.0f:%+.1f+-%.1f' % t for t in R['colPitch']),
        'down': 'airframe pitch per (V/100)^2 relative to +1 deg, all speeds (AoA, inc, +-, n): '
                + ' '.join('%+d:%+.1f+-%.1f(%d)' % t for t in R['pitchDown']),
        'lift': 'rotors held in plane posture per unit shape: %.1f +- %.1f %+.2f +- %.2f x V2 (fast %.1f %+.2f x V2)'
                % (lh['shape'] + lh['shape x V2'] + (g(lfst, 'shape'), g(lfst, 'shape x V2'))),
    }

    # ---- 3 roll by collective level, high-passed
    print()
    print('3 ROLL per unit rotor-thrust difference (c|c| left - right, /4) by collective level, high-passed')
    for lo, hi, nm in ((-1.1, -0.5, 'collective -1..-0.5'), (-0.5, 0.0, '-0.5..0'), (0.0, 0.4, '0..0.4'), (0.4, 1.1, '0.4..1')):
        mm = blk & (colm >= lo) & (colm < hi)
        if mm.sum() > 300:
            ro, r2, k = fit(hp(dp), [hp(thrD), hp(rD), hp(strR), hp(V1 * p), hp(Vf2 * be)],
                            ['rotor thrust apart', 'rear trims apart', 'strafe diff', 'V x p', 'V2 x slip'], mm)
            print('   %-20s rotors %+7.0f +- %4.0f   rear trims apart %+6.0f +- %4.0f   (R^2 %.2f, n %d)'
                  % (nm, g(ro, 'rotor thrust apart'), ro.get('rotor thrust apart', (0, 0))[1],
                     g(ro, 'rear trims apart'), ro.get('rear trims apart', (0, 0))[1], r2, k))

    # ---- 4 the AoA law
    print()
    print('4 THE AoA LAW: AoA held, by speed band (the nose-down limit is -7 deg to 200 m/s, -4 at 350)')
    allb = (T >= BLOCK[0]) & (T < BLOCK[1]) & air & (vz > 60)
    for lo, hi in ((120, 230), (230, 300), (300, 400)):
        mm = allb & (V >= lo) & (V < hi)
        if mm.sum() > 60:
            lim = -(7 - 3 * np.clip((V[mm] - 200) / 150, 0, 1))
            print('   %3d-%3d m/s  %5.1f s   AoA %+.1f..%+.1f   within 1.5 deg of the limit %.1f s; past it %.2f s, worst %+.1f deg;'
                  ' peak pitch rate %.0f deg/s'
                  % (lo, hi, mm.sum() / HZ, al[mm].min(), al[mm].max(), (np.abs(al[mm] - lim) < 1.5).sum() / HZ,
                     (al[mm] < lim).sum() / HZ, (lim - al[mm]).max(), np.abs(q[mm]).max()))
    return R


ROOT = pathlib.Path(__file__).resolve().parent.parent


def rotor_neg():
    """the negative-collective share of the rotors' thrust, as sim/plant_id.lua has it"""
    import re
    m = re.search(r'rotorNeg = (-?[\d.]+)', (ROOT / 'sim' / 'plant_id.lua').read_text(encoding='utf-8'))
    return float(m.group(1)) if m else 0.7767


def write_model(path, R):
    """sim/plant_id2.lua: what sim/plant.lua takes from the ID 2 flight"""
    L = ['-- GENERATED by tools/fit_id2.py --model from the ID 2 recording: do not edit.',
         '-- Game-context note: Stormworks sandbox VTOL; fitted response of the craft, from one in-game',
         '-- identification flight (the AoA x collective block). sim/plant.lua takes these over plant_id.lua.',
         '-- source: ' + pathlib.Path(path).name]
    L += ['-- ' + R['notes'][k] for k in ('cyc', 'col', 'down', 'lift')]
    L += ['-- (NOT written, though printed above: the held rotor lift and the nose-down curve. sim/plant.lua tried',
          '-- both and the replay rejected them: lift R^2 0.81 -> 0.57 on this flight; pitch worse on 38 of 40',
          '-- recordings, this one 0.84 -> 0.80. On the model\'s own flight this pass read the held lift 0 / +16 /',
          '-- +30 % off at 150 / 250 / 350 m/s and the curve at -5 deg 18 off. Pass 1 (fast) is the reliable one)',
          'return {',
          '    cycFlat = %.4f,' % R['cyc'][0][0],
          '    cycShape = %.4f,' % R['cyc'][1][0],
          '    colPitch = {' + ', '.join('{%.1f, %.4f}' % (v, k) for v, k, _ in sorted(R['colPitch'])) + '},',
          '}', '']
    out = ROOT / 'sim' / 'plant_id2.lua'
    out.write_text('\n'.join(L), encoding='utf-8')
    print('\nwrote', out)


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    src = args[0] if args else 'data/data.csv'
    res = main(src)
    if '--model' in sys.argv and res:
        write_model(src, res)
