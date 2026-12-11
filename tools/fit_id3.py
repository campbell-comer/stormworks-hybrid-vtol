"""The ID 3 flight (an earlier identification build): four FCS candidates, each in its own
segment of one 90 s hands-off program.

Stormworks: Build and Rescue (sandbox video game); offline analysis of an in-game telemetry
recording of a player-built VTOL.

    python tools/fit_id3.py [recording.csv]        (default: data/data.csv)

  F1 the cyclic booked x the rotors' thrust, unused near zero thrust   hover (on / off by turns, 1 s
     each), entry 1 against 2 (plane posture), and under every direct-lift entry
  F2 the brake only while moving forward                               the brake from speed
  F3 the agility AoA floor (+ full nose-up jets 3 deg past it)          every W entry
  F4 direct lift (W lowers the collective toward -1)                   entries 2 / 3, 6 / 7 on and off
The entry table (thrust, S first, A, F1, F4, floor) is read from the build that flew it (its EP
line; that build is kept outside this repo). A recording made under the main build's labels is
recognised and read with the ID build's names.
"""
import csv
import math
import pathlib
import re
import sys

import numpy as np

HZ, DEG = 60, 360.0
ROOT = pathlib.Path(__file__).resolve().parent.parent
MAIN_TO_ID = {'pitchRef': 'latSpd', 'vertSpd': 'upSpd', 'horizSpd': 'fwdSpd', 'rollRef': 'upY',
              'liftDemand': 'idT', 'fanOn': 'inAgl'}
E0, EN = 1380, 300                      # the entries: start, ticks each
BRAKE, HOVERS = (4080, 4380), ((360, 960), (4380, 5400))


def load(path):
    with open(path, newline='') as f:
        rows = list(csv.reader(f))
    head = rows[0]
    if 'idT' not in head and 'liftDemand' in head:
        head = [MAIN_TO_ID.get(h, h) for h in head]
        print('(recorded under the main build\'s labels: read with the ID build\'s names)')

    def num(x):
        return 1.0 if x in ('true', 'True') else 0.0 if x in ('false', 'False', '') else float(x)
    a = np.array([[num(x) for x in r] for r in rows[1:] if len(r) == len(head)])
    d = {h: a[:, i] for i, h in enumerate(head)}
    return (lambda k: d.get(k, np.zeros(len(a)))), len(a)


def entry_table():
    """the build's EP line: six digits per entry (THRUST 9 = 1 else tenths, S, A, F1, F4, floor deg)"""
    txt = (ROOT / 'sim' / 'ref' / 'hybrid-fcs-id-flight29.lua').read_text(encoding='utf-8')   # the build that flew ID 3
    m = re.search(r'^EP = "(\d+)"', txt, re.M)
    if not m:
        raise SystemExit('no EP entry table in sim/ref/hybrid-fcs-id-flight29.lua')
    ep = m.group(1)
    tab = {k: [] for k in ('EL', 'ES', 'EA', 'E1', 'ED', 'EF')}
    for i in range(len(ep) // 6):
        d = [int(x) for x in ep[6 * i:6 * i + 6]]
        tab['EL'].append(1.0 if d[0] > 8 else d[0] / 10)
        tab['ES'].append(d[1]); tab['EA'].append(d[2]); tab['E1'].append(d[3]); tab['ED'].append(d[4])
        tab['EF'].append(-d[5])
    return tab


def main(path):
    c, n = load(path)
    T = c('idT')
    p, q = c('rollRate') * DEG, c('pitchRate') * DEG
    vx, vy, vz = c('latSpd'), c('upSpd'), c('fwdSpd')
    V = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2)
    al = np.degrees(np.arctan2(-vy, np.maximum(np.abs(vz), 1.0)))
    pit = c('ptch') * DEG
    col = (c('colL') + c('colR')) / 2
    cyc = c('cycL')
    rC = (c('tRL') + c('tRR')) / 2
    dq = np.gradient(q) * HZ
    at = lambda t: int(np.argmin(np.abs(T - t)))          # the sample at program tick t
    sl = lambda a, b: slice(at(a), at(b))
    print(path)
    print('program clock %d..%d, %d samples' % (T.min(), T.max(), n))
    if T.max() < 4400:
        print('the program did not run to the brake: partial analysis')

    # ---- F3 + F4 + F1: the W entries
    E = entry_table()
    print()
    print('W ENTRIES (W = the last 0.75 s of the 1.5 s W hold; release = 0.5 s hands off after it)')
    print('  #  thr  entry   F1 F4 floor |  V    W rate  AoA min  past floor | collective  cyclic      rear trims   peak q |'
          ' roll  | release: q after 0.25 s, nose travel')
    res = {}
    for i in range(9):
        s = E0 + EN * i
        if T.max() < s + EN:
            break
        w, ws, rel = sl(s + 180, s + 270), sl(s + 225, s + 270), sl(s + 270, s + 300)
        allw = sl(s + 180, s + 300)
        kind = ('S->W' if E['ES'][i] else 'W') + ('+A' if E['EA'][i] else '')
        fl = E['EF'][i]
        r = dict(V=V[at(s + 180)], W=q[ws].mean(), amin=al[allw].min(), past=fl - al[allw].min(),
                 cmin=col[w].min(), cyc=(cyc[w].min(), cyc[w].max()), jet=(rC[w].min(), rC[w].max()),
                 qpk=np.abs(q[allw]).max(), roll=p[w].mean(), qrel=q[at(s + 285)], trav=pit[at(s + 300)] - pit[at(s + 270)])
        res[i + 1] = r
        print('  %d  %.2f  %-6s  %d  %d  %+3.0f  | %3.0f  %+6.1f   %+5.1f     %+5.1f    |   %+.2f    %+.2f..%+.2f  %+.2f..%+.2f  %4.0f  | %+4.0f  |   %+6.1f deg/s, %+5.1f deg'
              % (i + 1, E['EL'][i], kind, E['E1'][i], E['ED'][i], fl, r['V'], r['W'], r['amin'], r['past'], r['cmin'],
                 r['cyc'][0], r['cyc'][1], r['jet'][0], r['jet'][1], r['qpk'], r['roll'], r['qrel'], r['trav']))
    pairs = ((1, 2, 'F1 at the plane posture\'s 0.6 (W, floor -4)'), (2, 3, 'F4 direct lift at ~350 m/s'),
             (6, 7, 'F4 direct lift at ~280 m/s (floor -6)'), (9, 7, 'F3 floor -4 -> -6 with direct lift'))
    print()
    for a, b, nm in pairs:
        if a in res and b in res:
            print('  %-44s W %+.1f -> %+.1f deg/s, AoA min %+.1f -> %+.1f, peak q %.0f -> %.0f'
                  % (nm, res[a]['W'], res[b]['W'], res[a]['amin'], res[b]['amin'], res[a]['qpk'], res[b]['qpk']))
    dep = [k for k, r in res.items() if r['qpk'] > 300 or r['amin'] < -20]
    print('  departures: ' + (', '.join('entry %d' % k for k in dep) if dep else 'none'))
    # F4: what the rotors gave, with the hull's share taken out: up-force along craft-up over the W
    # windows (sample by sample, 10-tick mean) on the AoA x V^2 and the thrust shape (5 ticks old,
    # negative x 0.78 as sim/plant.lua has it), per speed group. The model's own flight returns its law.
    upY = c('upY')
    wx, wz = -np.radians(q), np.radians(p)
    fy = np.convolve(np.gradient(vy) * HZ + (wz * vx - wx * vz) + 30 * upY, np.ones(10) / 10, mode='same')
    cL, cR = c('colL'), c('colR')
    shp = (np.where(cL < 0, 0.7767, 1) * cL * np.abs(cL) + np.where(cR < 0, 0.7767, 1) * cR * np.abs(cR)) / 2
    shp = np.concatenate((np.full(5, shp[0]), shp[:-5]))
    V2 = (V / 100) ** 2
    print()
    for nm, es in (('entries 1-5', range(0, 5)), ('entries 6-9', range(5, 9))):
        m = np.zeros(n, bool)
        for i in es:
            m |= (T >= E0 + EN * i + 195) & (T < E0 + EN * i + 270)
        if m.sum() < 100:
            continue
        A = np.column_stack([al[m] * V2[m], shp[m], np.ones(m.sum())])
        co, *_ = np.linalg.lstsq(A, fy[m], rcond=None)
        res_ = fy[m] - A @ co
        se = np.sqrt(np.diag(np.linalg.pinv(A.T @ A)) * (res_ ** 2).sum() / max(m.sum() / 6 - 3, 1))
        print('  F4 %s (%3.0f m/s): the rotors %.1f +- %.1f m/s^2 per unit thrust shape (model %.0f), hull %+.2f per deg x (V/100)^2;'
              ' 0.6 -> -1 = %.0f m/s^2 = %.1f deg/s of path rate'
              % (nm, V[m].mean(), co[1], se[1], 42.5 * (1 + 0.0767 * V2[m].mean()), co[0], co[1] * 1.14, np.degrees(co[1] * 1.14 / V[m].mean())))

    # ---- F2: the brake
    a0, a1 = BRAKE
    if T.max() >= a1:
        b = sl(a0, a1)
        stop = np.flatnonzero((V[b] < 5))
        print()
        print('F2 BRAKE from %.0f m/s: most backward %+.1f m/s, at rest (under 5 m/s) after %s, planeCmd at the end %.2f'
              % (V[at(a0)], vz[b].min(), '%.1f s' % (stop[0] / HZ) if len(stop) else 'NOT within 5 s',
                 c('planeCmd')[at(a1) - 1]))
        print('   (flight 28 without it: 121 -> 30 m/s in 1 s, then backwards at 50-119 m/s for 15 s)')

    # ---- F1 in the hover: on and off by turns
    print()
    print('F1 IN THE HOVER (on / off by turns, 1 s each; 10 ticks after each switch left out)')
    for a0, a1 in HOVERS:
        if T.max() < a1 - 120:                      # (a 90 s recording can end a few ticks short)
            continue
        m = (T >= a0 + 10) & (T < a1) & (c('onGnd') < 0.5) & ((T % 60) >= 10)
        on, off = m & (T % 120 >= 60), m & (T % 120 < 60)
        hp = lambda x: x - np.convolve(x, np.ones(31) / 31, mode='same')
        for nm, mm in (('off', off), ('on', on)):
            print('   %4d-%4d F1 %-3s  pitch rate rms %5.1f deg/s (fast part %4.1f), pitch accel rms %5.0f, cyclic rms %.2f, rear trims rms %.3f, collective %.2f'
                  % (a0, a1, nm, np.sqrt((q[mm] ** 2).mean()), np.sqrt((hp(q)[mm] ** 2).mean()), np.sqrt((dq[mm] ** 2).mean()),
                     np.sqrt((cyc[mm] ** 2).mean()), np.sqrt((rC[mm] ** 2).mean()), col[mm].mean()))
        # the honest comparison: each on second against the off second just before it (the settled
        # half of each), so slow changes of state do not decide it (a hover with only 3 pairs read F1
        # worse; the model, whose F1 booking is exact, read the same)
        d = []
        for s in range(a0 + 120, a1 - 60, 120):
            mo, mn = m & (T >= s + 30) & (T < s + 60), m & (T >= s + 90) & (T < s + 120)
            if mo.sum() > 20 and mn.sum() > 20:
                d.append(np.sqrt((hp(q)[mn] ** 2).mean()) - np.sqrt((hp(q)[mo] ** 2).mean()))
        if len(d) > 1:
            d = np.array(d)
            print('   %4d-%4d paired seconds (on - off, fast pitch rate rms): %+.1f +- %.1f deg/s (n %d)'
                  % (a0, a1, d.mean(), d.std() / np.sqrt(len(d)), len(d)))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'data/data.csv')
