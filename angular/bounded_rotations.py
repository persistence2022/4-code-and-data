import argparse
import csv
import math
import sys
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description='Verified bounded rotations of the quadratic moment at fixed end actions.')
parser.add_argument('--base', type=Path, default=HERE.parent, help='Data and Code directory')
parser.add_argument('--out', type=Path, default=HERE / 'recomputed')
parser.add_argument('--limits-only', action='store_true', help='Compute onset brackets without the full replay')
args = parser.parse_args()
if not __debug__:
    raise RuntimeError('Enable Python assertions.')
BASE = args.base.resolve()
sys.dont_write_bytecode = True
sys.path.insert(0, str(BASE / 'mechanics'))
from angular_enclosures import H, U, integer_field, verify_upper, guesses, exceeds
from direct_check import fields
from all_angles import certify as aligned_test
from rotation_cover import arc_witness

THRESHOLD = Q(100000001, 100000000)
MARGIN = Q(1, 1000000)
DEGREES = (5, 15, 30, 45, 60, 90, 120, 180)
SCALE = 1 << 34


def alternating(x, terms, trig):
    def term(i):
        if trig == 'atan':
            return (-1)**i * x**(2*i+1) / (2*i+1)
        k = 2*i + int(trig == 'sin')
        return (-1)**i * x**k / math.factorial(k)
    y = sum(term(i) for i in range(terms))
    return min(y, y+term(terms)), max(y, y+term(terms))


def pi_bounds():
    a, b = alternating(Q(1, 5), 25, 'atan')
    c, d = alternating(Q(1, 239), 9, 'atan')
    scale = 10**28
    return Q(math.floor((16*a-4*d)*scale), scale), Q(math.ceil((16*b-4*c)*scale), scale)


PI_LO, PI_HI = pi_bounds()


@lru_cache(None)
def chart_cut(ticks):
    assert 0 <= ticks <= 9000
    if ticks in (0, 9000):
        k = SCALE if ticks else 0
        return k, k
    x, y = PI_LO*ticks/36000, PI_HI*ticks/36000
    lo = alternating(x, 12, 'sin')[0] / alternating(x, 12, 'cos')[1]
    hi = alternating(y, 12, 'sin')[1] / alternating(y, 12, 'cos')[0]
    a, b = math.floor(lo*SCALE), math.ceil(hi*SCALE)
    assert 0 <= a <= b <= SCALE and b-a <= 1
    return a, b


def angle(sig, t):
    return sig*(1-t*t)/(1+t*t), sig*2*t/(1+t*t)


def transformed(f, vertex):
    x, y = vertex
    d = math.lcm(x.denominator, y.denominator)
    a, b = int(x*d), int(y*d)
    m, ar, br, ne, g = f
    n = [[v*d for v in row] for row in m[:6]]
    n += [[a*u-b*v for u, v in zip(m[6], m[7])],
          [b*u+a*v for u, v in zip(m[6], m[7])]]
    return n, ar*d, br*d, ne*d, g


class Event:
    def __init__(self, z, kind, lower, upper):
        self.z, self.kind = z, kind
        self.f = integer_field(z, 1)
        self.low, self.high = math.floor(U*lower), math.ceil(U*upper)
        self.status, self.points = {}, {}
        self.counts = Counter()
        self.witness = None

    def proposed_point(self, vertex):
        if vertex not in self.points:
            c, s = map(float, vertex)
            u, v = self.z['C']
            w = [[c*x-s*y for x, y in zip(u, v)], [s*x+c*y for x, y in zip(u, v)]]
            _, pt = guesses(dict(self.z, C=w), (1, 0), self.f[-1])
            self.points[vertex] = pt
        return self.points[vertex]

    def bounded(self, vertex):
        if vertex not in self.status:
            ok, n, depth = verify_upper(transformed(self.f, vertex), (1, 0), self.low)
            self.counts['vertices'] += 1
            self.counts['cells'] += n
            self.status[vertex] = ok
        return self.status[vertex]

    def found(self, sig, t):
        vertex = angle(sig, t)
        if self.kind == 'below':
            if not self.bounded(vertex):
                return False
            point = ('', '', '')
        else:
            if self.bounded(vertex):
                return False
            point = self.proposed_point(vertex)
            if not exceeds(transformed(self.f, vertex), (1, 0), self.high, point, None):
                return False
        self.witness = (sig, str(t), *point)
        return True

    def exclusion(self, sig, l, r):
        if self.kind == 'below':
            d = math.lcm(l.denominator, r.denominator)
            pt = self.proposed_point(angle(sig, (l+r)/2))
            return arc_witness(self.f, pt, sig, int(l*d), int(r*d), d, 1, self.high)
        a, b = angle(sig, l), angle(sig, r)
        if not self.bounded(a) or not self.bounded(b):
            return False
        den = 1 + a[0]*b[0] + a[1]*b[1]
        assert den > 0
        q = tuple((x+y)/den for x, y in zip(a, b))
        return self.bounded(q)

    def sector(self, ticks):
        assert 0 < ticks <= 18000
        self.witness = None
        a, b = chart_cut(min(ticks, 9000))
        arcs = [(1, Q(0), Q(b, SCALE), Q(0), Q(a, SCALE))]
        if ticks > 9000:
            a, b = chart_cut(18000-ticks)
            arcs.append((-1, Q(a, SCALE), Q(1), Q(b, SCALE), Q(1)))
        stack = []
        for sig, left, right, inner_l, inner_r in arcs:
            for l, r, u, v in [(left, right, inner_l, inner_r), (-right, -left, -inner_r, -inner_l)]:
                if self.found(sig, u) or self.found(sig, v):
                    return True
                stack.append((sig, l, r, u, v, 0))
        while stack:
            sig, l, r, u, v, depth = stack.pop()
            if self.exclusion(sig, l, r):
                self.counts['arcs'] += 1
                continue
            if depth >= 28:
                raise ArithmeticError(('unresolved arc', self.kind, ticks, sig, l, r))
            m = (l+r)/2
            if u <= m <= v and self.found(sig, m):
                return True
            stack.extend([(sig, l, m, u, v, depth+1), (sig, m, r, u, v, depth+1)])
        return False


def read(name):
    with (BASE / 'results' / 'rotations' / (name+'.csv')).open(encoding='utf-8-sig') as fp:
        return list(csv.DictReader(fp))


def write(name, header, rows):
    with (args.out / (name+'.csv')).open('w', encoding='utf-8', newline='') as fp:
        w = csv.writer(fp, lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)


def archive():
    src = BASE / 'project' / 'input' / 'fields_unique.json'
    data = dict(fields(src))
    chosen = {r['ID']: r for r in read('classification') if r['Amplitude'] == r['Amplification'] == '1'}
    assert len(data) == len(chosen) == 1373 and data.keys() == chosen.keys()
    env = {(r['ID'], r['Envelope']): tuple(Q(int(r[k]), int(r['Denominator'])) for k in ('LowerNumerator', 'UpperNumerator'))
           for r in read('envelopes') if r['Amplification'] == '1'}
    aligned = {r['ID']: r for r in read('all_angles') if r['Amplitude'] == r['Amplification'] == '1' and r['Test'] == 'nominal'}
    inner, outer = set(), set()
    for r in read('robust_windows'):
        if Q(r['MinHiFraction']) < 1 < Q(r['MaxLoFraction']):
            inner.add(r['ID'])
        if Q(r['MinLoFraction']) < 1 < Q(r['MaxHiFraction']):
            outer.add(r['ID'])
    assert inner == outer == {k for k, r in chosen.items() if r['FullCircle'] == 'both'}
    new = set()
    for k, r in chosen.items():
        jl, jh = env[k, 'J1_0']
        rl, rh = env[k, 'R']
        assert max(jh, rh) <= THRESHOLD or max(jl, rl) >= THRESHOLD
        passed = max(jh, rh) <= THRESHOLD
        assert passed == (r['JointAtZero'] == 'pass')
        if k in inner:
            assert ((jh <= rl-MARGIN and r['AtZero'] == 'R') or
                    (jl >= rh+MARGIN and r['AtZero'] == 'J'))
        if r['Cohort'] == 'general':
            a = aligned[k]
            assert Q(int(a['Numerator']), int(a['Denominator'])) == THRESHOLD
            assert a['Result'] in ('bounded', 'exceeds')
            fail = rl >= THRESHOLD or a['Result'] == 'exceeds'
            assert fail == (r['JointAnyRotation'] == 'violation')
            if passed and fail:
                new.add(k)
    assert len(new) == 9 and len(inner) == 190 and len(new & inner) == 7
    for k, r in chosen.items():
        if r['Cohort'] == 'control' and r['JointAtZero'] == 'pass':
            status = aligned_test(integer_field(data[k], 1), 1, THRESHOLD.numerator, THRESHOLD.denominator)[0]
            assert status in ('bounded', 'exceeds')
            if status == 'exceeds':
                new.add(k)
    assert len(new) == 11
    return data, chosen, env, new, inner


WITNESS = ['RotationChart', 'HalfTangent', 'ActionChart', 'ActionNumerator', 'StationNumerator']


def onset(data, chosen, new, switches):
    rows = []
    for k in sorted(new):
        ev = Event(data[k], 'above', THRESHOLD, THRESHOLD)
        assert ev.bounded((Q(1), Q(0)))
        l, h = 0, 18000
        while h-l > 1:
            m = (h+l)//2
            if ev.sector(m):
                h = m
            else:
                l = m
        assert l > 0 and not ev.sector(l) and ev.sector(h)
        r = chosen[k]
        rows.append([k, r['CaseIndex'], r['Transition'], int(k in switches),
                     f'{l/100:.2f}', f'{h/100:.2f}', *ev.witness])
        print('Threshold', k, l/100, h/100, flush=True)
    for cohort, name in [('general', 'onset'), ('control', 'control_onset')]:
        write(name, ['ID', 'CaseIndex', 'Transition', 'SwitchFullCircle', 'NoExceedanceThroughDeg',
                     'ExceedanceByDeg', *WITNESS], [r for r in rows if chosen[r[0]]['Cohort'] == cohort])
    return rows


def switching(data, chosen, env, switches):
    rows = []
    for k in sorted(switches):
        r = chosen[k]
        kind = 'above' if r['AtZero'] == 'R' else 'below'
        shift = MARGIN if kind == 'above' else -MARGIN
        lo, hi = env[k, 'R']
        ev = Event(data[k], kind, lo+shift, hi+shift)
        low, high = -1, len(DEGREES)-1
        while high-low > 1:
            mid = (low+high)//2
            if ev.sector(100*DEGREES[mid]):
                high = mid
            else:
                low = mid
        assert low < 0 or not ev.sector(100*DEGREES[low])
        assert ev.sector(100*DEGREES[high])
        rows.append([k, r['CaseIndex'], r['Transition'], r['MemberClass'], r['AtZero'],
                     0 if low < 0 else DEGREES[low], DEGREES[high], *ev.witness])
        if len(rows) % 20 == 0:
            print('Switching', len(rows), flush=True)
    write('switching', ['ID', 'CaseIndex', 'Transition', 'MemberClass', 'AtZero',
                        'NoSwitchThroughDeg', 'SwitchByDeg', *WITNESS], rows)
    return rows


def report(chosen, onset_rows, switch_rows):
    summary = []
    for name in ('general', 'gained_pass', 'control'):
        sub = {k: r for k, r in chosen.items() if r['Cohort'] == name or r['Transition'] == name}
        for deg in (0, *DEGREES):
            switch = {r[0] for r in switch_rows if r[0] in sub and int(r[6]) <= deg}
            counts = [name, len(sub), deg, len(switch), len({sub[k]['CaseIndex'] for k in switch})]
            base = sum(r['JointAtZero'] == 'violation' for r in sub.values())
            extra = {r[0] for r in onset_rows if r[0] in sub and Q(r[5]) <= deg}
            rows = [base, len(extra), len(extra & switch), len({sub[k]['CaseIndex'] for k in extra})]
            summary.append(counts+rows)
    assert summary[8][3] == 190 and summary[17][3] == 45 and summary[26][3] == 0
    write('sectors', ['Cohort', 'Fields', 'HalfWidthDeg', 'Switches', 'GeometriesSwitching',
                      'BaselineViolations', 'NewViolations', 'NewAndSwitching', 'GeometriesWithNew'], summary)
    for row in summary:
        print(*row)


def replay(data, chosen, env, switches, new):
    rows = []
    entries = {(r['ID'], r['Envelope']): r for r in read('envelopes')
               if r['Amplification'] == '1' and r['Envelope'] in ('R', 'J1_0', 'Jend')}
    for i, (k, r) in enumerate(chosen.items(), 1):
        z = data[k]
        f = integer_field(z, 1)
        for name, kind in [('R', ('R', 0)), ('J1_0', (1, 0)), ('Jend', ('E', 0))]:
            rec = entries[k, name]
            pt = tuple(int(rec[j]) for j in ('Chart', 'AngularNumerator', 'StationNumerator'))
            assert int(rec['CoordinateDenominator']) == H and int(rec['Denominator']) == U
            assert abs(pt[0]) == 1 and abs(pt[1]) <= H and 0 <= pt[2] <= H
            pair = None if name == 'J1_0' else tuple(int(rec[t]) for t in ('AxialEnd', 'MomentEnd'))
            if pair is not None:
                assert all(p in (0, 1) for p in pair) and (name != 'Jend' or pair[0] == pair[1])
            assert exceeds(f, kind, int(rec['LowerNumerator']), pt, pair)
            if name != 'Jend':
                assert verify_upper(f, kind, int(rec['UpperNumerator']))[0]
        jl, jh = env[k, 'J1_0']
        rl, rh = env[k, 'R']
        el = env[k, 'Jend'][0]
        if rh-el <= MARGIN:
            why = 'matched-end floor'
            assert k not in switches
        else:
            assert jh <= rl-MARGIN or jl >= rh+MARGIN
            if k in switches:
                why = 'sector witness'
            elif jh <= rl-MARGIN:
                ev = Event(z, 'above', rl+MARGIN, rh+MARGIN)
                assert not ev.sector(18000), k
                why = 'no spatial dominance'
            else:
                ev = Event(z, 'below', rl-MARGIN, rh-MARGIN)
                assert not ev.sector(18000), k
                why = 'no endpoint dominance'
        passed = max(jh, rh) <= THRESHOLD
        added = False
        if passed:
            ans, _, _, _ = aligned_test(f, 1, THRESHOLD.numerator, THRESHOLD.denominator)
            assert ans in ('bounded', 'exceeds'), k
            added = ans == 'exceeds'
        assert added == (k in new)
        strict = ''
        if k in new and k not in switches:
            ev = Event(z, 'below', rl+MARGIN, rh+MARGIN)
            strict = int(not ev.sector(18000))
        rows.append([k, r['Cohort'], r['CaseIndex'], r['Transition'], why, int(k in switches),
                     int(not passed), int(added), strict])
        if i % 100 == 0:
            print('Replayed', i, flush=True)
    write('replay', ['ID', 'Cohort', 'CaseIndex', 'Transition', 'OrderingCheck', 'Switch',
                     'BaselineViolation', 'NewViolation', 'StrictSpatialForNonSwitchingAddition'], rows)
    print('Cohort, baseline violation, additional violation:', Counter((r[1], r[6], r[7]) for r in rows))


def main():
    args.out.mkdir(parents=True, exist_ok=True)
    data, chosen, env, new, switches = archive()
    onset_rows = onset(data, chosen, new, switches)
    if not args.limits_only:
        switch_rows = switching(data, chosen, env, switches)
        report(chosen, onset_rows, switch_rows)
        replay(data, chosen, env, switches, new)


if __name__ == '__main__':
    main()

