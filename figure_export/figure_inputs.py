import csv
import json
import argparse
from pathlib import Path
import numpy as np


def interaction_grid(f):
    station = np.linspace(0, 1, 65)[:, None]
    angle = np.deg2rad(np.arange(0, 361, 2))
    basis = np.stack((np.ones_like(angle), np.cos(angle), np.sin(angle)))
    axial, mi, mj, extra = [np.asarray(f[k]) @ basis for k in ('P', 'M0', 'M1', 'C')]
    p = np.maximum(0., (1-station)*axial[0]+station*axial[1])
    a = mi[:, None, :]*(1-station)+mj[:, None, :]*station
    v = 4*station*(1-station)*extra[:, None, :]
    def ratio(x, m):
        compression = np.maximum(0., x)
        assert np.max(compression) < f['NE']
        return compression/f['Ar'] + m/(f['Br']*(1-.88*compression/f['NE']))
    full = ratio(p, np.hypot(*(a+v)))
    base = ratio(p, np.hypot(*a))
    endpoint = ratio(axial.max(axis=0), np.maximum(np.hypot(*mi), np.hypot(*mj)))
    return full, base, endpoint


def grids(root, dest):
    base = root/'project/input/gain_control_fields'
    for case, member in ((54, 26), (60, 67)):
        source = f'c{case:03d}_a11_e{member:04d}_l04'
        raw = json.loads((base/(source+'.json')).read_text(encoding='utf-8-sig'))
        full, aff, endpoint = interaction_grid(raw['CanonicalField'])
        with (dest/(source+'.csv')).open('w', newline='', encoding='utf-8') as fp:
            table = csv.writer(fp, lineterminator='\n')
            table.writerow(('Station','Theta_deg','F','F0','Difference','EndpointAtTheta','Rgrid'))
            top = float(np.max(endpoint))
            for i in range(65):
                for j in range(181):
                    table.writerow((i/64, j*2, full[i,j], aff[i,j], full[i,j]-aff[i,j], endpoint[j], top))


def budgets(root, dest):
    base = root/'project/results/continuous/kernel/benchmark_rows.csv'
    traces = {}
    with base.open(encoding='utf-8-sig') as src:
        for r in csv.DictReader(src):
            pair = r['Scenario'], r['Method']
            k = int(r['FieldIndex'])
            outcome = tuple(int(r[c+t]) for c in 'JR' for t in ('BoxesEvaluated','Decision'))
            assert traces.setdefault(pair, {}).setdefault(k, outcome) == outcome
    with (dest/'budget_trace_counts.csv').open('w', newline='', encoding='utf-8') as fp:
        table = csv.writer(fp, lineterminator='\n')
        table.writerow(('Scenario','Method','BudgetPerTarget','Fields','MaxJCells','MaxRCells',
                        'JointResolved','JointPass','JointViolation'))
        for (scenario, method), rows in sorted(traces.items()):
            n = len(rows)
            assert n == (144 if scenario == 'near' else 1344)
            cap = [2048] if scenario == 'near' else [64, 256, 2048]
            for budget in cap:
                considered = [(p, q) for j, p, r, q in rows.values() if max(j, r) <= budget]
                assert len(considered) == n and all(abs(p*q) == 1 for p, q in considered)
                passed = sum(p == q == 1 for p, q in considered)
                table.writerow((scenario, method, budget, n, max(x[0] for x in rows.values()),
                                max(x[2] for x in rows.values()), n, passed, n-passed))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description="Reconstruct tower fields and resolution counts")
    parser.add_argument('--output', required=True, type=Path)
    target = parser.parse_args().output
    target.mkdir(parents=True, exist_ok=False)
    package = Path(__file__).resolve().parents[1]
    grids(package, target)
    budgets(package, target)
