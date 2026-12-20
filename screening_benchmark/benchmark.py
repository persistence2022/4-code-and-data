import argparse
import csv
import os
import platform
import statistics
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

for key in ("MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def configure(root, processor):
    if processor is not None:
        if os.name == 'nt':
            import ctypes
            lib = ctypes.WinDLL('kernel32', use_last_error=True)
            lib.GetCurrentProcess.restype = ctypes.c_void_p
            lib.SetProcessAffinityMask.argtypes = (ctypes.c_void_p, ctypes.c_size_t)
            if not lib.SetProcessAffinityMask(lib.GetCurrentProcess(), 1 << processor):
                raise ctypes.WinError(ctypes.get_last_error())
        elif hasattr(os, 'sched_setaffinity'):
            os.sched_setaffinity(0, {processor})
        else:
            raise ValueError("Omit the processor list on this platform.")
    sys.path.insert(0, str(root / "mechanics"))
    import tower_radius as tr
    return tr


def evaluate(tr, arr, screened):
    start = time.perf_counter_ns()
    grain = 3 * tr.UNIT
    rough = []
    for i, row in enumerate(arr):
        field = tr.integer_field(tr.as_field(row))
        lower = tr.first_bound(field) if screened else -1
        if lower < grain:
            rough.append((tr.heuristic(row), i, field, lower))
    rough.sort()
    high = grain
    checks = tested = 0
    event = None
    for _, i, field, lower in rough:
        if lower >= high - 1:
            continue
        tested += 1
        pt = tr.test(field, high - 1)
        checks += 1
        if pt is None:
            continue
        high -= 1
        lo = max(0, lower)
        while high - lo > 1:
            mid = (high + lo) // 2
            got = tr.test(field, mid)
            checks += 1
            if got is None:
                lo = mid
            else:
                high, pt = mid, got
        event = (i, pt, field)
    assert event is not None and 2 <= high < grain
    i, pt, field = event
    assert tr.test(field, high - 1) is None and tr.test(field, high) is not None
    witness = tr.point_values(arr[i], pt, high)
    assert witness['AlignedInteraction'] >= tr.NUM / tr.DEN - 2e-14
    unit = tr.point_values(arr[i], pt, tr.UNIT)
    assert np.isfinite(unit['AlignedInteraction'])
    result = (high, witness['Member'], witness['Load'], len(rough), tested, checks)
    del rough
    elapsed = (time.perf_counter_ns() - start) / 1e9
    return result, elapsed


def process(root, source, tasks, processor, repeats):
    tr = configure(root, processor)
    from angular_enclosures import transforms
    transforms(8)
    transforms(16)
    output = []
    for rank, ref in tasks:
        ci, mask = int(ref['CaseIndex']), int(ref['Mask'])
        arr = np.fromfile(source / f'tower_{ci:03d}_{mask:03d}.bin', dtype='<f8').reshape(-1, 25)
        assert len(arr) == int(ref['Fields'])
        assert len(set(map(tuple, arr[:, :2]))) == len(arr)
        expected = (int(float(ref['Upper']) * tr.UNIT), int(ref['Member']), int(ref['Load']))
        assert (expected[0] - 1) / tr.UNIT == float(ref['Lower'])
        assert ((expected[0] - 1 >= tr.UNIT) == (ref['AtUnit'] == 'pass'))
        observations = {True: [], False: []}
        counts = {}
        for rep in range(repeats):
            first = (rank + rep) % 2 == 0
            for screened in (first, not first):
                result, seconds = evaluate(tr, arr, screened)
                assert result[:3] == expected, (ci, mask, screened, result, expected)
                assert result[3:] == counts.setdefault(screened, result[3:])
                observations[screened].append(seconds)
        assert counts[True][0] == int(ref['InitialCandidates'])
        assert counts[True][2] == int(ref['BoundsTested'])
        assert counts[False][0] == counts[False][1] == len(arr)
        row = dict(CaseIndex=ci, Mask=mask, Members=len(arr)//14, Fields=len(arr),
                   Lower=float(ref['Lower']), Upper=float(ref['Upper']), Member=expected[1],
                   Load=expected[2], AtUnit=ref['AtUnit'], First='on' if rank%2 == 0 else 'off')
        for screened, label in [(True,'On'), (False,'Off')]:
            for k,v in zip(('Candidates','TestedFields','Tests'), counts[screened]):
                row[label+k] = v
            for j,t in enumerate(observations[screened],1):
                row[f'{label}{j}_s'] = t
            row[label+'Median_s'] = statistics.median(observations[screened])
        row['RatioOffOn'] = row['OffMedian_s'] / row['OnMedian_s']
        print(ci, mask, len(arr), round(row['RatioOffOn'], 2), flush=True)
        output.append(row)
    return output


def load_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as inp:
        return list(csv.DictReader(inp))


def main():
    parser = argparse.ArgumentParser(description='Matched comparison of the full-tower rotation-limit search.')
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--fields', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--processors', type=int, nargs='+')
    args = parser.parse_args()
    if not __debug__ or args.repeats < 1:
        raise ValueError('Use enabled assertions and a positive repetition count.')
    if args.output.exists():
        raise FileExistsError('Use a new output filename.')
    root = args.root.resolve()
    refs = load_rows(root / 'results/towers/directional_radius.csv')
    assert len(refs) == 152
    minima = {}
    for row in sorted(refs, key=lambda v: (float(v['Mass_kg']), int(v['Mask']))):
        minima.setdefault(int(row['CaseIndex']), row)
    tasks = sorted(minima.values(), key=lambda v: (int(v['Fields']), int(v['CaseIndex'])))
    assert len(tasks) == 42 and sum(int(v['Fields']) for v in tasks) == 81424
    cpus = args.processors or [None]
    assert len(set(cpus)) == len(cpus) and len(cpus) <= len(tasks)
    groups = [[] for _ in cpus]
    costs = [0] * len(cpus)
    for rank in reversed(range(len(tasks))):
        worker = costs.index(min(costs))
        groups[worker].append((rank, tasks[rank]))
        costs[worker] += int(tasks[rank]['Fields'])
    print(platform.platform(), platform.python_version(), np.__version__, cpus, costs, flush=True)
    with ProcessPoolExecutor(max_workers=len(cpus)) as pool:
        jobs = [pool.submit(process, root, args.fields, group, cpu, args.repeats)
                for cpu,group in zip(cpus,groups)]
        results = [v for job in jobs for v in job.result()]
    results.sort(key=lambda row: (row['Fields'], row['CaseIndex']))
    assert len(results) == len(tasks)
    with args.output.open('x', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)


if __name__ == '__main__':
    main()

