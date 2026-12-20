import argparse
import csv
import math
import random
from collections import defaultdict, Counter
from dataclasses import dataclass
from pathlib import Path
from statistics import fmean, pstdev

HERE = Path(__file__).resolve().parent
CAPS = (0, 1, 2, 4, 8, 16, 32, 64, 128)
METHODS = ("mass", "restore", "descent", "shells", "restart", "uniform")
RANDOMIZED = {"restart", "uniform"}
TRIALS = 256
CHECKS = {"Strength", "Stability", "Slenderness", "DoverT", "TransitionDrift",
          "S1Fatigue", "RatedFrequency", "ElasticCombinedBeamGuard", "MemberEndStabilityEnvelope"}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        yield from csv.DictReader(fp)


def write(path, records):
    with path.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


@dataclass(frozen=True)
class Response:
    nine: bool
    lower: float | None = None
    upper: float | None = None

    def passes(self, target):
        if not self.nine or target == 0:
            return self.nine
        if target <= self.lower:
            return True
        if target >= self.upper:
            return False
        raise ValueError("Amplitude lies within a bracket. Refine before deciding.")


def load(root):
    groups = defaultdict(dict)
    for r in read(root / "results/design/group_geometry_and_mass.csv"):
        if r["Arm"] in {"a10", "a11"}:
            key = int(r["CaseIndex"]), r["Arm"]
            g = int(r["GroupID"])
            kg = (math.pi * float(r["Thickness_mm"]) *
                  (float(r["Diameter_mm"]) - float(r["Thickness_mm"])) *
                  float(r["NodalLength_mm"]) * float(r["Density_kg_per_mm3"]))
            assert g not in groups[key]
            groups[key][g] = int(r["SectionID"]), kg
    decision = defaultdict(dict)
    for r in read(root / "results/combinations/paired_decisions.csv"):
        k = int(r["CaseIndex"]), int(r["Mask"])
        lo, hi = float(r["FinalLower"]), float(r["FinalUpper"])
        assert lo <= hi and (hi <= 1.00000001 or lo > 1.00000001)
        passed = hi <= 1.00000001
        assert r["FinalStatus"] == ("pass" if passed else "violation")
        assert r["Constraint"] not in decision[k]
        decision[k][r["Constraint"]] = passed
    radius = {}
    for r in read(root / "results/towers/directional_radius.csv"):
        k = int(r["CaseIndex"]), int(r["Mask"])
        lo, hi = float(r["Lower"]), float(r["Upper"])
        assert k not in radius and 0 < lo < hi and hi - lo == 2**-30
        radius[k] = lo, hi
    mass, response = defaultdict(dict), defaultdict(dict)
    for r in read(root / "results/combinations/section_combinations.csv"):
        i, m = k = int(r["CaseIndex"]), int(r["Mask"])
        a, b = groups[i, "a10"], groups[i, "a11"]
        assert a.keys() == b.keys() and m not in mass[i]
        changed = [g for g in sorted(a) if a[g][0] != b[g][0]]
        assert ";".join(map(str, changed)) == r["ChangedGroupOrder"]
        assert len(changed) == int(r["GroupsChanged"]) and 0 <= m < 2**len(changed)
        selected = {g for bit, g in enumerate(changed) if m & (1 << bit)}
        items = [(b if g in selected else a)[g] for g in sorted(a)]
        assert ";".join(str(s) for s, _ in items) == r["SectionIDs"]
        mass[i][m] = math.fsum(v for _, v in items)
        assert abs(mass[i][m] - float(r["Mass_kg"])) < 1e-7
        assert decision[k].keys() == CHECKS
        passed = all(decision[k].values())
        if passed:
            assert all(float(r[x]) <= 1e-5 for x in ("DirectionGap", "ElasticGap", "EndpointGap"))
        assert r["Status"] == ("pass" if passed else "violation")
        assert passed == (k in radius)
        response[i][m] = Response(passed, *radius.get(k, (None, None)))
    assert len(mass) == 48 and sum(map(len, mass.values())) == len(decision) == 340
    assert len(radius) == 152 and sum(len({0, max(d)}) for d in mass.values()) == 70
    for d in mass.values():
        x = sorted(d.values())
        assert set(d) == set(range(len(x))) and len(x).bit_count() == 1
        assert all(b - a > 1e-6 for a, b in zip(x, x[1:]))
    return mass, response


def trace(mass, parents, method, ask, seed):
    rng = random.Random(seed)
    last = len(mass) - 1
    rank = sorted(mass, key=mass.get)
    winner = next((m for m in rank if parents.get(m)), None)
    pending = [m for m in rank if m not in parents and (winner is None or mass[m] < mass[winner])]
    yield None, winner, not pending
    while pending:
        if method == "mass":
            x = pending[0]
        elif method == "restore":
            x = next((m for m in pending if (m ^ last).bit_count() == 1), None)
        elif method == "shells":
            x = min(pending, key=lambda m: min(m.bit_count(), (m ^ last).bit_count()))
        elif method in ("descent", "restart"):
            starts = parents if winner is None else [winner]
            x = next((m for m in pending if any((m ^ s).bit_count() == 1 for s in starts)), None)
            if x is None and method == "restart":
                x = rng.choice(pending)
        elif method == "uniform":
            x = rng.choice(pending)
        else:
            raise ValueError(method)
        if x is None:
            return
        pending.remove(x)
        if ask(x):
            winner = x
            pending = [m for m in pending if mass[m] < mass[x]]
        yield x, winner, not pending


def exact(i, mass, responses, target, nominal):
    parents = {0, len(mass) - 1}
    rank = sorted(mass, key=mass.get)
    prefix = []
    opt = None
    for m in rank:
        prefix.append(m)
        if responses[m].passes(target):
            opt = m
            break
    passes = [m for m in rank if responses[m].passes(target)]
    parent = next((m for m in passes if m in parents), None)
    unknown = set(prefix) - parents
    q = int(target > 0)

    def kg(x):
        return "" if x is None else round(mass[x], 6)

    return dict(Target=target, CaseIndex=i, Choices=len(rank), Admissible=len(passes),
                ParentMask="" if parent is None else parent, Parent_kg=kg(parent),
                WinnerMask="" if opt is None else opt, Winner_kg=kg(opt),
                LambdaLower="" if opt is None else responses[opt].lower,
                LambdaUpper="" if opt is None else responses[opt].upper,
                DeltaFromNominal_kg="" if opt is None else round(mass[opt]-mass[nominal], 6),
                NewChecks=len(unknown), ParentLimits=q*sum(responses[m].nine for m in parents),
                NewLimits=q*sum(responses[m].nine for m in unknown),
                LazyLimits=q*sum(responses[m].nine for m in prefix),
                EnumerationChecks=len(rank)-len(parents),
                EnumerationLimits=q*sum(r.nine for r in responses.values()),
                Queries=" ".join(str(m) for m in prefix if m not in parents))


def play(i, mass, responses, target, method, trial):
    parents = {m: responses[m].passes(target) for m in {0, len(mass)-1}}
    seed = 1000003 * i + trial
    stream = trace(mass, parents, method, lambda m: responses[m].passes(target), seed)
    queried = []
    radii = 0
    snapshots = []
    for m, winner, complete in stream:
        if m is not None:
            queried.append(m)
            radii += int(target > 0 and responses[m].nine)
        snapshots.append((winner, complete, len(queried), radii))
    return snapshots


def compare(masses, responses, target, optima):
    rows = []
    for method in METHODS:
        repeats = TRIALS if method in RANDOMIZED else 1
        stats = {cap: [] for cap in CAPS}
        for trial in range(repeats):
            totals = {cap: Counter() for cap in CAPS}
            for i, mass in masses.items():
                opt = optima[i]
                sequence = play(i, mass, responses[i], target, method, trial)
                for cap, counts in totals.items():
                    winner, complete, calls, radii = sequence[min(cap, len(sequence)-1)]
                    assert calls <= cap and (not complete or winner == opt)
                    gap = 0 if winner is None else mass[winner] - mass[opt]
                    counts.update(NewChecks=calls, NewLimits=radii, Found=int(winner is not None),
                                  MinimaFound=int(winner is not None and winner == opt),
                                  CertifiedMinima=int(complete and winner is not None),
                                  CertifiedEmpty=int(complete and winner is None),
                                  MissedFeasible=int(opt is not None and winner is None),
                                  ExcessOnFound_kg=gap)
            for cap in CAPS:
                stats[cap].append(totals[cap])
        for cap, group in stats.items():
            avgs = {k: round(fmean(x[k] for x in group), 6) for k in group[0]}
            rows.append(dict(Target=target, Method=method, Cap=cap, Trials=repeats, **avgs,
                             SDMinima=round(pstdev(x["MinimaFound"] for x in group), 6),
                             SDChecks=round(pstdev(x["NewChecks"] for x in group), 6)))
    return rows


def run(root, out):
    masses, responses = load(root)
    out.mkdir(parents=True, exist_ok=True)
    detail, summary, budget = [], [], []
    nominal = {}
    for target in (j/4 for j in range(11)):
        optima, cases = {}, []
        for i, mass in sorted(masses.items()):
            if target == 0:
                nominal[i] = min((m for m in mass if responses[i][m].nine), key=mass.get, default=None)
            row = exact(i, mass, responses[i], target, nominal[i])
            cases.append(row)
            optima[i] = None if row["WinnerMask"] == "" else row["WinnerMask"]
            best, done, calls, limits = play(i, mass, responses[i], target, "mass", 0)[-1]
            assert done and best == optima[i] and calls == row["NewChecks"] and limits == row["NewLimits"]
        detail.extend(cases)
        metrics = ("Admissible", "NewChecks", "ParentLimits", "NewLimits",
                   "LazyLimits", "EnumerationChecks", "EnumerationLimits")
        summary.append(dict(Target=target, Feasible=sum(x is not None for x in optima.values()),
                            WithParent=sum(r["ParentMask"] != "" for r in cases),
                            Retained=sum(x is not None and x == nominal[i] for i, x in optima.items()),
                            NewWinners=sum(r["WinnerMask"] not in ("", 0, r["Choices"]-1) for r in cases),
                            **{k: sum(r[k] for r in cases) for k in metrics}))
        if target in (0, 1, 1.25, 1.5, 2):
            budget.extend(compare(masses, responses, target, optima))
    write(out / "amplitudes.csv", summary)
    write(out / "choices.csv", detail)
    write(out / "budgets.csv", budget)
    print(f"Audited {len(masses)} geometries. Wrote {len(summary)} targets and {len(budget)} comparisons.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions are required.")
    parser = argparse.ArgumentParser(description='Replay budgeted section choices with hidden feasibility responses. Python 3.12.')
    parser.add_argument("--root", type=Path, default=HERE.parent, help="Data and Code directory")
    parser.add_argument("--out", type=Path, default=HERE / "results")
    args = parser.parse_args()
    run(args.root, args.out)
