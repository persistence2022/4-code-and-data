import argparse
import csv
import itertools
import math
from collections import defaultdict
from pathlib import Path
import compare


def table(path):
    with path.open("r", encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp))


def test_bounds():
    h = compare.Response(True, 1, 2)
    assert h.passes(1) and not h.passes(2)
    assert not compare.Response(False).passes(0)
    try:
        h.passes(1.5)
    except ValueError:
        pass
    else:
        raise AssertionError("Unresolved amplitude was silently assigned a decision")


def test_black_box():
    for signs in [(1, 1, 1), (-1, 1, -1)]:
        cost = {m: 15 + sum(signs[j]*(1 << j) for j in range(3) if m & (1 << j)) for m in range(8)}
        for flags in itertools.product([True, False], repeat=8):
            optimum = min((x for x in cost if flags[x]), key=cost.get, default=None)
            bound = math.inf if optimum is None else cost[optimum]
            minimum_checks = sum(cost[m] <= bound for m in range(1, 7))
            for method in compare.METHODS:
                seen = {0: flags[0], 7: flags[7]}

                def reveal(x):
                    assert x not in seen and x in cost
                    assert not any(v and cost[k] < cost[x] for k, v in seen.items())
                    seen[x] = flags[x]
                    return flags[x]

                for step, (x, best, certified) in enumerate(compare.trace(cost, seen.copy(), method, reveal, 11)):
                    assert (x is None) == (step == 0)
                    assert step == len(seen)-2
                    assert best == min((m for m in seen if seen[m]), key=cost.get, default=None)
                    ref = math.inf if best is None else cost[best]
                    assert certified == all(m in seen or cost[m] >= ref for m in cost)
                    if certified:
                        assert best == optimum and step >= minimum_checks
                if method not in ("restore", "descent"):
                    assert certified
                if method == "mass":
                    assert step == minimum_checks


def test_archive(root, out):
    data = defaultdict(dict)
    bounds = {}
    for r in table(root / "results/combinations/section_combinations.csv"):
        data[int(r["CaseIndex"])][int(r["Mask"])] = float(r["Mass_kg"]), r["Status"] == "pass"
    for r in table(root / "results/towers/directional_radius.csv"):
        bounds[int(r["CaseIndex"]), int(r["Mask"])] = float(r["Lower"]), float(r["Upper"])
    rows = table(out / "choices.csv")
    allrows = {(float(r["Target"]), int(r["CaseIndex"])) for r in rows}
    assert len(rows) == len(allrows) == 528
    assert allrows == {(x/4, i) for x in range(11) for i in data}
    for r in rows:
        i, t = int(r["CaseIndex"]), float(r["Target"])
        d = data[i]
        possible = {m for m in d if d[m][1] and bounds[i, m][0] >= t}
        assert len(possible) == int(r["Admissible"])
        winner = min(possible, key=lambda m: d[m][0], default=None)
        assert r["WinnerMask"] == ("" if winner is None else str(winner))
        kg = math.inf if winner is None else d[winner][0]
        if winner is not None:
            assert abs(float(r["Winner_kg"])-kg) < 1e-6
        prefix = {m for m in d if d[m][0] <= kg}
        unknown = prefix - {0, max(d)}
        assert list(map(int, r["Queries"].split())) == sorted(unknown, key=lambda m: d[m][0])
        assert int(r["NewChecks"]) == len(unknown)
        assert int(r["LazyLimits"]) == sum(t > 0 and d[m][1] for m in prefix)
        assert int(r["NewLimits"]) == sum(t > 0 and d[m][1] for m in unknown)
    for r in table(out / "amplitudes.csv"):
        subset = [x for x in rows if x["Target"] == r["Target"]]
        assert int(r["Feasible"]) == sum(bool(x["WinnerMask"]) for x in subset)
        for k in ["NewChecks", "NewLimits", "ParentLimits", "LazyLimits",
                  "EnumerationChecks", "EnumerationLimits", "Admissible"]:
            assert int(r[k]) == sum(int(x[k]) for x in subset)
    budgets = table(out / "budgets.csv")
    assert len(budgets) == 270
    for r in budgets:
        t = float(r["Target"])
        items = [x for x in rows if float(x["Target"]) == t]
        feasible = sum(bool(x["WinnerMask"]) for x in items)
        assert abs(float(r["Found"]) + float(r["MissedFeasible"]) - feasible) < 2e-6
        assert float(r["CertifiedMinima"]) <= float(r["MinimaFound"]) <= float(r["Found"])
        assert float(r["CertifiedEmpty"]) <= 48-feasible
        assert float(r["NewChecks"]) <= sum(min(int(r["Cap"]), int(x["EnumerationChecks"])) for x in items)
        if r["Method"] == "mass":
            assert int(float(r["NewChecks"])) == sum(min(int(r["Cap"]), int(x["NewChecks"])) for x in items)
        if int(r["Cap"]) == 128 and r["Method"] not in ("restore", "descent"):
            assert float(r["CertifiedMinima"]) == feasible and float(r["CertifiedEmpty"]) == 48-feasible
    picks = {(float(x["Target"]), x["Method"]): x for x in budgets if x["Cap"] == "128"}
    assert [float(picks[0, k]["NewChecks"]) for k in ["mass", "restore"]] == [90, 21]
    assert [float(picks[1, k]["NewChecks"]) for k in ["mass", "descent", "shells"]] == [142, 55, 143]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Python assertions are required.")
    cli = argparse.ArgumentParser(description='Independent exhaustive and adversarial checks of the decision replay.')
    cli.add_argument("--root", type=Path, default=compare.HERE.parent)
    cli.add_argument("--out", type=Path, default=compare.HERE / "results")
    args = cli.parse_args()
    test_bounds()
    test_black_box()
    test_archive(args.root, args.out)
    print("PASS: bracket convention, 512 synthetic instances, 528 exact choices and 270 budget records.")
