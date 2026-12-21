"""Compare direct search returns and a fixed expanded inventory at prescribed phases."""

import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIMIT = 1.00000001
SETS = {"Nominal": (90,), "Three": (75, 90, 105), "Five": (60, 75, 90, 105, 120)}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, header, data):
    with path.open("x", newline="", encoding="utf-8") as f:
        table = csv.writer(f)
        table.writerow(header.split())
        table.writerows(data)


def compare(root, search, phases, intervals, out):
    # A geometry and its ordered section vector identify a physical design.
    def identity(row):
        return int(row["CaseIndex"]), row["SectionIDs"]

    assignments = {r["AssignmentID"]: identity(r) for r in rows(search / "assignments.csv")}
    env = {r["AssignmentID"]: r for r in rows(search / "envelopes.csv")}
    stored = {}
    for source, filename, label in [
        ("paired", "results/combinations/section_combinations.csv", "Mask"),
        ("additional", "extended_choices/assignments.csv", "Choice"),
    ]:
        for r in rows(root / filename):
            if source == "additional" and int(r["InPair"]):
                continue
            stored[int(r["CaseIndex"]), source, r[label]] = identity(r)
    assert len(set(stored.values())) == 374

    mass, status, pool, identifiers = {}, {}, {}, {}
    for r in rows(phases / "decisions.csv"):
        p = int(r["Case"]), r["Source"], r["ID"]
        k = stored[p]
        pool[k] = p[1] + "-" + p[2]
        mass[k] = float(r["Mass_kg"])
        status[k, int(r["Phase"])] = bool(int(r["WeightedJoint"]))
    assert len(pool) == 223 and len(status) == 1115

    groups = {name: set() for name in ("OriginalA11", "OriginalDirect", "WeightedA11",
                                       "WeightedDirect", "OriginalExpanded")}
    groups["OriginalExpanded"] = set(pool)
    expected = set()
    for r in rows(search / "returns.csv"):
        if not int(r["AllGradientPass"]):
            continue
        idx, arm = r["AssignmentID"], r["Arm"]
        k = assignments[idx]
        assert k[0] == int(r["CaseIndex"])
        assert abs(mass.setdefault(k, float(r["Mass_kg"])) - float(r["Mass_kg"])) < 1e-5
        identifiers[k] = idx
        if r["EndpointRule"] == "unit":
            assert k in pool
            groups["OriginalDirect"].add(k)
            if arm == "a11":
                groups["OriginalA11"].add(k)
            if arm in ("a01", "a11"):
                continue
        else:
            assert arm in ("a01", "a11")
            expected.add((arm, idx))
        groups["WeightedDirect"].add(k)
        if arm == "a11":
            groups["WeightedA11"].add(k)
    groups["CombinedDirect"] = groups["WeightedDirect"] | groups["OriginalDirect"]
    groups["Union"] = groups["WeightedDirect"] | groups["OriginalExpanded"]
    assert len(expected) == 50
    assert len({assignments[i] for _, i in expected}) == 44
    assert len(groups["WeightedDirect"]) == 47

    seen = set()
    for r in rows(intervals / "phase_intervals.csv"):
        idx, arm = r["AssignmentID"], r["Arm"]
        k = assignments[idx]
        t = int(r["Phase_deg"])
        assert k[0] == int(r["Case"]) and float(r["PeakEulerRatio"]) < 1
        assert abs(mass[k] - float(r["Mass_kg"])) < 1e-5
        assert (arm, idx, t) not in seen
        seen.add((arm, idx, t))
        passed = True
        for key, old in (("J", "Spatial"), ("Gradient", "Gradient")):
            lo, hi = float(r[key + "Lower"]), float(r[key + "Upper"])
            assert lo <= hi and (hi <= LIMIT or lo > LIMIT)
            if t == 90:
                assert lo <= float(env[idx][old + "Upper"]) + 1e-10
                assert hi >= float(env[idx][old + "Lower"]) - 1e-10
            passed = passed and hi <= LIMIT
        assert passed == bool(int(r["JointPass"]))
        assert status.setdefault((k, t), passed) == passed
    assert seen == {(arm, idx, t) for arm, idx in expected for t in SETS["Five"]}

    summaries, minima = [], []
    cases = sorted({k[0] for k in stored.values()})
    for label, angles in SETS.items():
        winners = {}
        for name, designs in groups.items():
            qualified = {k for k in designs if all(status[k, t] for t in angles)}
            best = {}
            for case in cases:
                options = {k for k in qualified if k[0] == case}
                choice = min(options, key=lambda k: (mass[k], k), default=None)
                if choice:
                    best[case] = choice
                minima.append([label, name, case, len(options), identifiers.get(choice, ""),
                               pool.get(choice, ""), choice[1] if choice else "",
                               mass[choice] if choice else ""])
            winners[name] = best
        for name, best in winners.items():
            count = sum(all(status[k, t] for t in angles) for k in groups[name])
            for base in ("OriginalDirect", "WeightedDirect", "CombinedDirect"):
                other = winners[base]
                common = sorted(best.keys() & other.keys())
                diff = {c: mass[other[c]] - mass[best[c]] for c in common}
                added = sorted(best.keys() - other.keys())
                lost = sorted(other.keys() - best.keys())
                cheaper = [i for i, v in diff.items() if v > 1e-4]
                dearer = [i for i, v in diff.items() if v < -1e-4]
                net = sum(v for v in diff.values() if abs(v) > 1e-4)
                summaries.append([label, name, count, len(best), base, len(common),
                                  *(" ".join(map(str, z)) for z in (added, lost, cheaper, dearer)),
                                  round(net, 6)])
    out.mkdir(parents=True, exist_ok=False)
    write(out / "minima.csv", "Phases Pool Case QualifiedDesigns AssignmentID InventoryID "
          "SectionIDs Minimum_kg", minima)
    write(out / "comparison.csv", "Phases Pool QualifiedDesigns CoveredGeometries Reference "
          "CommonGeometries Added Lost Lighter Heavier NetSavingOnCommonCases_kg", summaries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--search", type=Path)
    parser.add_argument("--phases", type=Path)
    parser.add_argument("--intervals", type=Path, default=HERE)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__ or args.out.exists():
        parser.error("Enable assertions and choose a new output directory.")
    compare(args.root, args.search or args.root / "weighted_search",
            args.phases or args.root / "phase_weighting", args.intervals, args.out)


if __name__ == "__main__":
    main()

