import argparse
import csv
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARMS = ("a00", "a01", "a10", "a11")
TOL = 1e-5
LIMIT = 1.00000001


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_bounds(rows, design_id, prefix):
    out = defaultdict(dict)
    for r in rows:
        key = (int(r["CaseIndex"]), r[design_id])
        lo, hi = float(r[prefix + "Lower"]), float(r[prefix + "Upper"])
        assert lo <= hi and (hi <= LIMIT or lo > LIMIT)
        assert r[prefix + "Status"] == ("pass" if hi <= LIMIT else "violation")
        assert r["Constraint"] not in out[key]
        out[key][r["Constraint"]] = hi
    assert all(len(v) == 9 for v in out.values())
    return out


def compare(root, fresh, output):
    orig = root / "results/combinations"
    returned = check_bounds(read(orig / "returned_decisions.csv"), "Arm", "Final")
    paired = check_bounds(read(orig / "paired_decisions.csv"), "Mask", "Final")
    recomputed = check_bounds(read(fresh / "bounds.csv"), "Choice", "")
    checks = {(int(r["CaseIndex"]), r["Arm"]): int(r["Nine"])
              for r in read(root / "reassessment/decisions.csv") if r["CaseIndex"] != "ALL"}
    groups = defaultdict(dict)
    weights = {}
    for r in read(root / "results/design/group_geometry_and_mass.csv"):
        i, g, s = (int(r[k]) for k in ("CaseIndex", "GroupID", "SectionID"))
        groups[i, r["Arm"]][g] = s
        weight = float(r["IndependentMass_kg"])
        assert abs(weights.setdefault((i, g, s), weight) - weight) < TOL
    cases = sorted({i for i, arm in groups})
    assert len(cases) == 48 and set(groups) == set(product(cases, ARMS))
    ids = {key: tuple(row[g] for g in range(1, len(row)+1)) for key, row in groups.items()}

    def mass(i, sections):
        return sum(weights[i, g, s] for g, s in enumerate(sections, 1))

    def index(rows, bounds, field):
        out = defaultdict(dict)
        for r in rows:
            i = int(r["CaseIndex"])
            key = tuple(map(int, r["SectionIDs"].split(";")))
            ratios = bounds[i, r[field]]
            assert key not in out[i] and abs(mass(i, key) - float(r["Mass_kg"])) < TOL
            assert r["Status"] == ("pass" if max(ratios.values()) <= LIMIT else "violation")
            out[i][key] = ratios
        assert sum(map(len, out.values())) == len(bounds)
        return out

    pair = index(read(orig / "section_combinations.csv"), paired, "Mask")
    new = index(read(fresh / "assignments.csv"), recomputed, "Choice")
    assert len(paired) == 340 and len(recomputed) == 40 and set(new) == {10, 25, 36}
    comparison, inventory = [], []
    for i in cases:
        passes = [arm for arm in ARMS if max(returned[i, arm].values()) <= LIMIT]
        assert passes == [arm for arm in ARMS if checks[i, arm]]
        options = [ids[i, "a10"], ids[i, "a11"]]
        assert set(pair[i]) == set(product(*map(set, zip(*options))))
        if "a01" in passes:
            options.append(ids[i, "a01"])
        if "a00" in passes:
            assert ids[i, "a00"] in pair[i]
        expanded = new.get(i, pair[i])
        assert set(expanded) == set(product(*map(set, zip(*options))))
        for key in pair[i]:
            assert (max(pair[i][key].values()) <= LIMIT) == (max(expanded[key].values()) <= LIMIT)
        for arm in passes:
            assert max(expanded[ids[i, arm]].values()) <= LIMIT
        def feasible(pool):
            return sorted((mass(i, k), k) for k, ratios in pool.items() if max(ratios.values()) <= LIMIT)
        before, after = feasible(pair[i]), feasible(expanded)
        assert bool(passes) == bool(before) == bool(after)
        row = dict(CaseIndex=i, PairCount=len(pair[i]), PairPass=len(before),
                   ExpandedCount=len(expanded), ExpandedPass=len(after))
        if passes:
            best = min(mass(i, ids[i, a]) for a in passes)
            winners = " ".join(a for a in passes if abs(mass(i, ids[i, a]) - best) < TOL)
            m0, m1 = before[0][0], after[0][0]
            key = after[0][1]
            ratios = expanded[key]
            assert m1 <= min(best, m0)+TOL
            row.update(LightestArms=winners, FourMin_kg=round(best, 6), PairMin_kg=round(m0, 6),
                       ExpandedMin_kg=round(m1, 6), FourMinusPair_kg=round(best-m0, 6),
                       FourMinusExpanded_kg=round(best-m1, 6), PairMinusExpanded_kg=round(m0-m1, 6),
                       ExpandedSectionIDs=";".join(map(str, key)),
                       LargestUpperConstraint=max(ratios, key=ratios.get),
                       LargestUpper=max(ratios.values()))
        comparison.append(row)
        for key, ratios in sorted(expanded.items(), key=lambda item: mass(i, item[0])):
            inventory.append(dict(CaseIndex=i, SectionIDs=";".join(map(str, key)),
                                  InPair=int(key in pair[i]),
                                  MatchingArms=" ".join(a for a in ARMS if ids[i, a] == key),
                                  Mass_kg=round(mass(i, key), 6),
                                  PassNine=int(max(ratios.values()) <= LIMIT),
                                  MaximumUpper=max(ratios.values())))
    assert len(inventory) == 374
    output.mkdir(exist_ok=True, parents=True)
    fields = max(comparison, key=len).keys()
    write(output / "comparison.csv", [{k: row.get(k, "") for k in fields} for row in comparison])
    write(output / "inventory.csv", inventory)
    history = read(root / 'project/vendor/computation/data/derived/response_tables/S4/all_searches.csv')
    counts = []
    for arm in ARMS:
        a = [q for q in history if q['Partition']=='test' and q['Arm']==arm]
        assert len(a)==48 and len(set(int(q['CaseIndex']) for q in a))==48
        counts.append(dict(Arm=arm,Geometries=len(a),SearchCalls=sum(int(q['SearchCalls']) for q in a),
                           CommonFreshCalls=sum(int(q['CommonFreshCalls']) for q in a),
                           PassNine=sum(checks[int(q['CaseIndex']),arm] for q in a)))
    write(output / 'search_cost.csv',counts)
    added = [row for row in inventory if not row['InPair']]
    assert len(added)==34 and sum(bool(q['MatchingArms']) for q in added)==3

    print("Assignments by membership and eligibility",
          Counter((r["InPair"], r["PassNine"]) for r in inventory))
    for k in ("FourMinusPair_kg", "FourMinusExpanded_kg", "PairMinusExpanded_kg"):
        print(k, Counter("empty" if k not in r else "gain" if r[k] > TOL else
                         "loss" if r[k] < -TOL else "equal" for r in comparison))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=HERE.parent)
    parser.add_argument("--fresh", type=Path, default=HERE)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    compare(args.root, args.fresh, args.out)

