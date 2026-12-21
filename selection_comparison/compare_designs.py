"""Compare selection rules under common stability requirements."""

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass, field
from math import fsum
from pathlib import Path


LIMIT = 1.00000001
MASS_TOL = 1e-5  # kg, for matching independent evaluations
POOLS = ("A11", "Returns", "Paired", "Expanded")
PHASES = (60, 75, 90, 105, 120)
CENTRAL = (75, 90, 105)
# Each rule specifies the required phases and whether the rotation test applies.
RULES = {
    "Nominal": ((90,), False),
    "Central": (CENTRAL, False),
    "Five": (PHASES, False),
    "Rotation": ((90,), True),
    "CentralRotation": (CENTRAL, True),
    "Both": (PHASES, True)
}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        table = csv.DictWriter(handle, rows[0].keys(), lineterminator="\n")
        table.writeheader()
        table.writerows(rows)


def nominal_passes(path, column, prefix="Final"):
    checks = defaultdict(dict)
    for r in read(path):
        key = (int(r["CaseIndex"]), r[column])
        lo = float(r[prefix + "Lower"])
        hi = float(r[prefix + "Upper"])
        assert lo <= hi and (lo > LIMIT or hi <= LIMIT)
        assert r[prefix + "Status"] == ("pass" if hi <= LIMIT else "violation")
        assert r["Constraint"] not in checks[key]
        checks[key][r["Constraint"]] = hi <= LIMIT
    assert all(len(values) == 9 for values in checks.values())
    return {k: all(v.values()) for k, v in checks.items()}


@dataclass
class Design:
    case: int
    source: str
    index: str
    sections: str
    mass: float
    arms: tuple
    phase: dict = field(default_factory=dict)
    rotation: dict = field(default_factory=dict)

    def pools(self):
        if "a11" in self.arms:
            yield "A11"
        if self.arms:
            yield "Returns"
        if self.source == "paired":
            yield "Paired"
        yield "Expanded"

    def qualifies(self, rule):
        angles, check_rotation = RULES[rule]
        return (all(self.phase[g]["JointStatus"] == "pass" for g in angles)
                and (not check_rotation or self.rotation["AtUnit"] == "pass"))


def assignments(root):
    paired = root / "results/combinations"
    extension = root / "extended_choices"
    rows = read(extension / "inventory.csv")
    inventory = {(int(r["CaseIndex"]), r["SectionIDs"]): r for r in rows}
    assert len(inventory) == len(rows)
    cases = sorted({c for c, _ in inventory})
    direct = nominal_passes(paired / "returned_decisions.csv", "Arm")
    eligible = {(c, a) for (c, a), ok in direct.items() if ok and c in cases}
    found = set()
    designs = {}
    files = [
        ("paired", "Mask", paired / "section_combinations.csv", paired / "paired_decisions.csv", "Final"),
        ("additional", "Choice", extension / "assignments.csv", extension / "bounds.csv", "")
    ]
    for source, column, table, bounds, prefix in files:
        decisions = nominal_passes(bounds, column, prefix)
        for r in read(table):
            if source == "additional" and r["InPair"] == "1":
                continue
            c, idx, sections = int(r["CaseIndex"]), r[column], r["SectionIDs"]
            meta = inventory.pop((c, sections))
            ok = decisions[c, idx]
            assert ok == (meta["PassNine"] == "1") == (r["Status"] == "pass")
            assert (source == "paired") == (meta["InPair"] == "1")
            mass = float(r["Mass_kg"])
            assert abs(mass - float(meta["Mass_kg"])) < MASS_TOL
            arms = tuple(meta["MatchingArms"].split())
            assert all(direct[c, a] == ok for a in arms)
            if ok:
                key = source, c, idx
                assert key not in designs
                designs[key] = Design(c, source, idx, sections, mass, arms)
                found.update((c, arm) for arm in arms)
    assert not inventory and found == eligible
    return cases, designs


def attach_tests(root, designs):
    inputs = [
        ("paired", "phase_validation/phase_designs.csv", "results/towers/directional_radius.csv", "Mask"),
        ("additional", "phase_diagnostics/extension/phase_designs.csv", "extended_rotation/limits.csv", "Choice")
    ]
    for src, phases, limits, column in inputs:
        for r in read(root / phases):
            item = designs[src, int(r["Case"]), r["Mask"]]
            g = int(r["IncludedAngle_deg"])
            assert g not in item.phase and abs(item.mass - float(r["Mass_kg"])) < MASS_TOL
            lo = max(float(r[q + "_lower"]) for q in ("J", "R"))
            hi = max(float(r[q + "_upper"]) for q in ("J", "R"))
            assert lo <= hi and (lo > LIMIT or hi <= LIMIT)
            assert r["JointStatus"] == ("pass" if hi <= LIMIT else "exceeds")
            item.phase[g] = r
        for r in read(root / limits):
            item = designs[src, int(r["CaseIndex"]), r[column]]
            assert not item.rotation and abs(item.mass - float(r["Mass_kg"])) < MASS_TOL
            lo, hi = float(r["Lower"]), float(r["Upper"])
            assert lo < hi and (lo >= 1 or hi <= 1)
            assert r["AtUnit"] == ("pass" if lo >= 1 else "violation")
            item.rotation = r
    for item in designs.values():
        assert tuple(sorted(item.phase)) == PHASES and item.rotation
        assert item.qualifies("Nominal")


def compare(cases, designs):
    counts, minima, best = [], [], {}
    for rule in RULES:
        pools = {p: defaultdict(list) for p in POOLS}
        for item in designs.values():
            if item.qualifies(rule):
                for p in item.pools():
                    pools[p][item.case].append(item)
        record = dict(Requirement=rule)
        for p in POOLS:
            groups = pools[p]
            winners = {c: min(v, key=lambda x: x.mass) for c, v in groups.items()}
            best[rule, p] = winners
            record[p + "_assignments"] = sum(map(len, groups.values()))
            record[p + "_geometries"] = len(winners)
            record[p + "_changes"] = sum(
                x.sections != best["Nominal", p][c].sections for c, x in winners.items())
        direct = best[rule, "Returns"]
        expanded = best[rule, "Expanded"]
        assert direct.keys() <= expanded.keys()
        delta = {c: direct[c].mass - expanded[c].mass for c in direct}
        assert all(s >= 0 for s in delta.values())
        total = fsum(delta.values())
        record["NewCases"] = " ".join(str(c) for c in cases if c in expanded and c not in direct)
        record["LighterCases"] = " ".join(str(c) for c in cases if delta.get(c, 0) > 0)
        record["Saving_kg"] = round(total, 6)
        record["Saving_pct"] = round(100 * total / fsum(x.mass for x in direct.values()), 6)
        counts.append(record)
        for c in cases:
            record = dict(Requirement=rule, Case=c)
            for p in POOLS:
                x = best[rule, p].get(c)
                record[p + "_kg"] = round(x.mass, 6) if x else ""
                record[p + "_source"] = x.source if x else ""
                record[p + "_index"] = x.index if x else ""
            record["Saving_kg"] = round(delta[c], 6) if c in delta else ""
            record["ExpandedSections"] = expanded[c].sections if c in expanded else ""
            minima.append(record)
    return counts, minima, best


def example(best):
    out = []
    for rule, pool in [("Nominal", "Returns"), ("Nominal", "Paired"), ("Central", "Paired")]:
        x = best[rule, pool][34]
        for g in PHASES:
            r = x.phase[g]
            row = dict(Selection=rule, Pool=pool, Case=x.case, Source=x.source, Index=x.index,
                       MatchingArms=" ".join(x.arms), SectionIDs=x.sections, Mass_kg=round(x.mass, 6),
                       Phase_deg=g)
            for q in ("J", "R"):
                for k in ("lower", "upper", "member", "row"):
                    row[q + "_" + k] = r[q + "_" + k]
            row["JointStatus"] = r["JointStatus"]
            row["NominalRotationLower"] = x.rotation["Lower"]
            row["NominalRotationUpper"] = x.rotation["Upper"]
            out.append(row)
    return out


def group_comparisons(root, designs):
    """Factor the full case 34 pool by the source sections in groups 2, 3 and 5."""
    folder = root / "results/combinations"
    data = {int(r["Mask"]): r for r in read(folder / "section_combinations.csv")
            if int(r["CaseIndex"]) == 34}
    assert sorted(data) == list(range(128))
    assert all(r["ChangedGroupOrder"] == "2;3;4;5;6;7;8" for r in data.values())
    eligible = {int(idx): x for (source, case, idx), x in designs.items()
                if source == "paired" and case == 34}
    checks = defaultdict(set)
    for r in read(folder / "paired_decisions.csv"):
        if int(r["CaseIndex"]) == 34 and r["FinalStatus"] == "violation":
            checks[int(r["Mask"])].add(r["Constraint"])
    damage = {int(r["Mask"]): (float(r["FatigueLo"]), float(r["FatigueHi"]))
              for r in read(folder / "fatigue_resolution.csv") if int(r["CaseIndex"]) == 34}
    for i in data:
        assert (i in eligible) == (not checks[i])
        lo, hi = damage[i]
        assert lo <= hi and (lo > LIMIT or hi <= LIMIT)
        assert (lo > LIMIT) == ("S1Fatigue" in checks[i])

    classes = defaultdict(list)
    for i in sorted(data):
        classes[tuple((i >> (g - 2)) & 1 for g in (2, 3, 5))].append(i)
    grouped = []
    for (g2, g3, g5), ids in sorted(classes.items()):
        chosen = [eligible[i] for i in ids if i in eligible]
        tests = [x.phase[105] for x in chosen]
        assert all(x.phase[75]["JointStatus"] == "pass" for x in chosen)
        grouped.append(dict(
            G2=g2, G3=g3, G5=g5, Assignments=len(ids),
            NominalRFail=sum("MemberEndStabilityEnvelope" in checks[i] for i in ids),
            FatigueFail=sum("S1Fatigue" in checks[i] for i in ids),
            NominalPass=len(chosen),
            J105Fail=sum(t["J_status"] == "exceeds" for t in tests),
            R105Fail=sum(t["R_status"] == "exceeds" for t in tests),
            R105MinLower=min((float(t["R_lower"]) for t in tests), default=""),
            R105MaxUpper=max((float(t["R_upper"]) for t in tests), default=""),
            CentralPass=sum(x.qualifies("Central") for x in chosen),
            CentralRotationPass=sum(x.qualifies("CentralRotation") for x in chosen)))
    contrasts = []
    for group in (3, 5):
        for i in classes[1, int(group == 5), 0]:
            j = i | (1 << (group - 2))
            a, b = data[i], data[j]
            changes = [k for k, (s, t) in enumerate(
                zip(a["SectionIDs"].split(";"), b["SectionIDs"].split(";")), 1) if s != t]
            assert changes == [group]
            row = dict(Group=group, MaskBefore=i, MaskAfter=j,
                       DeltaMass_kg=round(float(b["Mass_kg"]) - float(a["Mass_kg"]), 6),
                       NominalBefore=int(i in eligible), NominalAfter=int(j in eligible),
                       DeltaDamageLo=damage[j][0] - damage[i][1],
                       DeltaDamageHi=damage[j][1] - damage[i][0],
                       DeltaR105Lo="", DeltaR105Hi="")
            if i in eligible and j in eligible:
                x, y = eligible[i].phase[105], eligible[j].phase[105]
                row["DeltaR105Lo"] = float(y["R_lower"]) - float(x["R_upper"])
                row["DeltaR105Hi"] = float(y["R_upper"]) - float(x["R_lower"])
            contrasts.append(row)
    return grouped, contrasts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for the five result files")
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1],
                        help="Path to Data and Code")
    args = parser.parse_args()
    cases, designs = assignments(args.root)
    attach_tests(args.root, designs)
    counts, minima, best = compare(cases, designs)
    detailed = example(best)
    grouped, contrasts = group_comparisons(args.root, designs)
    args.output.mkdir(parents=True, exist_ok=False)
    write(args.output / "coverage.csv", counts)
    write(args.output / "minima.csv", minima)
    write(args.output / "case34.csv", detailed)
    write(args.output / "case34_groups.csv", grouped)
    write(args.output / "case34_contrasts.csv", contrasts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled.")
    main()
