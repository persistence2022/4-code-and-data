"""Compare stability requirements on fixed, finite sets of tower assignments."""

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass, field
from math import fsum
from pathlib import Path


LIMIT = 1.00000001
MASS_TOL = 1e-5  # kg
J = "Stability"
R = "MemberEndStabilityEnvelope"
COMMON = ("Strength", "S1Fatigue", "Slenderness", "DoverT", "TransitionDrift",
          "RatedFrequency", "ElasticCombinedBeamGuard")
POOLS = ("Returns", "Paired", "Expanded", "Union")
CENTRAL = (75, 90, 105)
FIVE = (60, 75, 90, 105, 120)
RULES = {
    "Nominal": ((90,), False),
    "Central": (CENTRAL, False),
    "Five": (FIVE, False),
    "Rotation": ((90,), True),
    "CentralRotation": (CENTRAL, True),
    "Both": (FIVE, True)
}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        output = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        output.writeheader()
        output.writerows(rows)


def ids(values):
    return " ".join(map(str, sorted(values)))


def fmt(x):
    return f"{x:.6f}"


def interval_passes(lower, upper):
    lo, hi = float(lower), float(upper)
    assert lo <= hi and (hi <= LIMIT or lo > LIMIT), (lo, hi)
    return hi <= LIMIT


def decisions(path, column, prefix="Final"):
    checks = defaultdict(dict)
    for r in read(path):
        key = int(r["CaseIndex"]), r[column]
        name = r["Constraint"]
        assert name not in checks[key]
        ok = interval_passes(r[prefix + "Lower"], r[prefix + "Upper"])
        assert r[prefix + "Status"] == ("pass" if ok else "violation")
        checks[key][name] = ok
    assert all(set(v) == {*COMMON, J, R} for v in checks.values())
    return checks


@dataclass
class Design:
    case: int
    sections: str
    mass: float
    checks: dict
    arms: set = field(default_factory=set)
    mask: str = ""
    choice: str = ""
    phase: dict = field(default_factory=dict)
    rotation: bool | None = None

    def in_pool(self, pool):
        return {"Returns": bool(self.arms), "Paired": bool(self.mask),
                "Expanded": bool(self.mask or self.choice), "Union": True}[pool]

    def eligible(self):
        return all(self.checks[q] for q in COMMON)

    def nominal(self):
        return all(self.checks.values())

    def qualifies(self, rule):
        angles, rotation = RULES[rule]
        return self.nominal() and all(self.phase[a] for a in angles) and (
            not rotation or self.rotation)


def build_inventory(root):
    combinations = root / "results/combinations"
    extended = root / "extended_choices"
    returned = decisions(combinations / "returned_decisions.csv", "Arm")
    groups = defaultdict(dict)
    for r in read(root / "results/design/group_geometry_and_mass.csv"):
        key = int(r["CaseIndex"]), r["Arm"]
        g = int(r["GroupID"])
        assert g not in groups[key]
        groups[key][g] = (r["SectionID"], float(r["IndependentMass_kg"]))
    cases = sorted({c for c, arm in groups})
    assert len(cases) == 48
    assert set(groups) == {(c, a) for c in cases for a in ("a00", "a01", "a10", "a11")}
    designs = {}

    def merge(case, sections, mass, checks):
        assert case in cases and mass > 0
        key = case, sections
        if key not in designs:
            designs[key] = Design(case, sections, mass, checks)
        d = designs[key]
        assert abs(d.mass - mass) < MASS_TOL and d.checks == checks, key
        return d

    for (c, arm), data in groups.items():
        assert sorted(data) == list(range(1, len(data) + 1))
        sections = ";".join(data[g][0] for g in sorted(data))
        mass = fsum(m for s, m in data.values())
        merge(c, sections, mass, returned[c, arm]).arms.add(arm)

    for paired, folder, table, bounds, field_name, prefix in [
        (True, combinations, "section_combinations.csv", "paired_decisions.csv", "Mask", "Final"),
        (False, extended, "assignments.csv", "bounds.csv", "Choice", "")
    ]:
        tests = decisions(folder / bounds, field_name, prefix)
        for r in read(folder / table):
            c, idx, mass = int(r["CaseIndex"]), r[field_name], float(r["Mass_kg"])
            d = merge(c, r["SectionIDs"], mass, tests.pop((c, idx)))
            assert r["Status"] == ("pass" if d.nominal() else "violation")
            if paired:
                assert not d.mask
                d.mask = idx
            else:
                assert not d.choice and bool(d.mask) == bool(int(r["InPair"]))
                d.choice = idx
            if paired or not d.mask:
                d.mass = mass
        assert not tests

    expanded = {k: d for k, d in designs.items() if d.in_pool("Expanded")}
    for r in read(extended / "inventory.csv"):
        d = expanded.pop((int(r["CaseIndex"]), r["SectionIDs"]))
        assert abs(d.mass - float(r["Mass_kg"])) < MASS_TOL
        assert d.arms == set(r["MatchingArms"].split())
        assert d.nominal() == bool(int(r["PassNine"]))
        assert bool(d.mask) == bool(int(r["InPair"]))
    assert not expanded
    assert all(d.in_pool("Expanded") for d in designs.values() if d.nominal())
    return cases, [designs[key] for key in sorted(designs)]


def additional_requirements(root, designs):
    for paired, phases, limits, index in [
        (True, "phase_validation/phase_designs.csv", "results/towers/directional_radius.csv", "Mask"),
        (False, "phase_diagnostics/extension/phase_designs.csv", "extended_rotation/limits.csv", "Choice")
    ]:
        lookup = {(d.case, d.mask if paired else d.choice): d for d in designs
                  if d.nominal() and bool(d.mask) == paired}
        for r in read(root / phases):
            d = lookup[int(r["Case"]), r["Mask"]]
            angle = int(r["IncludedAngle_deg"])
            assert abs(d.mass - float(r["Mass_kg"])) < MASS_TOL and angle not in d.phase
            ok = interval_passes(max(float(r[q + "_lower"]) for q in ("J", "R")),
                                 max(float(r[q + "_upper"]) for q in ("J", "R")))
            assert r["JointStatus"] == ("pass" if ok else "exceeds")
            d.phase[angle] = ok
        for r in read(root / limits):
            d = lookup.pop((int(r["CaseIndex"]), r[index]))
            lo, hi = float(r["Lower"]), float(r["Upper"])
            assert abs(d.mass - float(r["Mass_kg"])) < MASS_TOL
            assert lo < hi and (lo >= 1 or hi <= 1)
            assert sorted(d.phase) == list(FIVE) and d.phase[90]
            assert r["AtUnit"] == ("pass" if lo >= 1 else "violation")
            d.rotation = lo >= 1
        assert not lookup


def winners(designs):
    by_case = defaultdict(list)
    for d in designs:
        by_case[d.case].append(d)
    return {c: min(items, key=lambda x: (x.mass, x.sections)) for c, items in by_case.items()}


def cross_counts(rows, left, right):
    return [sum(left(d) == a and right(d) == b for d in rows)
            for a, b in [(True, True), (True, False), (False, True), (False, False)]]


def inventory(designs):
    rows = []
    for d in designs:
        row = dict(Case=d.case, SectionIDs=d.sections, Mass_kg=fmt(d.mass),
                   MatchingArms=ids(d.arms), Mask=d.mask, Choice=d.choice,
                   PassSeven=int(d.eligible()), PassJ=int(d.checks[J]), PassR=int(d.checks[R]),
                   PassNine=int(d.nominal()))
        if d.nominal():
            row.update(PassRotation=int(d.rotation), PassCentral=int(d.qualifies("Central")),
                       PassFive=int(d.qualifies("Five")))
        else:
            row.update(PassRotation="", PassCentral="", PassFive="")
        rows.append(row)
    return rows


def compare_stability(cases, designs):
    summary, minima = [], []
    for pool in POOLS:
        members = [d for d in designs if d.in_pool(pool)]
        eligible = [d for d in members if d.eligible()]
        both, j, r, neither = cross_counts(eligible, lambda d: d.checks[J], lambda d: d.checks[R])
        best = {label: winners(d for d in eligible if all(d.checks[t] for t in tests))
                for label, tests in [("J", [J]), ("R", [R]), ("JR", [J, R])]}
        assert best["J"].keys() == best["R"].keys() == best["JR"].keys()
        common = sorted(best["JR"])
        row = dict(Pool=pool, Assignments=len(members), PassSeven=len(eligible),
                   PassBoth=both, PassJOnly=j, PassROnly=r, PassNeither=neither,
                   CommonGeometries=len(common))
        total = {s: fsum(best[s][c].mass for c in common) for s in best}
        row.update({s + "_kg": fmt(total[s]) for s in best})
        for start, added in [("J", "R"), ("R", "J")]:
            affected = [c for c in common if best[start][c].sections != best["JR"][c].sections]
            delta = total["JR"] - total[start]
            assert all(best[start][c].mass <= best["JR"][c].mass for c in common)
            row["Add" + added + "_changes"] = len(affected)
            row["Add" + added + "_cases"] = ids(affected)
            row["Add" + added + "_kg"] = fmt(delta)
            row["Add" + added + "_pct"] = fmt(100 * delta / total[start])
        summary.append(row)
        for c in cases:
            item = dict(Pool=pool, Case=c, PassSeven=sum(d.case == c for d in eligible))
            for s in best:
                d = best[s].get(c)
                item[s + "_kg"] = fmt(d.mass) if d else ""
                item[s + "_sections"] = d.sections if d else ""
            for start, added in [("J", "R"), ("R", "J")]:
                item["Add" + added + "_kg"] = (
                    fmt(best["JR"][c].mass - best[start][c].mass) if c in common else "")
            minima.append(item)
    return summary, minima


def compare_rotation(designs):
    paired = [d for d in designs if d.mask and d.nominal()]
    lightest = winners(paired)
    rows, choices = [], []
    for c in sorted(lightest):
        d = lightest[c]
        item = dict(Case=c, Mask=d.mask, SectionIDs=d.sections, Mass_kg=fmt(d.mass),
                    PassRotation=int(d.rotation))
        item.update({"Pass" + str(a): int(d.phase[a]) for a in FIVE})
        item.update(PassCentral=int(d.qualifies("Central")), PassFive=int(d.qualifies("Five")))
        choices.append(item)
    for sample, subset in [("Lightest", list(lightest.values())), ("All", paired)]:
        for omit in (False, True):
            selected = [d for d in subset if not omit or d.case != 34]
            for rule in ("Central", "Five"):
                counts = cross_counts(selected, lambda d: d.rotation, lambda d: d.qualifies(rule))
                rows.append(dict(PairedSample=sample, Omit34=int(omit), PhaseSet=rule,
                                 Assignments=len(selected), Geometries=len({d.case for d in selected}),
                                 Both=counts[0], RotationOnly=counts[1], PhasesOnly=counts[2],
                                 Neither=counts[3]))
    return rows, choices


def compare_savings(designs):
    rows = []
    for rule in RULES:
        qualifying = [d for d in designs if d.qualifies(rule)]
        for omit in (False, True):
            selected = [d for d in qualifying if not omit or d.case != 34]
            direct = winners(d for d in selected if d.arms)
            expanded = winners(d for d in selected if d.in_pool("Expanded"))
            assert direct.keys() <= expanded.keys()
            delta = {c: d.mass - expanded[c].mass for c, d in direct.items()}
            assert all(x >= 0 for x in delta.values())
            lighter = [c for c, x in delta.items() if x > MASS_TOL]
            savings = fsum(delta.values())
            baseline = fsum(d.mass for d in direct.values())
            reduced = fsum(expanded[c].mass for c in direct)
            rows.append(dict(Requirement=rule, Omit34=int(omit), CommonGeometries=len(direct),
                             ExpandedGeometries=len(expanded), NewCases=ids(expanded.keys() - direct.keys()),
                             LighterCases=ids(lighter), Returns_kg=fmt(baseline), ExpandedCommon_kg=fmt(reduced),
                             Saving_kg=fmt(savings), Saving_pct=fmt(100 * savings / baseline),
                             Saving34_kg=fmt(delta[34]) if 34 in delta else "",
                             Share34_pct=fmt(100 * delta[34] / savings) if 34 in delta and savings else ""))
    return rows


def analyse(root):
    cases, designs = build_inventory(root)
    additional_requirements(root, designs)
    effects, minima = compare_stability(cases, designs)
    counts, choices = compare_rotation(designs)
    return {"assignments": inventory(designs), "constraint_effects": effects,
            "conditional_minima": minima, "paired_cross_counts": counts,
            "paired_nominal_minima": choices, "selection_savings": compare_savings(designs)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertions enabled.")
    root, target = args.root.resolve(), args.output.resolve()
    if target.is_relative_to(root) or target.exists():
        parser.error("Choose an unused output directory outside the input tree.")
    tables = analyse(root)
    target.mkdir(parents=True, exist_ok=False)
    for title, rows in tables.items():
        write(target / (title + ".csv"), rows)


if __name__ == "__main__":
    main()

