"""Compare nominal and multi-phase stability on a fixed section inventory."""

import argparse
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIMIT = 1.00000001
PHASES = {
    "Nominal": (90,),
    "Three": (75, 90, 105),
    "Five": (60, 75, 90, 105, 120),
}
ENDPOINT = "MemberEndStabilityEnvelope"


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, names, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        table = csv.writer(handle)
        table.writerow(names.split())
        table.writerows(rows)


def inventory(root):
    """Join unique designs to all nine final nominal decisions."""
    by_design = {
        (int(row["CaseIndex"]), row["SectionIDs"]): row
        for row in read_csv(root / "extended_choices/inventory.csv")
    }
    records = {}
    arms = {}
    original, extension = set(), set()
    files = [
        ("results/combinations/section_combinations.csv",
         "results/combinations/paired_decisions.csv", "Mask", "FinalStatus"),
        ("extended_choices/assignments.csv",
         "extended_choices/bounds.csv", "Choice", "Status"),
    ]
    for extra, (assignments, bounds, label, flag) in enumerate(files):
        def key(row):
            return int(row["CaseIndex"]), int(row[label]), extra

        decisions = defaultdict(dict)
        for row in read_csv(root / bounds):
            status = decisions[key(row)]
            assert row["Constraint"] not in status
            assert row[flag] in {"pass", "violation"}
            status[row["Constraint"]] = row[flag]
        for row in read_csv(root / assignments):
            if extra and int(row["InPair"]):
                continue
            k = key(row)
            item = by_design[k[0], row["SectionIDs"]]
            assert k not in records and int(item["InPair"]) == 1 - extra
            assert abs(float(item["Mass_kg"]) - float(row["Mass_kg"])) < 1e-5
            records[k] = row
            arms[k] = item["MatchingArms"].split()
            checks = decisions[k]
            assert len(checks) == 9 and ENDPOINT in checks
            failed = {name for name, value in checks.items() if value != "pass"}
            assert (not failed) == bool(int(item["PassNine"])) == (row["Status"] == "pass")
            if not failed:
                original.add(k)
            elif failed == {ENDPOINT}:
                extension.add(k)
    assert len(records) == len(by_design) == 374
    assert len({(k[0], row["SectionIDs"]) for k, row in records.items()}) == len(records)
    assert len({k[0] for k in records}) == 48
    assert len(original) == 163 and len(extension) == 60
    assert sum(k[2] for k in original) == 11 and sum(k[2] for k in extension) == 1
    return records, arms, original, extension


def passes(row, lower, upper):
    lo, hi = float(row[lower]), float(row[upper])
    assert isfinite(lo) and isfinite(hi) and lo <= hi
    assert hi <= LIMIT or lo > LIMIT, f"Unresolved interval in {lower}, {upper}"
    return hi <= LIMIT


def phase_scores(root, inputs, records, original, extension):
    """Return (unit joint, weighted joint, sufficient for all axes, spatial)."""
    base, scores = {}, {}
    required = set()
    for extra, path in enumerate(("phase_validation/phase_designs.csv",
                                  "phase_diagnostics/extension/phase_designs.csv")):
        for row in read_csv(root / path):
            k = int(row["Case"]), int(row["Mask"]), extra
            q = k, int(row["IncludedAngle_deg"])
            assert q not in base and k in original
            assert abs(float(records[k]["Mass_kg"]) - float(row["Mass_kg"])) < 1e-5
            j = passes(row, "J_lower", "J_upper")
            r = passes(row, "R_lower", "R_upper")
            assert j == (row["J_status"] == "pass")
            assert r == (row["R_status"] == "pass")
            base[q] = row
            if j and not r:
                required.add(q)
            else:
                # J failure fixes both decisions. Unit acceptance bounds every axis choice.
                scores[q] = (j and r, j and r, j and r, j)

    def grid(designs):
        return {(k, phase) for k in designs for phase in PHASES["Five"]}

    assert base.keys() == grid(original) and len(required) == 47
    for path, expected in [("phase_transitions.csv", required),
                           ("nominal_extension.csv", grid(extension))]:
        seen = set()
        for row in read_csv(inputs / path):
            k = int(row["Case"]), int(row["Mask"]), int(row.get("Additional", 0))
            q = k, int(row["Phase"])
            assert q in expected and q not in seen
            seen.add(q)
            assert abs(float(records[k]["Mass_kg"]) - float(row["Mass"])) < 1e-5
            j = passes(row, "JL", "JU")
            r = passes(row, "RL", "RU")
            g = passes(row, "GL", "GU")
            assert float(row["GL"]) <= min(float(row["RU"]), float(row["AU"]))
            assert float(row["AL"]) <= float(row["AU"])
            assert 0 < float(row["Beta"]) <= 1
            if q in base:
                for symbol in ("J", "R"):
                    assert float(row[symbol + "L"]) <= float(base[q][symbol + "_upper"])
                    assert float(row[symbol + "U"]) >= float(base[q][symbol + "_lower"])
                assert j and not r
            elif q[1] == 90:
                assert j and not r
            sufficient = r or float(row["AU"]) <= LIMIT
            scores[q] = (j and r, j and g, j and sufficient, j)
        assert seen == expected
    assert scores.keys() == grid(original | extension)
    assert {k for k in original | extension if scores[k, 90][0]} == original
    assert all(scores[k, 90][1] for k in original | extension)
    assert all(result[1] == result[3] for result in scores.values())
    uncertain = {q for q, result in scores.items() if result[1] and not result[2]}
    assert uncertain == {((24, i, 0), 90) for i in (0, 1, 16, 17, 20, 21)}
    return scores


def direct_returns(root, records, arms, scores):
    """Check inclusion against the four original searches, before phase filtering."""
    fixed = read_csv(root / "endpoint_sensitivity/fixed_designs.csv")
    assert len(fixed) == 125
    for index, flag in [(0, "RPass"), (1, "GradientPass")]:
        eligible = {
            (int(row["Case"]), row["SectionIDs"]): row["Arms"].split()
            for row in fixed if int(row["JPass"]) and int(row[flag])
        }
        selected = {
            (k[0], row["SectionIDs"]): arms[k] for k, row in records.items()
            if arms[k] and (k, 90) in scores and scores[k, 90][index]
        }
        assert selected == eligible


def comparisons(records, arms, original, extension, scores):
    mass = {k: float(row["Mass_kg"]) for k, row in records.items()}
    pools = {
        "a11": lambda k: "a11" in arms[k],
        "Direct": lambda k: bool(arms[k]),
        "Paired": lambda k: not k[2],
        "Expanded": lambda k: True,
    }
    all_designs = original | extension
    rules = [
        ("Unit", 0, original),
        ("Weighted163", 1, original),
        ("Weighted223", 1, all_designs),
        ("PassForAllAxesBound223", 2, all_designs),
        ("Spatial223", 3, all_designs),
    ]
    summary = []
    for rule, index, designs in rules:
        for label, phases in PHASES.items():
            qualified = {k for k in designs if all(scores[k, t][index] for t in phases)}
            direct = {}
            for pool, select in pools.items():
                candidates = sorted(k for k in qualified if select(k))
                winners = {}
                for k in candidates:
                    if k[0] not in winners or mass[k] < mass[winners[k[0]]]:
                        winners[k[0]] = k
                if pool == "Direct":
                    direct = winners
                new, differences = [], {}
                if pool in {"Paired", "Expanded"}:
                    new = sorted(winners.keys() - direct.keys())
                    for case in sorted(winners.keys() & direct.keys()):
                        saving = mass[direct[case]] - mass[winners[case]]
                        if abs(saving) > 1e-4:
                            differences[case] = saving
                best = winners.get(34)
                summary.append([
                    rule, label, pool, len(candidates), len(winners),
                    sum(k[0] == 34 for k in candidates),
                    best[1] if best else "", round(mass[best] / 1000, 6) if best else "",
                    " ".join(map(str, new)),
                    " ".join(str(i) for i, gain in differences.items() if gain > 0),
                    round(sum(differences.values()), 4),
                ])
    return summary


def phase_counts(scores, original, extension):
    rows = []
    for label, designs in [("UnitEligible", original), ("Extension", extension),
                           ("All", original | extension)]:
        for phase in (*PHASES["Five"], "All"):
            group = [result for (k, t), result in scores.items()
                     if k in designs and phase in (t, "All")]
            failed_j = sum(not j for _, _, _, j in group)
            unit = sum(r for r, _, _, _ in group)
            gap = sum(j and not r for r, _, _, j in group)
            covered = sum(a and not r for r, _, a, _ in group)
            weighted = sum(g for _, g, _, _ in group)
            assert failed_j + unit + gap == len(group)
            rows.append([label, phase, len(group), failed_j, unit, gap,
                         covered, gap - covered, weighted, unit + covered])
    return rows


def axis_results(inputs, records, arms, scores):
    """Resolve each case left open by the sufficient bound at fixed axis rotations."""
    keys = {q for q, result in scores.items() if result[1] and not result[2]}
    rotations = {2.5 * i: {} for i in range(36)}
    for row in read_csv(inputs / "axis_projections.csv"):
        k = int(row["Case"]), int(row["Mask"]), 0
        q = k, int(row["Phase"])
        angle = float(row["AxisRotation_deg"])
        assert q in keys and q not in rotations[angle]
        status = passes(row, "Lower", "Upper")
        assert status == bool(int(row["GradientPass"]))
        rotations[angle][q] = status
    assert all(set(group) == keys for group in rotations.values())
    assert all(rotations[0.0].values())
    # A lower estimate exceeding the limit at one rotation refutes the claim
    # that all rotations would qualify. The other decisions already have uniform bounds.
    assert not any(rotations[5.0].values())
    designs = {k for k, _ in scores}
    pools = {
        "a11": lambda k: "a11" in arms[k],
        "Direct": lambda k: bool(arms[k]),
        "Paired": lambda k: not k[2],
        "Expanded": lambda k: True,
    }
    result = []
    for angle, decisions in rotations.items():
        for label, phases in PHASES.items():
            eligible = {k for k in designs if all(
                decisions.get((k, t), scores[k, t][2]) for t in phases
            )}
            for name, select in pools.items():
                candidates = {k for k in eligible if select(k)}
                case = {k for k in candidates if k[0] == 24}
                best = min(case, key=lambda k: (float(records[k]["Mass_kg"]), k),
                           default=None)
                result.append([angle, label, name, len(candidates),
                               len({k[0] for k in candidates}), len(case),
                               best[1] if best else "",
                               round(float(records[best]["Mass_kg"]) / 1000, 6) if best else ""])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=HERE.parent, help="Data and Code root")
    parser.add_argument("--inputs", type=Path, default=HERE, help="MATLAB output directory")
    parser.add_argument("--out", type=Path, required=True, help="New directory for CSV files")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run Python with assertions enabled.")
    if args.out.exists():
        parser.error("Choose a new output directory.")
    records, arms, original, extension = inventory(args.root)
    scores = phase_scores(args.root, args.inputs, records, original, extension)
    direct_returns(args.root, records, arms, scores)
    summary = comparisons(records, arms, original, extension, scores)
    counts = phase_counts(scores, original, extension)
    axis = axis_results(args.inputs, records, arms, scores)
    details = []
    for (k, phase), result in sorted(scores.items()):
        details.append([
            k[0], "additional" if k[2] else "paired", k[1], phase,
            int(k in original), *map(int, result), " ".join(arms[k]), float(records[k]["Mass_kg"]),
        ])
    args.out.mkdir(parents=True, exist_ok=False)
    write_csv(args.out / "decisions.csv",
              "Case Source ID Phase NominalUnitEligible UnitJoint WeightedJoint "
              "AllAxesSufficientPass SpatialPass Arms Mass_kg", details)
    write_csv(args.out / "summary.csv",
              "Rule Phases Pool QualifiedDesigns CoveredGeometries Case34PassCount "
              "Case34MinimumID Case34Minimum_t NewVsDirect LighterVsDirect "
              "NetSavingOnCommonCases_kg", summary)
    write_csv(args.out / "phase_counts.csv",
              "Population Phase Records SpatialFail UnitJointPass SpatialOnlyUnderUnit "
              "ResolvedByUpperBound AxisDependent WeightedJointPass AllAxesJointPass", counts)
    write_csv(args.out / "axis_comparison.csv",
              "AxisRotation_deg Phases Pool QualifiedDesigns CoveredGeometries "
              "Case24PassCount Case24MinimumID Case24Minimum_t", axis)


if __name__ == "__main__":
    main()
