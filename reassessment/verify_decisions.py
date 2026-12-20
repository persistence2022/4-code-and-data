import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARMS = ("a00", "a01", "a10", "a11")
NAMES = ("Strength", "Stability", "Slenderness", "DoverT", "TransitionDrift",
         "S1Fatigue", "RatedFrequency", "ElasticCombinedBeamGuard", "MemberEndStabilityEnvelope")
STABILITY_PAIR = {2, 9}
LEVELS = {"R1005": 1.005, "R1010": 1.010, "R1020": 1.020}


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as fp:
        yield from csv.DictReader(fp)


def decide(lo, hi, limit=1.00000001):
    if lo <= hi <= limit:
        return True
    if limit < lo <= hi:
        return False
    raise ValueError(f"Unresolved or reversed interval [{lo}, {hi}] at {limit}")


def run(root, out):
    supplied = root / "project/vendor/computation/data/derived"
    cohort = {int(r["CaseIndex"]): r for r in read(supplied / "cohort.csv") if r["Partition"] == "test"}
    assert len(cohort) == 48 and Counter(int(r["Slot"]) for r in cohort.values()) == {i: 6 for i in range(3, 11)}
    expected = {(i, a) for i in cohort for a in ARMS}
    checks, physical = defaultdict(dict), {}
    for r in read(root / "results/combinations/returned_decisions.csv"):
        i = int(r["CaseIndex"])
        if i not in cohort:
            continue
        key = i, r["Arm"]
        number = 1 + NAMES.index(r["Constraint"])
        assert number not in checks[key]
        assert physical.setdefault(key, r["PhysicalIndex"]) == r["PhysicalIndex"]
        lo, hi = float(r["FinalLower"]), float(r["FinalUpper"])
        ok = decide(lo, hi)
        assert r["FinalStatus"] == ("pass" if ok else "violation")
        checks[key][number] = (ok, lo, hi)
    assert set(checks) == expected and all(len(v) == 9 for v in checks.values())
    assert len(set(physical.values())) == 139
    failures = {k: {n for n, (ok, _, _) in v.items() if not ok} for k, v in checks.items()}
    reference = {(int(r["CaseIndex"]), r["Arm"]): r["CommonNineStatus"]
                 for r in read(supplied / "response_tables/S4/all_searches.csv") if r["Partition"] == "test"}
    assert reference.keys() == expected
    for key in expected:
        assert reference[key] == ("violation" if failures[key] else "pass")
    paired = {int(r["CaseIndex"]): r for r in read(root / "results/design/paired_a10_a11_all48.csv")}
    assert paired.keys() == cohort.keys()
    changes = Counter()
    gains = []
    details = []
    for i, case in sorted(cohort.items()):
        before, after = failures[i, "a10"], failures[i, "a11"]
        label = {(True, True): "retained_pass", (False, True): "gained_pass",
                 (True, False): "lost_pass", (False, False): "remaining_nonpass"}[not before, not after]
        assert paired[i]["Transition"] == label
        changes[label] += 1
        if label == "gained_pass":
            assert before == {9}
            gains.append(i)
        if label == "remaining_nonpass":
            assert 6 in before and 6 in after
        for arm in ARMS:
            key = i, arm
            bad = failures[key]
            _, lo, hi = checks[key][9]
            row = dict(CaseIndex=i, Template=int(case["Slot"])-2, Topology=case["TopologyLabel"],
                       Arm=arm, PhysicalIndex=physical[key], Failed=" ".join(f"g{n}" for n in sorted(bad)),
                       Nine=int(not bad), CommonSeven=int(bad <= STABILITY_PAIR),
                       StabilityPair=int(bad.isdisjoint(STABILITY_PAIR)))
            for n in range(1, 10):
                row[f"DropG{n}"] = int(bad <= {n})
            row.update(EndpointLower=lo, EndpointUpper=hi)
            if arm in ("a10", "a11"):
                row["Transition10to11"] = label
                for col, threshold in LEVELS.items():
                    row[col] = int(bad <= {9} and decide(lo, hi, threshold))
            details.append(row)
    assert changes == {"gained_pass": 10, "retained_pass": 32, "remaining_nonpass": 6}
    columns = ["Nine", "CommonSeven", "StabilityPair"] + [f"DropG{i}" for i in range(1, 10)]
    totals = {}
    for arm in ARMS:
        rows = [r for r in details if r["Arm"] == arm]
        metrics = columns + (list(LEVELS) if arm in ("a10", "a11") else [])
        totals[arm] = dict(CaseIndex="ALL", Arm=arm, **{c: sum(r[c] for r in rows) for c in metrics})
    assert [t["Nine"] for t in totals.values()] == [1, 19, 32, 42]
    assert all(t["CommonSeven"] == 42 for t in totals.values())
    assert totals["a10"]["DropG9"] == totals["a11"]["DropG9"] == 42
    assert totals["a01"]["DropG2"] == totals["a11"]["DropG2"] == 42
    assert [totals[a]["StabilityPair"] for a in ("a10", "a11")] == [34, 44]
    assert [totals["a10"][c] for c in LEVELS] == [37, 39, 42]
    assert [totals["a11"][c] for c in LEVELS] == [42, 42, 42]
    fields = list(details[0]) + ["Transition10to11", *LEVELS]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(totals.values())
        writer.writerows(details)
    lower = [checks[i, "a10"][9][1] for i in gains]
    print("Verified 1,728 final constraint decisions for 192 returns on 48 geometries.")
    print("a10 to a11 gains with only g9 failing under a10:", *gains)
    print(f"Endpoint lower bounds in these ten a10 returns: {min(lower):.8f} to {max(lower):.8f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are enabled.")
    parser = argparse.ArgumentParser(description='Reassess the four fixed returns in each evaluation geometry. Standard library only.')
    parser.add_argument("--root", type=Path, default=HERE.parent, help="Data and Code directory")
    parser.add_argument("--out", type=Path, default=HERE / "decisions.csv")
    args = parser.parse_args()
    run(args.root, args.out)
