import csv
import sys
from collections import Counter
from itertools import permutations
from pathlib import Path

PHASES = (60, 75, 90, 105, 120)
EXTRA = tuple(angle for angle in PHASES if angle != 90)
THRESHOLD = 1.00000001


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def classify(row, name):
    lo, hi = [float(row[f"{name}_{end}"]) for end in ("lower", "upper")]
    assert 0 <= hi - lo <= 2.0001e-8 and (lo > THRESHOLD or hi <= THRESHOLD)
    status = "pass" if hi <= THRESHOLD else "exceeds"
    assert row[f"{name}_status"] == status
    return status == "pass"


def summarize(root, out):
    phases = root / "phase_validation"
    choices = read(root / "results/combinations/section_combinations.csv")
    accepted = {(int(row["CaseIndex"]), int(row["Mask"])): row
                for row in choices if row["Status"] == "pass"}
    rows = read(phases / "phase_designs.csv")
    index = {}
    assert len(accepted) == 152 and len(rows) == len(accepted) * len(PHASES)
    for row in rows:
        k = (int(row["Case"]), int(row["Mask"]))
        a = int(row["IncludedAngle_deg"])
        assert k in accepted and a in PHASES and (k, a) not in index
        assert abs(float(row["Mass_kg"]) - float(accepted[k]["Mass_kg"])) < 1e-6
        index[k, a] = row

    successes = {}
    outcomes = []
    for a in PHASES:
        passed = set()
        counter = Counter()
        for k in accepted:
            row = index[k, a]
            j, r = classify(row, "J"), classify(row, "R")
            counter[j, r] += 1
            assert row["JointStatus"] == ("pass" if j and r else "exceeds")
            if j and r:
                passed.add(k)
        successes[a] = passed
        outcomes.append(dict(Phase_deg=a, Assignments=len(accepted), PassBoth=len(passed),
                             GeometriesPassing=len({k[0] for k in passed}),
                             ExceedJOnly=counter[False, True], ExceedROnly=counter[True, False],
                             ExceedBoth=counter[False, False]))
    assert successes[90] == set(accepted)
    final = set.intersection(*successes.values())
    assert successes[120] - final == {(45, 0), (49, 0)}
    assert successes[60] & successes[120] == final and len(final) == 13

    orders = []
    for seq in permutations(EXTRA):
        live = set(accepted)
        counts = []
        for angle in seq:
            counts.append(len(live))
            live &= successes[angle]
        assert live == final
        orders.append(dict(**{f"Phase{j+1}_deg": a for j, a in enumerate(seq)},
                           **{f"Queries{j+1}": n for j, n in enumerate(counts)},
                           TotalQueries=sum(counts), Retained=len(live)))
    orders.sort(key=lambda x: x["TotalQueries"])
    bound = len(accepted) + min(len(successes[a]) for a in EXTRA) + (len(EXTRA)-2)*len(final)
    assert orders[0]["TotalQueries"] == bound
    write(out / "phase_orders.csv", orders)
    write(out / "phase_outcomes.csv", outcomes)

    parents = read(phases / "phase_envelopes.csv")
    extra = [row for row in parents if row["Case"] == "25" and row["Arm"] == "a10"]
    assert (25, 0) not in accepted and len(extra) == len(PHASES)
    for row in extra:
        a = int(row["IncludedAngle_deg"])
        assert classify(row, "J") and classify(row, "R") == (a != 90)
        index[(25, 0), a] = row
    for key, arm in [((25, 0), "a10"), ((54, 3), "a11")]:
        subset = [row for row in parents if int(row["Case"]) == key[0] and row["Arm"] == arm]
        assert len(subset) == len(PHASES)
        for row in subset:
            ref = index[key, int(row["IncludedAngle_deg"])]
            assert all(abs(float(row[f"{j}_lower"])-float(ref[f"{j}_lower"])) < 1e-8
                       for j in ("J", "R"))
    witnesses = read(out / "witness_components.csv")
    seen = set()
    for row in witnesses:
        k, a = (int(row["Case"]), int(row["Mask"])), int(row["Phase_deg"])
        name = row["Check"]
        ref = index[k, a]
        assert name in ("J", "R") and (k, a, name) not in seen
        seen.add((k, a, name))
        assert row["Member"] == ref[f"{name}_member"] and row["LoadRow"] == ref[f"{name}_row"]
        p, m, rho, amp, bend, value = [float(row[j]) for j in
            ("p", "m", "EulerRatio", "Amplification", "AmplifiedBending", "Interaction")]
        assert abs(amp - 1/(1-0.88*rho)) < 1e-10
        assert abs(bend - amp*m) < 1e-10 and abs(value - p - bend) < 1e-10
        assert abs(value - float(ref[f"{name}_lower"])) < 1e-8
    assert len(seen) == 2*len(index)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("Usage: python phase_diagnostics/phase_orders.py DATA_ROOT OUTPUT_DIRECTORY")
    summarize(Path(sys.argv[1]), Path(sys.argv[2]))
