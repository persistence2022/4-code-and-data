import argparse
import csv
import statistics
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
LIMIT = 1.00000001
SCENARIOS = {"S345": 345.0, "S355": 355.0, "NoMean": None}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        rows = list(csv.DictReader(fp))
    out = {(int(x["CaseIndex"]), int(x["Mask"])): x for x in rows}
    assert len(out) == len(rows) == 340
    return out


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as fp:
        wr = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def load_counts(book):
    arrays = []
    with zipfile.ZipFile(book) as z:
        text = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        for j, component in enumerate(("My", "Mz"), 1):
            data = ET.fromstring(z.read(f"xl/worksheets/sheet{j}.xml")).find("{*}sheetData")
            header = text[int(data[0][0].find("{*}v").text)]
            assert "Tower " + component in header and "Cycle range" in header
            assert "Cycle mean" in text[int(data[1][0].find("{*}v").text)]
            cells = np.asarray([[float(c.find("{*}v").text) for c in row] for row in data[1:]])
            assert cells.shape == (129, 129) and np.isfinite(cells).all()
            counts = cells[1:, 1:]
            assert np.min(counts) >= 0 and np.min(cells[0, 1:]) >= 0
            r, c = np.where(counts > 0)
            arrays.append((counts[r, c], abs(cells[1+r, 0]) * 1e6, cells[0, 1+c] * 1e6))
    assert [len(a[0]) for a in arrays] == [1437, 2570]
    return arrays


def damage(grid, k, wall, leg, parameter):
    freq, mean, width = grid
    denominator = 1.0 if parameter is None else 1.0 - mean * k / parameter
    assert np.min(denominator) > 0
    s = 1.10 * 1.15 * max(1.0, (wall / 25.0)**0.25) * k * width / denominator
    knee, a, b = (41.52, 11.855, 15.091) if leg else (26.32, 11.261, 14.101)
    return float(np.sum(freq * np.where(s < knee, s**5 / 10**b, s**3 / 10**a)))


def run(root, out):
    data = root / "results/combinations"
    original = read(data / "cycle_damage.csv")
    archive = read(data / "fatigue_resolution.csv")
    combos = read(data / "section_combinations.csv")
    assert original.keys() == archive.keys() == combos.keys()
    book = root / "project/vendor/computation/data/raw/workbooks/Markov矩阵.xlsx"
    my, mz = load_counts(book)
    results, errors = [], []
    for key, r in sorted(archive.items()):
        ref = original[key]
        assert r["MemberHi"] == r["MemberLo"] == ref["Member"]
        assert r["GroupHi"] == r["GroupLo"] == ref["Group"]
        row = dict(CaseIndex=key[0], Mask=key[1], Member=r["MemberLo"], Group=r["GroupLo"],
                   CriticalAngle_deg=r["CriticalAngle_deg"])
        wall = float(ref["Thickness_mm"])
        leg = r["ClassLo"] == "1"
        for name, p in SCENARIOS.items():
            y = damage(my, float(r["MyTransferLo_MPa_per_Nmm"]), wall, leg, p)
            z = damage(mz, float(r["MzTransfer_MPa_per_Nmm"]), wall, leg, p)
            row[name+"_My"], row[name+"_Mz"], row[name] = y, z, y+z
        errors.append(abs(row["S345"] - float(ref["Sum"])))
        assert (row["S345"] <= LIMIT) == (ref["Class"] == "pass")
        assert float(r["FatigueLo"])-1e-10 <= row["S345"] <= float(r["FatigueHi"])+1e-10
        assert abs(row["S345_My"] - float(ref["RotatingDamage"])) < 1e-10
        assert abs(row["S345_Mz"] - float(ref["TorsionalDamage"])) < 1e-10
        results.append(row)
    assert max(errors) < 1e-10
    summary, paired = [], []
    focus = {r["Mask"]: r for r in results if r["CaseIndex"] == 34}
    for name in SCENARIOS:
        down = [r for r in results if r["S345"] > LIMIT >= r[name]]
        up = [r for r in results if r["S345"] <= LIMIT < r[name]]
        changes = [r[name] - r["S345"] for r in results]
        summary.append(dict(Scenario=name, Records=len(results),
                            AboveThreshold=sum(r[name] > LIMIT for r in results),
                            CrossDown=len(down), CrossUp=len(up),
                            CasesWithDown=len({r["CaseIndex"] for r in down}),
                            Case34Down=sum(r["CaseIndex"] == 34 for r in down),
                            WithinOnePercent=sum(abs(r[name]-1) <= .01 for r in results),
                            MinimumDelta=min(changes), MedianDelta=statistics.median(changes),
                            MaximumDelta=max(changes)))
        for before, after, g8 in [(31, 63, "a10"), (95, 127, "a11")]:
            for m in (before, after):
                assert combos[34, m]["ChangedGroupOrder"] == "2;3;4;5;6;7;8"
                assert (m & 31) == 31
            assert before ^ after == 32
            a, b = focus[before], focus[after]
            paired.append(dict(Scenario=name, Group8=g8, MaskA=before, MaskB=after,
                               MemberA=a["Member"], MemberB=b["Member"],
                               DamageA=a[name], DamageB=b[name], Delta=b[name]-a[name],
                               DeltaMy=b[name+"_My"]-a[name+"_My"],
                               DeltaMz=b[name+"_Mz"]-a[name+"_Mz"]))
    assert summary[0]["AboveThreshold"] == 75
    out.mkdir(parents=True, exist_ok=True)
    write(out / "members.csv", results)
    write(out / "sensitivity.csv", summary)
    write(out / "case34.csv", paired)
    print("Nonzero cells: My 1437, Mz 2570. Frozen records:", len(results))
    print("Maximum absolute difference from archived S345 sum:", max(errors))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled.")
    cli = argparse.ArgumentParser(description='Recompute fatigue damage at the archived controlling member of each assignment.')
    cli.add_argument("--root", type=Path, default=HERE.parent)
    cli.add_argument("--out", type=Path, default=HERE / "results")
    args = cli.parse_args()
    run(args.root, args.out)
