"""Assemble the unique frame and section assignments for cross-evaluation."""
from pathlib import Path
import argparse
import csv


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(file, data):
    with file.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(data[0]))
        out.writeheader()
        out.writerows(data)


def catalog(root, folder):
    base = root / "project/vendor/computation/data/derived/response_tables/S4"
    orig = {(int(r["CaseIndex"]), r["Arm"]): r for r in read(base / "all_searches.csv")
            if r["Partition"] == "test"}
    groups = {}
    for r in read(root / "results/design/group_geometry_and_mass.csv"):
        table = groups.setdefault((int(r["CaseIndex"]), r["Arm"]), {})
        table[int(r["GroupID"])] = r["SectionID"]
    sections = {key: ";".join(t[g] for g in range(1, len(t)+1)) for key, t in groups.items()}
    assert len(orig) == 192
    rows, lookup = [], {}

    def assign(c, ids, mass, group=0):
        key = c, ids, group
        if key not in lookup:
            lookup[key] = len(rows)+1
            rows.append(dict(AssignmentID=len(rows)+1, CaseIndex=c, CaseName=orig[c, "a11"]["CaseName"],
                             SectionIDs=ids, Mass_kg=mass, GroupID=group))
        assert abs(float(rows[lookup[key]-1]["Mass_kg"])-float(mass)) < 1e-6
        return lookup[key]

    index = {}
    for key in sorted(orig):
        c, arm = key
        index[c, arm, "unit"] = assign(c, sections[key], orig[key]["Mass_kg"])
    assert len(rows) == 139
    for key in sorted(orig):
        c, arm = key
        if arm[-1] == "0":
            index[c, arm, "gradient"] = index[c, arm, "unit"]
            continue
        d = folder / "gradient" / arm / f"c{c:02d}"
        r, = read(d / "return.csv")
        assert (int(r["CaseIndex"]), r["Arm"], r["Rule"]) == (c, arm, "gradient")
        index[c, arm, "gradient"] = assign(c, r["SectionIDs"], r["Mass_kg"])
    # The first transition in geometry 24 separates the spatial and combined routes.
    first = read(folder / "gradient/a11/c24/history.csv")[0]
    assign(24, first["SectionIDs"].replace(",", ";"), first["Mass_kg"], 4)
    return orig, sections, index, rows


def arguments():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path, help="Data and Code directory")
    p.add_argument("folder", type=Path, help="Directory containing the new searches")
    return p.parse_args()


if __name__ == "__main__":
    a = arguments()
    *_, assignments = catalog(a.root, a.folder)
    write(a.folder / "assignments.csv", assignments)
