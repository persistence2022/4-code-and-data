"""Compare catalogue returns under both common nine-check rules."""
from collections import defaultdict
from math import isclose, isinf
from assignments import arguments, catalog, read, write

LIMIT = 1.00000001
SPATIAL = "Stability"
END = "MemberEndStabilityEnvelope"


def status(lower, upper):
    assert lower <= upper
    if upper <= LIMIT:
        return "pass"
    if lower > LIMIT:
        return "violation"
    return "unresolved"


def summarize(root, folder):
    orig, vectors, index, assignments = catalog(root, folder)
    assert read(folder / "assignments.csv") == [{k: str(v) for k, v in r.items()} for r in assignments]
    env = {int(x["AssignmentID"]): x for x in read(folder / "envelopes.csv")}
    assert len(env) == len(assignments)
    for r in env.values():
        for kind, width in (("Spatial", 2e-8), ("Gradient", 5e-9), ("Unit", 5e-9)):
            lo, hi = float(r[kind+"Lower"]), float(r[kind+"Upper"])
            assert status(lo, hi) != "unresolved"
            if float(r["PeakEulerRatio"]) >= 1:
                assert isinf(lo) and isinf(hi)
            else:
                assert hi-lo <= width+1e-13
        assert float(r["GradientLower"]) <= float(r["UnitUpper"])
    source = defaultdict(dict)
    for r in read(root / "results/combinations/returned_decisions.csv"):
        source[int(r["CaseIndex"]), r["Arm"]][r["Constraint"]] = r
    # Reproduce the original unit-factor returns in three geometries.
    for c in (3, 6, 24):
        for arm in ("a01", "a10", "a11"):
            d = folder / "unit" / arm / f"c{c:02d}"
            u, = read(d / "return.csv")
            orig_row = orig[c, arm]
            assert u["SectionIDs"] == vectors[c, arm]
            assert u["Calls"] == orig_row["SearchCalls"]
            assert u["ActivePass"] == orig_row["ActiveFinalAccepted"]
            assert int(u["NinePass"]) == (orig_row["CommonNineStatus"] == "pass")
            assert abs(float(u["Mass_kg"])-float(orig_row["Mass_kg"])) < 1e-6
            for x in read(d / "common.csv"):
                old = source[c, arm][x["Constraint"]]
                assert x["Status"] == old["Status"]
                for col in ("Lower", "Upper"):
                    assert isclose(float(x[col]), float(old[col]), rel_tol=0, abs_tol=1e-8)
    returns, constraints = [], []
    for c, arm in sorted(orig):
        o = orig[c, arm]
        for factor in (("unit", "gradient") if arm[-1] == "1" else ("unit",)):
            i = index[c, arm, factor]
            assignment = assignments[i-1]
            z = env[i]
            if factor == "unit":
                raw = [{"Constraint": name, **{k: r["Final"+k] for k in ("Lower", "Upper", "Status")}}
                       for name, r in source[c, arm].items()]
                calls = int(o["SearchCalls"])
                active = int(o["ActiveFinalAccepted"])
                overall = int(o["CommonNineStatus"] == "pass")
                hits = ""
            else:
                d = folder / "gradient" / arm / f"c{c:02d}"
                r, = read(d / "return.csv")
                raw = read(d / "common.csv")
                calls, active, overall = (int(r[k]) for k in ("Calls", "ActivePass", "NinePass"))
                h = read(d / "history.csv")
                assert len(h) == calls and calls <= 49
                assert h[0]["SectionIDs"].replace(",", ";") == r["SeedIDs"]
                assert h[-1]["SectionIDs"].replace(",", ";") == r["SectionIDs"]
                assert h[-1]["Phase"] == "final-fresh" and all(not x["Error"] for x in h)
                assert all(x["DecisionResolved"] == "1" for x in h[:-1])
                assert len(list((d / "traces").glob("trace_*.mat"))) == calls
                unique = len({x["SectionIDs"] for x in h[:-1]})
                assert unique == len(list((d / "cache").glob("*.mat")))
                hits = calls - 1 - unique
                if c in (3, 6, 24):
                    unit, = read(folder / "unit" / arm / f"c{c:02d}" / "return.csv")
                    assert unit["SeedIDs"] == r["SeedIDs"]
            assert len(raw) == len({x["Constraint"] for x in raw}) == 9
            seven = 1
            for row in raw:
                name = row["Constraint"]
                a, b = float(row["Lower"]), float(row["Upper"])
                assert row["Status"] == status(a, b) and row["Status"] != "unresolved"
                if name in (SPATIAL, END):
                    label = "Spatial" if name == SPATIAL else factor.title()
                    l, u = float(z[label+"Lower"]), float(z[label+"Upper"])
                    assert l <= b+1e-10 and a <= u+1e-10, (c, arm, factor, name, l, u, a, b)
                    assert status(l, u) == row["Status"]
                else:
                    seven &= int(row["Status"] == "pass")
                constraints.append(dict(CaseIndex=c, Arm=arm, EndpointRule=factor, AssignmentID=i, **row))
            j, unit, grad = (int(float(z[k+"Upper"]) <= LIMIT) for k in ("Spatial", "Unit", "Gradient"))
            assert overall == seven*j*(unit if factor == "unit" else grad)
            assert active == seven*(j if arm[1] == "1" else 1)*((unit if factor == "unit" else grad) if arm[2] == "1" else 1)
            returns.append(dict(CaseIndex=c, Arm=arm, EndpointRule=factor, AssignmentID=i,
                                Mass_kg=assignment["Mass_kg"], CandidateCalls=calls-1, CandidateCacheHits=hits,
                                ActiveFinalCalls=1, CommonFinalCalls=1, ActivePass=active, OtherSevenPass=seven,
                                SpatialPass=j, UnitEndpointPass=unit, GradientEndpointPass=grad,
                                AllUnitPass=seven*j*unit, AllGradientPass=seven*j*grad))
    assert len(returns) == 288 and len(constraints) == 2592
    keys = {(r["CaseIndex"], r["Arm"], r["EndpointRule"]): r for r in returns}
    paired, totals = [], []
    for arm in ("a00", "a01", "a10", "a11"):
        cases = [c for c, a in sorted(orig) if a == arm]
        for c in cases:
            old = keys[c, arm, "unit"]
            new = keys[c, arm, "gradient" if arm[-1] == "1" else "unit"]
            spatial = keys[c, "a10", "unit"]
            paired.append(dict(CaseIndex=c, Arm=arm, UnitSearchID=old["AssignmentID"], GradientSearchID=new["AssignmentID"],
                               SameSections=int(old["AssignmentID"] == new["AssignmentID"]),
                               UnitSearchUnitCheck=old["AllUnitPass"], UnitSearchGradientCheck=old["AllGradientPass"],
                               GradientSearchUnitCheck=new["AllUnitPass"], GradientSearchGradientCheck=new["AllGradientPass"],
                               UnitSearchMass_kg=old["Mass_kg"], GradientSearchMass_kg=new["Mass_kg"],
                               MassChange_kg=float(new["Mass_kg"])-float(old["Mass_kg"]),
                               SameAsSpatial=int(new["AssignmentID"] == spatial["AssignmentID"]),
                               MassMinusSpatial_kg=float(new["Mass_kg"])-float(spatial["Mass_kg"])))
        subset = [r for r in paired if r["Arm"] == arm]
        totals.append(dict(Arm=arm, Geometries=len(cases), **{k: sum(x[k] for x in subset)
                           for k in ("UnitSearchUnitCheck", "UnitSearchGradientCheck", "GradientSearchUnitCheck",
                                     "GradientSearchGradientCheck", "SameSections", "SameAsSpatial")}))
    write(folder / "returns.csv", returns)
    write(folder / "constraints.csv", constraints)
    write(folder / "paired.csv", paired)
    write(folder / "totals.csv", totals)


if __name__ == "__main__":
    args = arguments()
    summarize(args.root, args.folder)
