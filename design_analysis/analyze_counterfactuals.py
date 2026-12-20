from __future__ import annotations
import argparse, json, math
from collections import Counter, defaultdict
from pathlib import Path
from analyze_design_benefit import read_csv, write_csv, sha, compare_expected
def analyze(project, output, expected=None):
    folder=output/'counterfactual'
    source_manifest=json.loads((folder/'counterfactual_input_source_manifest.json').read_text())
    assert all(sha(project/x['path'])==x['sha256'] for x in source_manifest['files']), 'Input or source content changed.'
    execution=json.loads((folder/'counterfactual_execution.json').read_text(encoding='utf-8-sig'))
    assert execution['FreshBaselineSolves']==20 and execution['FreshGroupReversionSolves']==32
    assert execution['A10AllViolation'] and execution['A11AllPass']
    states=read_csv(folder/'counterfactual_states.csv')
    constraints=read_csv(folder/'counterfactual_constraints.csv')
    definitions=read_csv(folder/'prespecified_counterfactual_inputs.csv')
    assert len(states)==52 and len(constraints)==468 and len(definitions)==52
    key=lambda r:(int(r['CaseIndex']),r['Intervention'])
    S={key(r):r for r in states};D={key(r):r for r in definitions}
    assert set(S)==set(D)
    flags={key(r):r for r in read_csv(folder/'counterfactual_certificate_flags.csv')}
    assert set(flags)==set(S)
    pass_states=0
    for k,r in flags.items():
        assert r['FinalFreshEvaluation']=='1' and r['ManufacturingThicknessCovered']=='1'
        if S[k]['CommonStatus']=='pass':
            pass_states+=1
            assert all(r[name]=='1' for name in ['DirectionConverged','ElasticConverged','MemberEndConverged','Feasible'])
            assert all(float(r[name])<=1e-5+1e-12 for name in ['MaximumDirectionGap','ElasticGap','MemberEndGap'])
        else:
            assert r['Feasible']=='0'
    C=defaultdict(dict)
    for r in constraints:C[key(r)][r['Constraint']]=r
    old=defaultdict(dict)
    for r in read_csv(project/'results'/'structure'/'common9'/'fresh_nine_constraints.csv'):
        old[(int(r['CaseIndex']),r['Arm'])][r['Constraint']]=r
    groups=defaultdict(dict)
    for r in read_csv(output/'group_geometry_and_mass.csv'):
        groups[(int(r['CaseIndex']),r['Arm'])][int(r['GroupID'])]=r
    historical=read_csv(project/'vendor'/'computation'/'data'/'derived'/'response_tables'/'S4'/'design_identities.csv')
    original_identities={r['CaseName']+'|'+r['OrderedGroupKey'] for r in historical}
    max_error=0.;mass_errors=[];rows=[];case_rows=[];source_checks=[]
    for k,s in S.items():
        ci,intervention=k;restored=int(s['RestoredGroup'])
        base='a10' if restored==-1 else 'a11'
        group_rows=groups[(ci,base)]
        ids=[int(group_rows[g]['SectionID']) for g in sorted(group_rows)]
        expected_mass=sum(float(r['IndependentMass_kg']) for r in group_rows.values())
        if restored>0:
            ag,bg=groups[(ci,'a10')][restored],groups[(ci,'a11')][restored]
            ids[restored-1]=int(ag['SectionID'])
            expected_mass += float(ag['IndependentMass_kg'])-float(bg['IndependentMass_kg'])
        assert ids==[int(x) for x in s['OrderedSectionIDs'].split(';')]
        mass_errors.append(abs(expected_mass-float(s['Mass_kg'])))
        assert mass_errors[-1]<1e-7
        if restored<=0:
            for name,c in C[k].items():
                reference=old[(ci,base)][name]
                assert c['Status']==reference['Status']
                for bound in ['Lower','Upper']:
                    a,b=float(c[bound]),float(reference[bound]);delta=abs(a-b)
                    assert delta <= 1e-8+1e-10*abs(b)
                    max_error=max(max_error,delta)
            source_checks.append({'CaseIndex':ci,'Arm':base,'Status':s['CommonStatus'],'AllConstraintClassesMatch':True})
        else:
            violated=[name for name,c in C[k].items() if c['Status']=='violation']
            uncertain=[name for name,c in C[k].items() if c['Status']=='unresolved']
            baseline=S[(ci,'a11_baseline')]
            lower=C[k]['MemberEndStabilityEnvelope']['Lower']
            upper=C[k]['MemberEndStabilityEnvelope']['Upper']
            row={'CaseIndex':ci,'RestoredGroup':restored,'CommonStatus':s['CommonStatus'],
                'ViolatedConstraints':';'.join(violated),'UnresolvedConstraints':';'.join(uncertain),
                'IndependentMass_kg':expected_mass,'MassDifferenceFromA11_kg':expected_mass-float(baseline['Mass_kg']),
                'MassDifferenceFromA11_percent':100*(expected_mass/float(baseline['Mass_kg'])-1),
                'MaximumLower':float(s['MaximumLower']),'MaximumUpper':float(s['MaximumUpper']),
                'StabilityLower':float(C[k]['Stability']['Lower']),'StabilityUpper':float(C[k]['Stability']['Upper']),
                'MemberEndLower':float(lower),'MemberEndUpper':float(upper),
                'MemberEndStatus':C[k]['MemberEndStabilityEnvelope']['Status'],
                'PhysicalIdentity':D[k]['CaseName']+'|'+D[k]['OrderedGroupKey']}
            rows.append(row)
    for ci in sorted({r['CaseIndex'] for r in rows}):
        subset=[r for r in rows if r['CaseIndex']==ci]
        status=Counter(r['CommonStatus'] for r in subset)
        violations=Counter(c for r in subset for c in r['ViolatedConstraints'].split(';') if c)
        case_rows.append({'CaseIndex':ci,'ChangedGroupsTested':len(subset),
            'ReversionsCausingViolation':status['violation'],'ReversionsRemainingPass':status['pass'],
            'ReversionsUnresolved':status['unresolved'],
            'ReversionsViolatingMemberEnd':violations['MemberEndStabilityEnvelope'],
            'ReversionsViolatingSpatialStability':violations['Stability'],
            'ReversionsViolatingStrength':violations['Strength'],
            'ReversionsViolatingFatigue':violations['S1Fatigue'],
            'ReversionsViolatingElasticGuard':violations['ElasticCombinedBeamGuard'],
            'PassRestoredGroups':';'.join(str(r['RestoredGroup']) for r in subset if r['CommonStatus']=='pass'),
            'ViolationRestoredGroups':';'.join(str(r['RestoredGroup']) for r in subset if r['CommonStatus']=='violation')})
    physical={r['CaseName']+'|'+r['OrderedGroupKey'] for r in definitions}
    reversionphysical={r['PhysicalIdentity'] for r in rows}
    summary={'Status':'PASS','FreshFECalls':52,'FreshBaselineCalls':20,'FreshReversionCalls':32,
        'DistinctPhysicalStates':len(physical),'DistinctReversionStates':len(reversionphysical),
        'PhysicalStatesNotInOriginal174':len(physical-original_identities),
        'SourceInputFilesUnchanged':len(source_manifest['files']),
        'NativeMATCertificateFlagsChecked':len(flags),'FullyConvergedPassStates':pass_states,
        'MaximumBaselineBoundError':max_error,'MaximumIndependentMassError_kg':max(mass_errors),
        'ReversionOutcomes':dict(Counter(r['CommonStatus'] for r in rows)),
        'ViolationClasses':dict(Counter(c for r in rows for c in r['ViolatedConstraints'].split(';') if c)),
        'CasesWithAtLeastOneViolationReversion':sum(r['ReversionsCausingViolation']>0 for r in case_rows),
        'CasesWithAtLeastOnePassReversion':sum(r['ReversionsRemainingPass']>0 for r in case_rows),
        'Interpretation':'One-at-a-time group reversions at final a11 designs. Each intervention holds all remaining a11 assignments fixed.',
        'RuntimeInterpretation':'Recorded evaluator seconds describe the execution of the specified evaluations.',
        'ExpectedComparisons':[]}
    outputs={'group_reversion_effects.csv':rows,'group_reversion_case_summary.csv':case_rows,'baseline_comparison.csv':source_checks}
    for name,values in outputs.items():write_csv(output/name,values)
    if expected:summary['ExpectedComparisons']=compare_expected(output,expected,list(outputs))
    (output/'counterfactual_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--expected',type=Path)
    a=p.parse_args();analyze(a.project.resolve(),a.output.resolve(),a.expected.resolve() if a.expected else None)
