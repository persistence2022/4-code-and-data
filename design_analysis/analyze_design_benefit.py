from __future__ import annotations
import argparse, csv, hashlib, json, math, platform, statistics
from collections import Counter, defaultdict
from pathlib import Path
CONSTRAINTS = ['Strength', 'Stability', 'Slenderness', 'DoverT',
               'TransitionDrift', 'S1Fatigue', 'RatedFrequency',
               'ElasticCombinedBeamGuard', 'MemberEndStabilityEnvelope']
def read_csv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))
def write_csv(path, rows):
    assert rows
    with Path(path).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def stats(values):
    return {'count': len(values), 'min': min(values), 'median': statistics.median(values),
            'max': max(values), 'mean': statistics.mean(values)} if values else {'count': 0}
def compare_expected(output, expected, files):
    findings = []
    for name in files:
        actual, reference = read_csv(output/name), read_csv(expected/name)
        assert len(actual) == len(reference), name
        n_numbers = 0; max_abs_error = 0.
        for i, (a, b) in enumerate(zip(actual, reference)):
            assert list(a) == list(b), name
            for key in a:
                try: x, y = float(a[key]), float(b[key])
                except ValueError:
                    assert a[key] == b[key], (name, i, key, a[key], b[key])
                    continue
                n_numbers += 1
                if x == y: continue
                assert math.isfinite(x) and math.isfinite(y), (name, i, key)
                difference = abs(x-y); max_abs_error = max(max_abs_error, difference)
                assert difference <= 1e-9 + 1e-11*abs(y), (name, i, key, difference)
        findings.append({'file': name, 'rows': len(actual), 'numeric_cells': n_numbers,
                         'maximum_absolute_difference': max_abs_error, 'status': 'PASS'})
    return findings
def run(project, output, expected=None):
    output.mkdir(parents=True, exist_ok=True)
    computation = project/'vendor'/'computation'
    s4 = computation/'data'/'derived'/'response_tables'/'S4'
    common = project/'results'/'structure'/'common9'
    paths = {'searches': s4/'all_searches.csv', 'identities': s4/'design_identities.csv',
             'returns': common/'all_returned_comparisons.csv',
             'constraints': common/'fresh_nine_constraints.csv',
             'physical': common/'unique_physical_evaluations.csv',
             'cohort': computation/'data'/'derived'/'cohort.csv',
             'controls': project/'vendor'/'interaction'/'gain_trace'/'gain_control_members.csv',
             'envelopes': project/'vendor'/'interaction'/'gain_trace'/'gain_state_envelopes.csv',
             'registered_protocol': computation/'code'/'solver'/'structural_design'/'control_boundary'/'code'/'cb_protocol.m',
             'optimizer': computation/'code'/'solver'/'structural_design'/'control_boundary'/'code'/'cb_optimize.m'}
    raw = {key: read_csv(path) for key, path in paths.items() if path.suffix == '.csv'}
    key = lambda r: (int(r['CaseIndex']), r['Arm'])
    search = {key(r): r for r in raw['searches'] if r['Partition'] == 'test'}
    identities = {key(r): r for r in raw['identities'] if r['Partition'] == 'test'}
    returns = {key(r): r for r in raw['returns'] if key(r) in search}
    cohort = {int(r['CaseIndex']): r for r in raw['cohort'] if r['Partition'] == 'test'}
    groups = defaultdict(dict)
    for r in read_csv(output/'group_geometry_and_mass.csv'):
        groups[key(r)][int(r['GroupID'])] = r
    independent = {key(r): r for r in read_csv(output/'independent_design_mass.csv')}
    constraints = defaultdict(dict)
    for r in raw['constraints']:
        if key(r) in search: constraints[key(r)][r['Constraint']] = r
    cases = sorted(cohort)
    assert len(cases) == 48 and len(search) == len(identities) == len(returns) == len(independent) == 192
    assert all(set(c) == set(CONSTRAINTS) for c in constraints.values())
    role_keys = {(r['CaseName'], r['OrderedGroupKey']) for r in identities.values()}
    physical_ids = {int(r['PhysicalIndex']) for r in returns.values()}
    assert len(role_keys) == len(physical_ids)
    mass_errors = [abs(float(independent[k]['IndependentMass_kg'])-float(returns[k]['FreshMass_kg'])) for k in search]
    assert max(mass_errors) < 1e-7
    assert all(r['CommonStatusMatch'] == '1' and r['ConstraintClassesMatch'] == '1' and r['BoundsMatchTolerance'] == '1' for r in returns.values())
    pairs, changes, cpairs, control_pairs = [], [], [], []
    control = {(int(r['CaseIndex']), r['Arm'], r['ControlRole']): r for r in raw['controls']}
    envelope = {key(r): r for r in raw['envelopes']}
    contrasts = [('a10', 'a11'), ('a01', 'a11'), ('a00', 'a10'), ('a00', 'a01')]
    for case in cases:
        for before, after in contrasts:
            ka, kb = (case, before), (case, after)
            a, b = returns[ka], returns[kb]
            pa, pb = a['FreshStatus'] == 'pass', b['FreshStatus'] == 'pass'
            classification = 'retained_pass' if pa and pb else 'gained_pass' if not pa and pb else 'lost_pass' if pa and not pb else 'remaining_nonpass'
            changed = [g for g in groups[ka] if groups[ka][g]['SectionID'] != groups[kb][g]['SectionID']]
            delta_mass = float(independent[kb]['IndependentMass_kg'])-float(independent[ka]['IndependentMass_kg'])
            area_up = sum(float(groups[kb][g]['AnnularArea_mm2']) > float(groups[ka][g]['AnnularArea_mm2']) for g in changed)
            area_down = sum(float(groups[kb][g]['AnnularArea_mm2']) < float(groups[ka][g]['AnnularArea_mm2']) for g in changed)
            inertia_up = sum(float(groups[kb][g]['AnnularInertia_mm4']) > float(groups[ka][g]['AnnularInertia_mm4']) for g in changed)
            ca, cb = constraints[ka], constraints[kb]
            ga = max(CONSTRAINTS, key=lambda c: float(ca[c]['Upper']))
            gb = max(CONSTRAINTS, key=lambda c: float(cb[c]['Upper']))
            row = {'CaseIndex': case, 'CaseName': cohort[case]['CaseName'], 'TemplateSlot': int(cohort[case]['Slot']),
                   'Topology': int(cohort[case]['Topology']), 'TopologyLabel': cohort[case]['TopologyLabel'],
                   'Contrast': f'{after}-{before}', 'Transition': classification,
                   'BeforeStatus': a['FreshStatus'], 'AfterStatus': b['FreshStatus'],
                   'BeforePhysicalIndex': int(a['PhysicalIndex']), 'AfterPhysicalIndex': int(b['PhysicalIndex']),
                   'SamePhysicalDesign': identities[ka]['OrderedGroupKey'] == identities[kb]['OrderedGroupKey'],
                   'BeforeMass_kg': float(independent[ka]['IndependentMass_kg']), 'AfterMass_kg': float(independent[kb]['IndependentMass_kg']),
                   'MassDifference_kg': delta_mass, 'MassDifference_percent': 100*delta_mass/float(independent[ka]['IndependentMass_kg']),
                   'TotalGroups': len(groups[ka]), 'ChangedGroups': len(changed),
                   'AreaIncreasedGroups': area_up, 'AreaDecreasedGroups': area_down,
                   'InertiaIncreasedGroups': inertia_up, 'InertiaDecreasedGroups': len(changed)-inertia_up,
                   'BeforeLargestUpperConstraint': ga, 'AfterLargestUpperConstraint': gb,
                   'BeforeMaximumUpper': float(ca[ga]['Upper']), 'AfterMaximumUpper': float(cb[gb]['Upper']),
                   'BeforeViolatedConstraints': ';'.join(c for c in CONSTRAINTS if ca[c]['Status'] == 'violation'),
                   'AfterViolatedConstraints': ';'.join(c for c in CONSTRAINTS if cb[c]['Status'] == 'violation'),
                   'BeforeUnresolvedConstraints': ';'.join(c for c in CONSTRAINTS if ca[c]['Status'] == 'unresolved'),
                   'AfterUnresolvedConstraints': ';'.join(c for c in CONSTRAINTS if cb[c]['Status'] == 'unresolved'),
                   'BeforeHistoricalSearchCalls': int(search[ka]['SearchCalls']), 'AfterHistoricalSearchCalls': int(search[kb]['SearchCalls'])}
            pairs.append(row)
            if (before, after) != ('a10', 'a11'): continue
            for c in CONSTRAINTS:
                cpairs.append({'CaseIndex': case, 'CaseName': row['CaseName'], 'Transition': classification, 'Constraint': c,
                    'A10Lower': float(ca[c]['Lower']), 'A10Upper': float(ca[c]['Upper']), 'A10Status': ca[c]['Status'],
                    'A11Lower': float(cb[c]['Lower']), 'A11Upper': float(cb[c]['Upper']), 'A11Status': cb[c]['Status'],
                    'UpperDifference': float(cb[c]['Upper'])-float(ca[c]['Upper'])})
            for g in changed:
                ag, bg = groups[ka][g], groups[kb][g]
                changes.append({'CaseIndex': case, 'Transition': classification, 'GroupID': g,
                    'A10SectionID': int(ag['SectionID']), 'A11SectionID': int(bg['SectionID']),
                    'A10Diameter_mm': float(ag['Diameter_mm']), 'A10Thickness_mm': float(ag['Thickness_mm']),
                    'A11Diameter_mm': float(bg['Diameter_mm']), 'A11Thickness_mm': float(bg['Thickness_mm']),
                    'AreaDifference_percent': 100*(float(bg['AnnularArea_mm2'])/float(ag['AnnularArea_mm2'])-1),
                    'InertiaDifference_percent': 100*(float(bg['AnnularInertia_mm4'])/float(ag['AnnularInertia_mm4'])-1),
                    'GroupLength_m': float(ag['NodalLength_mm'])/1000,
                    'A10GroupMass_kg': float(ag['IndependentMass_kg']), 'A11GroupMass_kg': float(bg['IndependentMass_kg']),
                    'GroupMassDifference_kg': float(bg['IndependentMass_kg'])-float(ag['IndependentMass_kg'])})
            if classification == 'gained_pass':
                ea, eb = envelope[ka], envelope[kb]
                for role in ['J_control', 'R_control']:
                    ac, bc = control[(case, before, role)], control[(case, after, role)]
                    record = {'CaseIndex': case, 'ControlRole': role, 'MassDifference_percent': row['MassDifference_percent']}
                    for prefix, state, field in [('A10', ea, ac), ('A11', eb, bc)]:
                        for name in ['JLower','JUpper','RLower','RUpper']:
                            record[prefix+'State'+name] = float(state[name])
                        for name in ['ElementID','LoadCase','GroupID','SectionID','Diameter_mm','Thickness_mm',
                                     'JCriticalAngle_deg','JCriticalStation','RCriticalAngle_deg','CompressionEnd','MomentEnd',
                                     'MixingExcessLower','MixingExcessUpper','CurvatureEffectLower','CurvatureEffectUpper']:
                            record[prefix+name] = float(field[name])
                    record['ControllingElementChanged'] = ac['ElementID'] != bc['ElementID']
                    record['ControllingGroupChanged'] = ac['GroupID'] != bc['GroupID']
                    control_pairs.append(record)
    primary = [r for r in pairs if r['Contrast'] == 'a11-a10']
    assert Counter(r['Transition'] for r in primary) == {'retained_pass': 32, 'gained_pass': 10, 'remaining_nonpass': 6}
    summary = {'Scope': {'evaluation_geometries': 48, 'templates': 8, 'topologies': 6,
        'design_roles': 192, 'unique_physical_designs': len(role_keys),
        'independence_unit': 'Geometries grouped into eight templates by six topologies; role records are paired and nested.',
        'fresh_mass_reconstruction_roles': 192, 'fresh_FE_solves': 0, 'fresh_optimization_searches': 0,
        'common_nine_status_basis': 'Existing accepted fresh FE reconstruction; source hashes recorded.',
        'gain_controller_basis': 'Existing accepted finer-gap continuous reconstruction; source hashes recorded.'},
        'Verification': {'MaximumIndependentMassErrorAgainstFreshFE_kg': max(mass_errors),
                         'AllCommonConstraintClassesMatch': True, 'AllCommonStatusMatch': True},
        'Budget': {'maximum_candidate_evaluations': 48, 'maximum_repair_iterations': 25,
                   'maximum_polish_sweeps': 1, 'polish_candidates_per_group': 2,
                   'additional_fresh_active_final_evaluations': 1, 'additional_fresh_common_nine_evaluations': 1,
                   'ActualHistoricalSearchCallsIncludingActiveFinal': {a: stats([int(v['SearchCalls']) for k,v in search.items() if k[1] == a]) for a in ['a00','a01','a10','a11']},
                   'Interpretation': 'Identical deterministic protocol and maximum budget; actual call counts may differ by arm.'},
        'PassCounts': {a: sum(v['FreshStatus'] == 'pass' for k,v in returns.items() if k[1] == a) for a in ['a00','a01','a10','a11']},
        'Contrasts': {}, 'PrimarySubgroups': {}, 'Sources': {k:{'relative_path':str(p.relative_to(project)).replace('\\','/'),'sha256':sha(p)} for k,p in paths.items()}}
    subgroup_rows=[]
    for before,after in contrasts:
        name=f'{after}-{before}';selected=[r for r in pairs if r['Contrast']==name]
        summary['Contrasts'][name]={'Transitions':dict(Counter(r['Transition'] for r in selected)),
            'MassDifference_percent':stats([r['MassDifference_percent'] for r in selected]),
            'ChangedGroups':stats([r['ChangedGroups'] for r in selected])}
    for category in ['gained_pass','retained_pass','remaining_nonpass']:
        selected=[r for r in primary if r['Transition']==category]
        relevant_changes=[r for r in changes if r['Transition']==category]
        record={'Geometries':len(selected),'MassDifference_percent':stats([r['MassDifference_percent'] for r in selected]),
                'MassDifference_kg':stats([r['MassDifference_kg'] for r in selected]),
                'ChangedGroups':stats([r['ChangedGroups'] for r in selected]),
                'TotalChangedGroups':sum(r['ChangedGroups'] for r in selected),
                'AreaIncreasedGroups':sum(r['AreaIncreasedGroups'] for r in selected),
                'AreaDecreasedGroups':sum(r['AreaDecreasedGroups'] for r in selected),
                'SamePhysicalDesigns':sum(r['SamePhysicalDesign'] for r in selected),
                'MassIncreasedDesigns':sum(r['MassDifference_kg']>1e-7 for r in selected),
                'MassDecreasedDesigns':sum(r['MassDifference_kg'] < -1e-7 for r in selected),
                'MassUnchangedDesigns':sum(abs(r['MassDifference_kg'])<=1e-7 for r in selected),
                'AreaIncreaseButInertiaDecreaseGroups':sum(r['AreaDifference_percent']>0 and r['InertiaDifference_percent']<0 for r in relevant_changes),
                'AreaDecreaseButInertiaIncreaseGroups':sum(r['AreaDifference_percent']<0 and r['InertiaDifference_percent']>0 for r in relevant_changes),
                'BeforeViolatedConstraints':dict(Counter(c for r in selected for c in r['BeforeViolatedConstraints'].split(';') if c)),
                'AfterViolatedConstraints':dict(Counter(c for r in selected for c in r['AfterViolatedConstraints'].split(';') if c)),
                'Templates':sorted(set(r['TemplateSlot'] for r in selected)),
                'Topologies':sorted(set(r['TopologyLabel'] for r in selected))}
        summary['PrimarySubgroups'][category]=record
        subgroup_rows.append({'Transition':category, 'Geometries':record['Geometries'],
            'MassChangeMedian_percent':record['MassDifference_percent']['median'],
            'MassChangeMinimum_percent':record['MassDifference_percent']['min'],
            'MassChangeMaximum_percent':record['MassDifference_percent']['max'],
            'ChangedGroupsMedian':record['ChangedGroups']['median'], 'ChangedGroupsMinimum':record['ChangedGroups']['min'],
            'ChangedGroupsMaximum':record['ChangedGroups']['max'], 'TotalChangedGroups':record['TotalChangedGroups'],
            'AreaIncreasedGroups':record['AreaIncreasedGroups'],'AreaDecreasedGroups':record['AreaDecreasedGroups'],
            'SamePhysicalDesigns':record['SamePhysicalDesigns'],'MassIncreasedDesigns':record['MassIncreasedDesigns'],
            'MassDecreasedDesigns':record['MassDecreasedDesigns'],'MassUnchangedDesigns':record['MassUnchangedDesigns']})
    gain_r=[r for r in control_pairs if r['ControlRole']=='R_control']
    summary['GainMechanism']={'Cases':len(gain_r),
        'A10RLowerRange':stats([r['A10StateRLower'] for r in gain_r]),
        'A11RUpperRange':stats([r['A11StateRUpper'] for r in gain_r]),
        'A10DifferentCompressionMomentEnds':sum(r['A10CompressionEnd'] != r['A10MomentEnd'] for r in gain_r),
        'A10PositiveMixingExcessLower':sum(r['A10MixingExcessLower']>0 for r in gain_r),
        'RControllingElementChanged':sum(r['ControllingElementChanged'] for r in gain_r),
        'RControllingGroupChanged':sum(r['ControllingGroupChanged'] for r in gain_r)}
    files={'paired_all_contrasts.csv':pairs,'paired_a10_a11_all48.csv':primary,
           'paired_a10_a11_gain10.csv':[r for r in primary if r['Transition']=='gained_pass'],
           'paired_constraint_intervals_all48.csv':cpairs,'changed_groups_all48.csv':changes,
           'gain_controller_pairs.csv':control_pairs,'paired_subgroup_summary.csv':subgroup_rows}
    for name, rows in files.items(): write_csv(output/name,rows)
    (output/'design_benefit_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    verification={'Status':'PASS','Python':platform.python_version(),'Dependencies':'Python standard library only',
                  'ExpectedComparisons':compare_expected(output,expected,list(files)) if expected else [],
                  'OutputHashes':{name:sha(output/name) for name in files}}
    (output/'analysis_verification.json').write_text(json.dumps(verification,indent=2),encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ['PassCounts','PrimarySubgroups','GainMechanism']},indent=2))
if __name__=='__main__':
    parser=argparse.ArgumentParser(description="Compute design contrasts")
    parser.add_argument('--project',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--expected',type=Path)
    arguments=parser.parse_args();run(arguments.project.resolve(),arguments.output.resolve(),arguments.expected.resolve() if arguments.expected else None)
