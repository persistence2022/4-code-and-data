import argparse, csv, hashlib, json
from pathlib import Path
from analyze_design_benefit import read_csv, write_csv, sha
def prepare(project,output):
    output.mkdir(parents=True,exist_ok=True)
    source=project/'vendor'/'computation'
    rows=read_csv(source/'data'/'derived'/'response_tables'/'S4'/'design_identities.csv')
    design={(int(r['CaseIndex']),r['Arm']):r for r in rows}
    prepared=json.loads((source/'config'/'prepared_models.json').read_text(encoding='utf-8-sig'))
    settings=json.loads((source/'config'/'run_config.json').read_text(encoding='utf-8-sig'))
    files=list((source/'code').rglob('*.m'))+list((project/'vendor'/'interaction'/'code').rglob('*.m'))
    files += [source/'config'/'prepared_models.json',source/'config'/'run_config.json',source/settings['MarkovWorkbook'],source/settings['TubularWorkbook']]
    files += [source/'data'/'derived'/'response_tables'/'S4'/'design_identities.csv']
    inputs=[]
    for case in [6,24,25,26,30,34,36,44,54,60]:
        a,b=design[(case,'a10')],design[(case,'a11')]
        groupsa=a['OrderedGroupKey'].split(';');groupsb=b['OrderedGroupKey'].split(';')
        files += [source/next(r['InputPath'] for r in prepared if r['CaseName']==a['CaseName'])]
        changes=[i for i,(x,y) in enumerate(zip(groupsa,groupsb)) if x!=y]
        for group in [-1,0]+[i+1 for i in changes]:
            final=groupsa[:] if group==-1 else groupsb[:]
            if group>0:final[group-1]=groupsa[group-1]
            identity=a['CaseName']+'|'+';'.join(final)
            inputs.append({'CaseIndex':case,'CaseName':a['CaseName'],'RestoredGroup':group,
                'Intervention':'a10_baseline' if group==-1 else 'a11_baseline' if group==0 else f'restore_group_{group}',
                'OrderedGroupKey':';'.join(final),'PhysicalIdentitySHA256':hashlib.sha256(identity.encode()).hexdigest()})
    manifest=[{'path':str(p.relative_to(project)).replace('\\','/'),'sha256':sha(p)} for p in sorted(set(files))]
    protocol={'all_cases':[6,24,25,26,30,34,36,44,54,60],'baseline_states':20,'reversion_states':32,
        'intervention':'One changed group at a time, restored from a11 to a10, with all other groups held at a11.',
        'evaluator':'design_evaluate(model,sections,ids,cfg,design_protocol(),true)',
        'feasibility_threshold':1+1e-8,'absolute_bound_tolerance':1e-5,
        'uses_prescribed_protocol':True,'optimization_searches':0,
        'files':manifest,'script_sha256':sha(Path(__file__).with_name('verify_group_reversions.m'))}
    write_csv(output/'prespecified_counterfactual_inputs.csv',inputs)
    (output/'counterfactual_input_source_manifest.json').write_text(json.dumps(protocol,indent=2),encoding='utf-8')
    print(f'Fixed {len(inputs)} states and {len(manifest)} source/input files.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();prepare(a.project.resolve(),a.output.resolve())
