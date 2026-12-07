"""Verify scientific fields independently against literal original reports and the authors' releases."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
from original_runs import CASES, RELEASES
from original_table5 import published_population_counts

LOGS = {'d':'qpDstat1.log','f3':'qp3Pop.log','adm':'qpAdm.log','wave':'qpWave.log','graph':'gr1x:log'}
NUMBER = r'[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?'


def extract(path, case):
    lines = [s.strip() for s in path.read_text(encoding='latin1').splitlines()]
    if case in ('d','f4','f3'):
        return {'results':[s.split()[1:] for s in lines if s.startswith('result:')]}
    if case in ('adm','wave'):
        # Digits in "f4rank" belong to the name of the test.
        out = {'results':[re.findall(NUMBER,s.removeprefix('f4rank:')) for s in lines if s.startswith('f4rank:')]}
        if case=='adm':
            for prefix in ('best coefficients:', 'std. errors:', 'Jackknife mean:'):
                out[prefix] = [s.removeprefix(prefix).split() for s in lines if s.startswith(prefix)][0]
        return out
    scores = [s for s in lines if s.startswith(('final score:', 'score:'))]
    score = re.findall(NUMBER, scores[-1])
    return {'results':[score[:3]],'mix':[s.split() for s in lines if s.startswith('mix:')],
            'f2':[s.split() for s in lines if ' f2: ' in s]}


def tsv(path):
    with path.open(newline='') as stream:
        reader=csv.reader(stream, delimiter='\t')
        header=next(reader)
        return header, list(reader)


def historical(case, fresh, source):
    if case not in LOGS:
        return {'matching_archived_run':False}
    old=extract(source/'examples'/LOGS[case],case)
    if case in ('d','f3'):
        names=4 if case=='d' else 3
        cols=['D','Z','pattern1_count','pattern2_count','SNPs'] if case=='d' else ['f3','standard_error','Z','SNPs']
        if [v[:names] for v in old['results']] != [v[:names] for v in fresh['results']]:
            raise ValueError('Archived source population identities differ')
        stats={}
        for i,label in enumerate(cols,names):
            diffs=[float(v[i])-float(u[i]) for u,v in zip(old['results'],fresh['results'])]
            stats[label]={'same':sum(d==0 for d in diffs),'max_abs_difference':max(map(abs,diffs))}
        return {'matching_archived_run':True,'archived_rows':len(old['results']),'fields':stats}
    if case in ('adm','wave'):
        if len(old['results'])!=len(fresh['results']): raise ValueError('Different number of ranks')
        rows=[{'rank':int(v[0]),'archived_chisq':float(u[2]),'direct_chisq':float(v[2]),
               'archived_p':float(u[3]),'direct_p':float(v[3])} for u,v in zip(old['results'],fresh['results'])]
        r={'matching_archived_run':True,'archived_rows':len(rows),'ranks':rows}
        if case=='adm':
            for k in ('best coefficients:', 'std. errors:'):
                r[k.rstrip(':')]={'archived':list(map(float,old[k])),'direct':list(map(float,fresh[k]))}
        return r
    return {'matching_archived_run':True,'archived_graph_score':float(old['results'][0][0]),
            'direct_graph_score':float(fresh['results'][0][0]),
            'archived_admixture_weights':list(map(float,old['mix'][0][-2:])),
            'direct_admixture_weights':list(map(float,fresh['mix'][0][-2:])),
            'f2_rows':len(fresh['f2'])}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('source','data','direct','packaged','paper-direct','paper-packaged','out','jar','runtime'):
        p.add_argument('--'+k,type=Path,required=True)
    args=p.parse_args()
    for folder in (args.direct,args.packaged):
        jobs=json.loads((folder/'runs.json').read_bytes())
        assert len(jobs)==len(CASES)*len(RELEASES) and all(v['exit_code']==0 for v in jobs)
    jarhash=hashlib.file_digest(args.jar.open('rb'),'sha256').hexdigest()
    cases={}
    binaries={}
    for rel in RELEASES:
        for case,(exe,_,_,_) in CASES.items():
            direct=args.direct/rel/case
            package=args.packaged/rel/case/'package'
            raw=extract(direct/'report.txt',case)
            rep=extract(package/'report.txt',case)
            if raw!=rep: raise ValueError(f'{rel}/{case}: original and re-executed scientific report fields differ')
            header, rows=tsv(package/'results.tsv')
            if not rows or rows!=raw['results']: raise ValueError(f'{rel}/{case}: normalized output differs')
            native=(args.runtime/rel/'bin'/exe)
            binaries.setdefault(rel,{})[exe]=hashlib.file_digest(native.open('rb'),'sha256').hexdigest()
            match={'case':case,'program':exe,'normalized_header':header,'normalized_rows':len(rows),
                   'normalized_fields':sum(map(len,rows)),'all_scientific_rows_equal':True,
                   'source_report':historical(case,raw,args.source)}
            if case=='adm':
                people=[x.strip() for x in (args.source/'examples'/'left1').read_text().splitlines() if x.strip()]
                _, tab=tsv(package/'coefficients.tsv')
                assert tab==[[people[0],nm,c,se] for nm,c,se in zip(people[1:],raw['best coefficients:'],raw['std. errors:'])]
                match['coefficient_and_uncertainty_rows_exact']=len(tab)
            if case=='graph':
                assert (direct/'graph.txt').read_bytes()==(package/'graph.txt').read_bytes()
                # Only the original input pathname used in the DOT top caption may change.
                def graph_text(p):
                    return re.sub(r'(?m)^label = "[^"\n]*? ::', 'label = "INPUT ::',p.read_text())
                assert graph_text(direct/'graph.dot')==graph_text(package/'graph.dot')
                match.update(fitted_graph_file_byte_identical=True,dot_equal_after_caption_path_normalization=True,
                             f2_rows_exact=len(raw['f2']),mixture_rows_exact=len(raw['mix']))
            cases.setdefault(rel,{})[case]=match
    paper=json.loads((args.paper_direct/'paper.json').read_bytes())
    assert paper==json.loads((args.paper_packaged/'paper.json').read_bytes())
    for panel,sts in [('panel2','Han'),('panel4','San')]:
        table=extract(args.paper_direct/panel/'report.txt','f3')['results']
        assert table==tsv(args.paper_packaged/panel/'package'/'results.tsv')[1] and len(table)==29
        del paper[sts]['pairs']
        paper[sts]['direct_vs_package_29_complete_triplet_rows_exact']=True
    # Published Table 3 uses the Illumina platform. Read the four retained population pairs in display order.
    recorded=[(-0.0255,-76.109),(-0.0254,-77.185),(-0.0216,-68.232),(-0.0217,-68.486)]
    report=extract(args.direct/'7.0.1'/'f3'/'report.txt','f3')['results']
    p3=[{'sources_target':v[:3],'published_f3':u[0],'published_z':u[1],'example_f3':float(v[3]),'example_z':float(v[5])}
        for u,v in zip(recorded, report[:4])]
    result={'status':'PASS','jar_sha256':jarhash,'releases':list(RELEASES),'case_count':len(CASES)*len(RELEASES),
            'binary_sha256':binaries,'cases':cases,'patterson_2012_table5':paper,'patterson_2012_table3':p3,
            'examples':{k:{'snp_file_rows':len((args.data/(k+'.snp')).read_bytes().splitlines()),
                           'ind_file_rows':len((args.data/(k+'.ind')).read_bytes().splitlines())}
                        for k in ('allmap','qpdata','sim1','panel2','panel4')},
            'patterson_supplement_table8':published_population_counts(args.data),
            'scope':'Source-exact CLI replay of public data. Historical example and paper differences are retained.'}
    with args.out.open('x') as out: json.dump(result,out,indent=2);out.write('\n')


if __name__=='__main__':
    main()
