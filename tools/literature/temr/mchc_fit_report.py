"""Compare nine measured Pan-UKB MCHC/hypertension TEMR panels to original-package and paper-equation R fits."""
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import NormalDist

TARGETS=('EAS','AFR','AMR')
MODES=('paper','package-0.1.0')
PANELS=[(f'fit-{p}-{w}',p,w,False) for p in TARGETS for w in (10000,250)]+[(f'polymorphic-{p}',p,10000,True) for p in TARGETS]
CRITICAL=NormalDist().inv_cdf(.975)
ORIGINAL_JAR='3f48b157e392fb11f722959b83aab3ab1ed2059236d9f93e970ee4d445fee523'


def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def records(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))


def targets(p):
    data=records(p);by={x['population']:x for x in data}
    if len(data)!=3 or set(by)!=set(TARGETS):raise ValueError(f'Expected three distinct fitted targets in {p}')
    return by


def num(value):
    if value is None or value in ('NA','NaN',''):return None
    v=float(value)
    if not math.isfinite(v):raise ValueError(f'Unexpected nonfinite fit scalar {value}')
    return v


def diff(a,b):return a-b if a is not None and b is not None else None


def prepare_panel(stage,panel,target,window,poly,control):
    base=stage/panel
    c=json.loads((base/'comparison.json').read_bytes());path=base/'harmonized.tsv'
    if sha(path)!=c['harmonized_sha256']:raise ValueError('Changed harmonized inputs '+panel)
    ids=defaultdict(set)
    for row in records(path):
        pop=row['population'];v=row['snp']
        if v in ids[pop]:raise ValueError('Duplicate harmonized variant for '+pop)
        ids[pop].add(v)
    if set(ids)!=set(TARGETS)|{'EUR'} or len(ids['EUR'])!=c['usable'] or any(i!=ids['EUR'] for i in ids.values()):
        raise ValueError('Cohort harmonization mismatch in '+panel)
    expected=control['reference_polymorphic'] if poly else control['native_leads']
    if c['selected']!=expected or c['usable']+sum(c['exclusions'].values())!=expected:raise ValueError('Inconsistent selection count')
    ref=base/'paper-reference.tsv';original=base/'original'/'temr.tsv'
    runtime={r['component']:r['version'] for r in records(base/'original/runtime.tsv')}
    if runtime.get('TEMR')!='0.1.0':raise ValueError('Unexpected source package version')
    metadata={'original_R_runtime':runtime,'ld_population':target,'window_kb':window,'exclude_monomorphic_founder_variants':poly,'selected':expected,
        'usable':c['usable'],'exclusions':c['exclusions'],'harmonized_sha256':c['harmonized_sha256'],
        'original_temr_tsv_sha256':sha(original),'paper_reference_tsv_sha256':sha(ref)}
    return metadata,targets(original),targets(ref)


def native_rows(folder,expected_hash):
    status=json.loads((folder/'analysis-status.json').read_bytes())
    if status['exit_code']!=0:raise ValueError('Unsuccessful native operation in '+str(folder))
    manifest=(folder/'manifest.yaml').read_text()
    h=re.search(r'(?m)^instruments_sha256:[ \t]+([a-f0-9]{64})[ \t]*$',manifest)
    if not h or h[1]!=expected_hash:raise ValueError('Native run consumed a different panel: '+str(folder))
    return targets(folder/'temr.tsv')


def compare_row(phase,panel,metadata,target,mode,current,reference):
    paper=mode=='paper'
    beta=num(current['beta']);se=num(current['se']);p=num(current['p_value']);logp=num(current['log_p'])
    stat=num(current['lr_chisq'] if paper else current['signed_package_stat'])
    rb=num(reference['beta']);rp=num(reference['p_value']);rs=num(reference.get('se'))
    rstat=num(reference['lr_chisq' if paper else 'stat'])
    row={'phase':phase,'panel':panel,'LD_population':metadata['ld_population'],'window_kb':metadata['window_kb'],
        'reference_polymorphic_only':metadata['exclude_monomorphic_founder_variants'],'selected':metadata['selected'],
        'usable':metadata['usable'],'estimate_population':target,'own_LD_population':target==metadata['ld_population'],'convention':mode,
        'status':current['status'],'beta':beta,'se':se,'wald95_low':None if beta is None else beta-CRITICAL*se,
        'wald95_high':None if beta is None else beta+CRITICAL*se,'LR_chisq':num(current['lr_chisq']),'P':p,'log_P':logp,
        'beta_zero_test_nominal_0.05':None if p is None else ('reject' if p<.05 else 'not_rejected'),
        'signed_package_stat':num(current['signed_package_stat']),'reference_beta':rb,'reference_se':rs,
        'reference_statistic':rstat,'reference_P':rp,'reference_log_P':num(reference.get('log_p')),
        'native_minus_reference_beta':diff(beta,rb),'native_minus_reference_se':diff(se,rs),
        'native_minus_reference_statistic':diff(stat,rstat),'native_minus_reference_P':diff(p,rp),
        'native_minus_reference_log_P':diff(logp,num(reference.get('log_p'))),
        'paper_ref_auxiliary_min_eigen':num(reference.get('auxiliary_min_eigen')),
        'paper_ref_largest_auxiliary_SD_ratio':num(reference.get('largest_auxiliary_sd_ratio'))}
    if current['status']=='OK' and (beta is None or se is None or se<=0 or p is None or not 0<=p<=1):raise ValueError('Invalid reportable row')
    return row

def summary(rows):
    good=[r for r in rows if r['status']=='OK']
    result={'rows':len(rows),'reported':len(good),'unreportable':len(rows)-len(good),
        'nominal_rejects_beta_zero':sum(r['P']<.05 for r in good),
        'nominal_does_not_reject_beta_zero':sum(r['P']>=.05 for r in good),
        'own_LD_population_nominal_rejects':sum(r['P']<.05 and r['own_LD_population'] for r in good),
        'failures':[{'panel':r['panel'],'target':r['estimate_population'],'status':r['status'],
                     'reference_beta':r['reference_beta'],'reference_se':r['reference_se'],'reference_P':r['reference_P'],
                     'reference_min_auxiliary_eigen':r['paper_ref_auxiliary_min_eigen'],
                     'reference_largest_sd_ratio':r['paper_ref_largest_auxiliary_SD_ratio']} for r in rows if r['status']!='OK']}
    for field in ('beta','se','statistic','P','log_P'):
        k='native_minus_reference_'+field;vals=[abs(r[k]) for r in good if r[k] is not None]
        result['max_absolute_delta_'+field]=max(vals,default=None)
    return result


def paper_record():
    return {'paper':'P177','doi':'10.1016/j.ajhg.2024.11.006','workbook_sha256':'917a89ef62319481de2c9f5c149555deb2a5fb84cebd48ae5fc9c5d917fd4e69',
        'workbook':'https://pmc-oa-opendata.s3.amazonaws.com/PMC11739928.1/mmc2.xlsx',
        'exposure':'Mean corpuscular hemoglobin concentration','outcome':'Hypertension',
        'S9_physical_row':68,'reported_n_SNP':4,
        'S9_rho':{'EUR-EAS':.825490982,'EUR-AFR':.634552474,'EUR-Hispanic/Latino':.07260428,'EAS-AFR':.097281476,'EAS-Hispanic/Latino':-.446336142,'AFR-Hispanic/Latino':.653293109},
        'targets':{'EAS':{'sheet':'S11','row':None,'beta':None,'P':None},'AFR':{'sheet':'S12','row':72,'beta':1.58648931,'P':.228290567},
                   'Hispanic/Latino':{'sheet':'S13','row':None,'beta':None,'P':None}},
        'scope':'The reported four instruments and their aligned per-population associations are unavailable. Pan-UKB uses independently selected instruments and includes AMR as its own population label.'}


def generate(stage,out,final,final_jar):
    f=json.loads((stage/'founder-qc/comparison.json').read_bytes());controls={(r['target'],r['window_kb']):r for r in f['controls']}
    if len(controls)!=6 or not all(c['plink19_exact_set'] and c['rank_order_equal'] for c in controls.values()):raise ValueError('Missing founder selection checks')
    phases={'pre_correction':stage};jars={'pre_correction':ORIGINAL_JAR}
    if any(c['jar_sha256']!=ORIGINAL_JAR for c in controls.values()):raise ValueError('Unexpected original panel-selection JAR')
    if final is not None:
        if final_jar is None:raise ValueError('Supply --corrected-jar for final comparisons')
        phases['corrected']=final;jars['corrected']=sha(final_jar)
    all_rows=[];meta={};outputs={}
    for panel,target,window,poly in PANELS:
        metadata,original,reference=prepare_panel(stage,panel,target,window,poly,controls[(target,window)])
        meta[panel]=metadata
        for phase,root in phases.items():
            outputs.setdefault(phase,{})[panel]={}
            for mode in MODES:
                fit=root/panel/mode;current=native_rows(fit,metadata['harmonized_sha256'])
                outputs[phase][panel][mode]=sha(fit/'temr.tsv')
                conditional=defaultdict(dict)
                for v in records(fit/'conditional.tsv'):
                    group=conditional[v['population']]
                    if v['snp'] in group:raise ValueError('Duplicate conditional SNP '+v['snp'])
                    group[v['snp']]=int(v['auxiliary_rank'])
                for pop in TARGETS:
                    row=compare_row(phase,panel,metadata,pop,mode,current[pop],(reference if mode=='paper' else original)[pop])
                    ranks=list(conditional[pop].values())
                    if row['status']=='OK' and len(ranks)!=metadata['usable']:raise ValueError('Incomplete conditional result')
                    row['conditional_SNP_rows']=len(ranks)
                    row['auxiliary_rank_below_three']=sum(v<3 for v in ranks)
                    row['reference_beta_zero_test_nominal_0.05']='reject' if row['reference_P']<.05 else 'not_rejected'
                    all_rows.append(row)
    out.mkdir();table=out/'MCHC-FIT-TARGETS.tsv'
    with table.open('x',newline='',encoding='utf-8') as t:
        w=csv.DictWriter(t,fieldnames=list(all_rows[0]),delimiter='\t',lineterminator='\n');w.writeheader()
        for row in all_rows:w.writerow({k:'NA' if v is None else v for k,v in row.items()})
    group={phase:{mode:summary([r for r in all_rows if r['phase']==phase and r['convention']==mode]) for mode in MODES} for phase in phases}
    report={'application':'Pan-UKB MCHC and hypertension summary-statistic benchmark','jar_sha256':jars,
        'published_study':paper_record(),'panels':meta,'selection_controls':f,
        'phases':group,'numeric_conventions':{'paper':'Positive likelihood ratio statistic, beta, SE, P and natural log P compared to independent R correlation-scale Schur complement.',
        'package-0.1.0':'Original R returns beta, a signed negative likelihood ratio statistic and P. No original target SE or log P is reported.',
        'null':'Each target tests beta=0, two-sided. Wald intervals are beta plus or minus the normal 0.975 quantile times native SE. Nominal thresholds are descriptive.'},
        'native_output_sha256':outputs,'paper_equation_R_script_sha256':sha(stage/'mchc_paper_reference.R'),'tsv_sha256':sha(table)}
    with (out/'MCHC-FIT-COMPARISON.json').open('x',encoding='utf-8') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('study_stage',type=Path);ap.add_argument('new_output',type=Path);ap.add_argument('--final-qualification',type=Path);ap.add_argument('--corrected-jar',type=Path)
    a=ap.parse_args();generate(a.study_stage,a.new_output,a.final_qualification,a.corrected_jar)
