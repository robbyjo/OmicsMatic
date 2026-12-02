# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Strict post-run minfi control qualification; no failed prefix can qualify."""
import json,re
from pathlib import Path

PROFILES=('raw','noob','illumina','quantile','funnorm','noob-quantile')
COHORTS={'450k':(6,622399,485512),'EPIC':(3,1052641,866836)}
PROFILE='exact-original-minfi140-preprocessCore156-supported-serial-v2'
HEAD='0fdebb906880f1ccc4a70fccea593cb7bfd49d30'
RUN=46816450796

def require(ok,message):
    if not ok:raise ValueError(message)

def check_complete_controls(record):
    require(record['status']=='PASS_ALL_COMPLETE_MINFI140_CONTROL_GRAPHS','Every complete original graph must pass')
    require(record['all_input_arrays_and_IDAT_addresses_selected'] is True and record['source_output_probe_counts_retained'] is True,'Complete original populations required')
    require(record['independent_normalization_refit'] is False and record['author_cohort_or_paper_reproduced'] is False and record['whole_goal_complete'] is False,'Unsupported scope claim')
    controls=record['controls'];require(set(controls)=={c+'-'+p for c in COHORTS for p in PROFILES},'All twelve cohort/profile pairs required')
    totals=dict(complete_original_jobs=0,complete_replay_pairs=0,exported_cells_scanned=0,native_accessor_comparisons=0,maximum_native_absolute_error=0.0)
    for c,(samples,addresses,raw_probes) in COHORTS.items():
        for profile in PROFILES:
            key=c+'-'+profile;case=controls[key]
            require(case['status']=='PASS_FULL_COHORT_ORIGINAL_REPLAY_AND_NATIVE_COMPLETE_ASSAY_AUDIT' and case['expected_samples']==samples and case['profile']==profile,'Unqualified cohort/profile '+key)
            require(len(case['full_input_IDATs'])==samples*2 and all(v['bytes']>0 and re.fullmatch('[a-f0-9]{64}',v['sha256']) for v in case['full_input_IDATs'].values()),'Complete paired IDAT identities required')
            repetitions=case['repetitions'];require(len(repetitions)==2,'Original production and fresh replay both required')
            require(repetitions[0]['complete_assay_files']==repetitions[1]['complete_assay_files'],'Every original assay byte/axis/marker must replay')
            for rep in repetitions:
                original=rep['original'];native=rep['native'];methyl=profile in ('raw','noob','illumina')
                require(original['status']=='COMPLETE_ORIGINAL_MINFI140_PREPROCESSING' and original['profile']==profile and original['R']=='4.1.3' and original['minfi']=='1.40.0','Exact original profile/namespace required')
                require((original['input_samples'],original['output_samples'],original['input_addresses'],original['raw_probes'])==(samples,samples,addresses,raw_probes),'Complete source population differs')
                require(len(original['output_sample_order'])==samples and len(set(original['output_sample_order']))==samples,'Original complete sample order required')
                require(original['methyl_set']==methyl and original['stored_assays']==(['Meth','Unmeth'] if methyl else ['M','CN'] if profile!='funnorm' else ['Beta','CN']),'Source-profile stored-assay precedence differs')
                require(original['original_defaults'] is True and original['source_or_namespace_modified'] is False and original['author_cohort_or_paper_reproduced'] is False and original['independent_normalization_refit'] is False and original['whole_goal_complete'] is False,'Original methods/defaults and scope required')
                require(native['status']=='PASS_COMPLETE_ASSAY_SCAN_AND_AVAILABLE_NATIVE_ACCESSORS' and native['independent_normalization_refit'] is False and native['whole_paper_reproduced'] is False,'Complete native admission required')
                require((native['output_samples'],native['input_addresses'],native['raw_probes'],native['output_probes'])==(samples,addresses,raw_probes,original['output_probes']),'Native/original population differs')
                expected_comparisons=(3 if methyl else 1)*samples*original['output_probes']
                require(native['native_accessor_comparisons']==expected_comparisons and native['maximum_absolute_error']<=1e-11,'Every accessor cell must pass')
                expected_assays={'raw-red','raw-green','raw-meth','raw-unmeth','detection-p','beta','m-value','copy-number'}|({'meth','unmeth'} if methyl else set())
                require(set(native['per_assay'])==expected_assays and native['assays']==len(expected_assays),'Every source-profile assay required')
                cells=0
                for name,stats in native['per_assay'].items():
                    rows=addresses if name in ('raw-red','raw-green') else raw_probes if name in ('raw-meth','raw-unmeth','detection-p') else original['output_probes']
                    require((stats['rows'],stats['columns'])==(rows,samples),'Complete assay dimensions differ: '+name)
                    require(all(type(stats[k]) is int and 0<=stats[k]<=rows*samples for k in ['NA_count','NaN_count','positive_infinity_count','negative_infinity_count']),'Source marker counts differ')
                    cells+=rows*samples
                require(native['cells_scanned']==cells,'Every complete table cell must be scanned')
                require(all(native[k]==sum(x[n] for x in native['per_assay'].values()) for k,n in [('NA','NA_count'),('NaN','NaN_count')]) and native['infinities']==sum(x['positive_infinity_count']+x['negative_infinity_count'] for x in native['per_assay'].values()),'Complete source marker sums differ')
                for k in ['complete_capture','original_capture']:
                    require(rep[k]['bytes']>0 and re.fullmatch('[a-f0-9]{64}',rep[k]['sha256']),'Actual outer and inner complete fingerprints required')
                totals['complete_original_jobs']+=1;totals['exported_cells_scanned']+=cells;totals['native_accessor_comparisons']+=expected_comparisons;totals['maximum_native_absolute_error']=max(totals['maximum_native_absolute_error'],native['maximum_absolute_error'])
            totals['complete_replay_pairs']+=1
    require(totals['complete_original_jobs']==24 and totals['complete_replay_pairs']==12,'No completed prefix admitted')
    return totals
