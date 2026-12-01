"""Validate the actual Java BOLT adapter against complete original cohorts.

This invokes the assembled producing JAR, never a proxy runtime or substitute
mixed model. All positive tables, captured inputs and native ledgers are
retained until qualification. Refusal fixtures are explicitly unadmitted.
"""
import argparse
import copy
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
import zipfile
import zlib

from generate_reference import read_table
from prepare_reference_runtime import pin, write

MAIN = 'org.jlinalg.cli.BoltLmmToolsCli'


def capacities():
    return dict(maximum_input_bytes=2_000_000_000, maximum_decoded_bytes=4_000_000_000,
        maximum_input_rows=5_000_000, maximum_samples=1_000_000, maximum_variants=2_000_000,
        maximum_jobs=1000, maximum_line_bytes=16_777_216, maximum_output_rows=5_000_000,
        maximum_output_bytes=4_000_000_000, maximum_member_bytes=2_000_000_000,
        maximum_files=10000, timeout_seconds=900)


def job(data, case):
    adjusted = case['covariates_and_filters']
    return dict(id=case['name'], mode=case['original_mode'],
        genotype=dict(fam=str(data / 'cohort.fam'), chromosomes=[dict(bim=str(data / 'cohort.bim'), bed=str(data / 'cohort.bed'))]),
        phenotype=dict(file=str(data / 'phenotypes.txt'), column=case['trait']),
        covariates=dict(file=str(data / 'covariates.txt') if adjusted else None,
            categorical=['BATCH'] if adjusted else [], quantitative=['AGE'] if adjusted else [], missing_indicators=False),
        exclusions=dict(participants=[str(data / 'remove.txt')] if adjusted else [], variants=[str(data / 'exclude.txt')] if adjusted else [], model_snps=[str(data / 'model-snps.txt')] if adjusted else []),
        calibration=dict(kind='none' if case['original_mode'] == 'lmmInfOnly' else 'chip', file=None, column='LDSCORE', match_bp=False),
        genetic_map=None,
        dosages=dict(sample_ids=str(data / 'imputed.individuals'), files=[str(data / 'dosage.plain'), str(data / 'dosage.gz')]),
        impute2=dict(sample_ids=str(data / 'imputed.individuals'), files=[dict(chromosome=c, file=str(data / f'impute-chr{c}.gz')) for c in range(1, 5)], minimum_maf=0.001),
        bgen=dict(files=[], minimum_maf=0.001, minimum_info=0), num_threads=2,
        options=dict(pEst=0.01, varFrac2Est=0.1) if case['name'] == 'forced-fixed-mixture' else {})


def make_bgen(data, destination):
    """Exact original2.3.4 format, including missing, uncertain and filtered records."""
    samples=(data / 'imputed.individuals').read_text().splitlines()
    records=[]
    for chromosome in range(1, 5):
        with gzip.open(data / f'impute-chr{chromosome}.gz', 'rt') as stream:
            for line in stream:
                f=line.split(); probs=[list(map(float, f[5+3*n:8+3*n])) for n in range(len(samples))]
                genotypes=[round(2*p[0]+p[1]) for p in probs]
                records.append(dict(id=f[1], chromosome=str(chromosome), bp=int(f[2]), a1=f[3], a0=f[4],
                    probabilities=[(255 if g==2 else 0, 255 if g==1 else 0) for g in genotypes], missing=set()))
    first=records[0]
    missing=copy.deepcopy(first);missing['id']='bg_missing';missing['missing']=set(range(0,len(samples),113));records.append(missing)
    uncertain=copy.deepcopy(first);uncertain['id']='bg_uncertain'
    uncertain['probabilities']=[(243,6) if a==255 else (6,243) if b==255 else (6,6) for a,b in uncertain['probabilities']];records.append(uncertain)
    mono=copy.deepcopy(first);mono['id']='bg_maf_filtered';mono['probabilities']=[(0,0)]*len(samples);records.append(mono)
    low=copy.deepcopy(first);low['id']='bg_info_filtered';low['probabilities']=[(85,85)]*len(samples);records.append(low)
    sample=destination / 'input.sample'
    sample.write_text('ID_1 ID_2 missing\n0 0 0\n'+''.join(x+' 0\n' for x in samples),encoding='ascii',newline='\n')
    def text(value, large=False):
        raw=value.encode('ascii');return struct.pack('<I' if large else '<H',len(raw))+raw
    bgen=destination / 'input.bgen'
    with bgen.open('xb') as out:
        out.write(struct.pack('<IIII4sI',20,20,len(records),len(samples),b'bgen',9))
        for row in records:
            raw=struct.pack('<IHBB',len(samples),2,2,2)+bytes(130 if i in row['missing'] else 2 for i in range(len(samples)))+bytes([0,8])+bytes(v for pair in row['probabilities'] for v in pair)
            packed=zlib.compress(raw)
            out.write(text(row['id'])+text(row['id'])+text(row['chromosome'])+struct.pack('<IH',row['bp'],2)+text(row['a1'],True)+text(row['a0'],True)+struct.pack('<II',len(packed)+4,len(raw))+packed)
    return bgen,sample,dict(input_records=len(records),expected_output_records=34,full_hardcall_equivalence_records=32,
        extra_states=['missing genotypes filled using all-imputed-sample mean before phenotype/covariate sample mask', 'uncertain probabilities', 'MAF filtered monomorphic record', 'INFO filtered record'])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java',type=Path,required=True)
    parser.add_argument('--jar',type=Path,required=True)
    parser.add_argument('--build-dir',type=Path,required=True)
    parser.add_argument('--runtime-ready',type=Path,required=True)
    parser.add_argument('--original',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args()
    root=args.out.resolve();root.mkdir();commands=root / 'commands';commands.mkdir()
    java=args.java.resolve();jar=args.jar.resolve();original=args.original.resolve()
    producer=pin(jar);ready=json.loads(args.runtime_ready.read_bytes());edition=ready['edition']
    reference=json.loads((original / 'COMPLETED.json').read_bytes());assert reference['all_cases_complete'] is True
    rows=[]
    def invoke(label,arguments,expected):
        index=len(rows);prefix=commands / f'{index:03d}'
        command=[str(java),'-Xmx2g','-cp',str(jar),MAIN]+[str(x) for x in arguments]
        process=subprocess.run(command,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=1800)
        prefix.with_suffix('.stdout').write_bytes(process.stdout);prefix.with_suffix('.stderr').write_bytes(process.stderr)
        assert process.returncode==expected,(label,process.returncode,expected,process.stderr.decode(errors='replace')[-9000:])
        if expected in (2,3):
            assert (b'FAIL2 NO RESULT ADMITTED' if expected==2 else b'SKIP3 ANALYSIS SKIPPED') in process.stderr
            assert b'REQUIRED ACTION:' in process.stderr
        rows.append(dict(label=label,exit=process.returncode,argv=command,
            stdout=pin(prefix.with_suffix('.stdout')),stderr=pin(prefix.with_suffix('.stderr'))))
        return process
    invoke('export-prerequisites',['--export-preparation',root / 'exported'],0)
    for name in ['source-lock.json','providers.json','prepare_reference_runtime.py']:
        assert (root / 'exported' / name).read_bytes()==Path('src/main/resources/org/jlinalg/omics/bolt-lmm-workflow',name).read_bytes()
    invoke('bind-real-original',['--bind-runtime',ready['runtime'],'--build-record',ready['build'],'--out',root / 'binding'],0)
    binding=root / 'binding/runtime-binding.json'
    request=dict(schema_version=1,operation='BOLT_LMM_QUANTITATIVE_ASSOCIATION',edition=edition,runtime=str(binding),
        jobs=[job(original / 'inputs',case) for case in reference['cases']],diagnostic_policy='retain-source-warnings',capacities=capacities())
    request_file=root / 'request.json';write(request_file,request)
    capture=root / 'complete-original-jobs'
    invoke('execute-every-original-case',['--request',request_file,'--out',capture],0)
    completed=json.loads((capture / 'COMPLETED.json').read_bytes());assert completed['producer']==producer and completed['whole_goal_complete'] is False
    compared=0;emitted=0
    for index,case in enumerate(reference['cases']):
        folder=capture / f'jobs/job-{index:05d}'
        for name in ['bed.stats','dosage.stats','impute.stats']:
            assert (folder / 'worker' / name).read_bytes()==(original / case['name'] / name).read_bytes(),(case['name'],name,'Whole original table mismatch')
            compared+=1
        summary=json.loads((folder / 'native/SUMMARY.json').read_bytes());assert summary['status']=='PASS_COMPLETE_ORIGINAL_BOLT_ASSOCIATION_NATIVE_AUDIT'
        assert summary['complete_output_rows']==sum(case['rows'].values())
        emitted+=summary['complete_output_rows']
    assert emitted==16630 and compared==12
    invoke('native-verify-every-case',['--verify',capture],0)
    replay=root / 'fresh-replay'
    invoke('fresh-original-reexecution',['--replay-original',capture,'--runtime',binding,'--out',replay],0)
    comparison=json.loads((replay / 'REPLAY-COMPARISON.json').read_bytes());assert comparison['source_reexecuted'] is True and len(comparison['complete_files_compared'])==32
    invoke('verify-fresh-replay',['--verify',replay],0)
    extra=None
    if edition=='2.3.4':
        directory=root / 'bgen-input';directory.mkdir();bgen,sample,spec=make_bgen(original / 'inputs',directory)
        value=copy.deepcopy(request);value['jobs']=[copy.deepcopy(request['jobs'][2])];value['jobs'][0]['id']='bgen-source234'
        # The molecular-QTL paper requests100 expression PCs. Exercise100 explicit
        # quantitative covariates; these synthetic columns do not claim to be its LOCO PCs.
        covariates=directory / 'covariates100.txt';original_covariates=(original / 'inputs/covariates.txt').read_text().splitlines();sample_count=len(original_covariates)-1
        with covariates.open('x',encoding='ascii',newline='\n') as stream:
            stream.write(original_covariates[0]+' '+ ' '.join('PC'+str(k) for k in range(1,101))+'\n')
            for n,line in enumerate(original_covariates[1:]):
                stream.write(line+' '+' '.join(format(math.cos(2*math.pi*k*(n+0.5)/sample_count),'.17g') for k in range(1,101))+'\n')
        value['jobs'][0]['covariates']['file']=str(covariates)
        value['jobs'][0]['covariates']['quantitative']=['AGE']+['PC'+str(k) for k in range(1,101)]
        value['jobs'][0]['bgen']=dict(files=[dict(file=str(bgen),sample=str(sample))],minimum_maf=0.001,minimum_info=0)
        value['jobs'][0]['dosages']=dict(sample_ids=None,files=[]);value['jobs'][0]['impute2']=dict(sample_ids=None,files=[],minimum_maf=0.001)
        path=root / 'bgen-request.json';write(path,value);saved=root / 'bgen-complete'
        invoke('complete-bgen-source-mean-info-path',['--request',path,'--out',saved],0)
        folder=saved / 'jobs/job-00000';headers,variants=read_table(folder / 'worker/bgen.stats');bed_header,bed_rows=read_table(folder / 'worker/bed.stats')
        # Independent direct original invocation, without going through the Java argv builder.
        direct=root / 'direct-bgen';direct.mkdir();data=original / 'inputs'
        command=[ready['runtime'],'--bfile='+str(data/'cohort'),'--phenoFile='+str(data/'phenotypes.txt'),
            '--phenoCol=SPARSE','--lmmForceNonInf','--pEst=0.01','--varFrac2Est=0.1','--LDscoresUseChip','--numThreads=2','--verboseStats',
            '--covarFile='+str(covariates),'--covarCol=BATCH','--qCovarCol=AGE']+['--qCovarCol=PC'+str(k) for k in range(1,101)]+[
            '--remove='+str(data/'remove.txt'),'--exclude='+str(data/'exclude.txt'),'--modelSnps='+str(data/'model-snps.txt'),
            '--bgenFile='+str(bgen),'--sampleFile='+str(sample),'--bgenMinMAF=0.001','--bgenMinINFO=0','--statsFile=bed.stats','--statsFileBgenSnps=bgen.stats']
        env={k:v for k,v in os.environ.items() if k not in ['LD_PRELOAD','LD_LIBRARY_PATH','MKL_NUM_THREADS','OMP_NUM_THREADS']}
        env.update(LC_ALL='C',LANG='C',TZ='UTC',OMP_NUM_THREADS='2',MKL_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
        with (direct/'stdout.txt').open('xb') as stdout,(direct/'stderr.txt').open('xb') as stderr:
            process=subprocess.run(command,cwd=direct,env=env,stdout=stdout,stderr=stderr,timeout=900)
        assert process.returncode==0,('Independent original100-covariate/BGEN control failed',process.returncode)
        write(direct/'PROCESS.json',dict(exit=process.returncode,argv=command))
        for name in ['bed.stats','bgen.stats']:
            assert (direct/name).read_bytes()==(folder/'worker'/name).read_bytes(),('Independent original100-PC complete-table comparison',name)
        source_log=(folder/'worker/stdout.log').read_text()
        assert all('Using quantitative covariate: PC'+str(k)+'\n' in source_log for k in range(1,101))
        assert len(variants)==34;expected={r['SNP']:r for r in bed_rows};cells=0
        for row in variants[:32]:
            for field in headers:
                if field not in ['INFO','GENPOS']:
                    assert row[field]==expected[row['SNP']][field],(row['SNP'],field,row[field],expected[row['SNP']][field]);cells+=1
        assert [v['SNP'] for v in variants[-2:]]==['bg_missing','bg_uncertain']
        invoke('verify-complete-bgen',['--verify',saved],0)
        invoke('replay-complete-bgen',['--replay-original',saved,'--runtime',binding,'--out',root / 'bgen-replay'],0)
        extra=dict(specification=spec,complete_native_summary=json.loads((folder / 'native/SUMMARY.json').read_bytes()),exact_hardcall_cross_format_cells=cells,
            original_table=pin(folder / 'worker/bgen.stats'),explicit_extra_quantitative_columns=100,
            original_expression_pcs_reconstructed=False,independent_complete_original_tables_compared=2,
            independent_original_process=pin(direct/'PROCESS.json'))
    def refusal(label,value,code):
        path=root / (label+'.json');write(path,value);out=root / label
        invoke(label,['--request',path,'--out',out],code)
        assert not (out / 'COMPLETED.json').exists() and json.loads((out / 'FAILURE.json').read_bytes())['status']==('SKIP3' if code==3 else 'FAIL2')
        return out
    wrong=copy.deepcopy(request);wrong['edition']='2.4';refusal('unsupported-edition',wrong,3)
    wrong=copy.deepcopy(request);wrong['runtime']=str(root / 'missing-binding.json');refusal('missing-permitted-binding',wrong,3)
    wrong=copy.deepcopy(request);wrong['jobs'][0]['options']['silentlyIgnored']=True;refusal('unknown-source-flag',wrong,3)
    wrong=copy.deepcopy(request);wrong['capacities']['maximum_jobs']=1;refusal('complete-job-capacity',wrong,2)
    wrong=copy.deepcopy(request);wrong['capacities']['maximum_input_bytes']=1;refusal('complete-input-byte-capacity',wrong,2)
    bad=root / 'bad-bed.data';bad.write_bytes(b'INVALID')
    wrong=copy.deepcopy(request);wrong['jobs']=[copy.deepcopy(request['jobs'][0])];wrong['jobs'][0]['genotype']['chromosomes'][0]['bed']=str(bad)
    refused=refusal('bad-plink-header',wrong,2);assert not (refused / 'jobs/job-00000/PROCESS.json').exists()
    # The first complete job may finish, but no prefix is admitted when a later job fails.
    wrong=copy.deepcopy(request);wrong['jobs']=wrong['jobs'][:2];wrong['jobs'][1]['phenotype']['column']='MISSING_COLUMN'
    refused=refusal('later-job-failure-no-prefix',wrong,2)
    assert json.loads((refused / 'jobs/job-00000/PROCESS.json').read_bytes())['process_exit_code']==0
    wrong=copy.deepcopy(request);wrong['jobs']=[copy.deepcopy(request['jobs'][0])];wrong['jobs'][0]['options']['maxIters']=1
    numerical=refusal('original-numerical-nonconvergence',wrong,2)
    wrong=copy.deepcopy(request);wrong['jobs']=[copy.deepcopy(request['jobs'][1])];wrong['diagnostic_policy']='reject-source-warnings'
    refusal('reject-original-source-warnings',wrong,2)
    wrong=copy.deepcopy(request);wrong['jobs']=[copy.deepcopy(request['jobs'][0])];wrong['jobs'][0]['genetic_map']=str(bad)
    refusal('real-original-map-error',wrong,2)
    def clone(label):
        destination=root / label;shutil.copytree(capture,destination);return destination
    tampered=clone('changed-input');input_file=next((tampered / 'inputs').glob('*'));input_file.write_bytes(input_file.read_bytes()+b'x')
    invoke('reject-changed-captured-input',['--verify',tampered],2)
    def repin(saved,member):
        marker=json.loads((saved / 'COMPLETED.json').read_bytes());marker['files'][member]=pin(saved / member)
        (saved / 'COMPLETED.json').write_text(json.dumps(marker,sort_keys=True)+'\n',encoding='utf8',newline='\n')
    tampered=clone('changed-table-refreshed-inventory');member='jobs/job-00000/worker/bed.stats';lines=(tampered / member).read_text().splitlines()
    row=lines[1].split();row[8]='100';row[9]='0.5';lines[1]='\t'.join(row);(tampered / member).write_text('\n'.join(lines)+'\n',encoding='utf8',newline='\n');repin(tampered,member)
    invoke('reject-wrong-statistic-probability-after-repin',['--verify',tampered],2)
    tampered=clone('changed-convergence-refreshed-inventory');member='jobs/job-00000/worker/stderr.log'
    with (tampered / member).open('a',encoding='utf8',newline='\n') as out:out.write('WARNING: Secant iteration for h2 estimation may not have converged\n')
    repin(tampered,member);invoke('reject-numerical-warning-after-repin',['--verify',tampered],2)
    marker=pin(capture / 'COMPLETED.json');invoke('preserve-existing-complete-output',['--request',request_file,'--out',capture],2);assert pin(capture / 'COMPLETED.json')==marker
    # Prove these are the freshly compiled classes in the actual producing JAR.
    compiled={p.relative_to(args.build_dir.resolve() / 'classes/java/main').as_posix():pin(p)
              for p in (args.build_dir.resolve() / 'classes/java/main/org/jlinalg/cli').glob('BoltLmm*.class')}
    assert len(compiled)>=20
    with zipfile.ZipFile(jar) as archive:
        assert {n for n in archive.namelist() if n.startswith('org/jlinalg/cli/BoltLmm') and n.endswith('.class')}==set(compiled)
        for name,wanted in compiled.items():
            raw=archive.read(name);assert dict(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())==wanted
    assert pin(jar)==producer
    summary=dict(schema_version=1,status='PASS_ACTUAL_PACKAGED_BOLT_ORIGINAL_ASSOCIATIONS_VERIFICATION_REPLAY_AND_REFUSALS',edition=edition,
        provider=ready['provider'],producer=producer,compiled_classes=compiled,complete_original_cases=4,
        complete_original_output_rows=emitted,exact_original_tables_compared=compared,complete_replay_files_compared=32,
        additional_bgen=extra,commands=rows,positive_commands=sum(r['exit']==0 for r in rows),
        skip3_commands=sum(r['exit']==3 for r in rows),fail2_commands=sum(r['exit']==2 for r in rows),
        original_nonconvergence_process=json.loads((numerical / 'jobs/job-00000/PROCESS.json').read_bytes()),
        author_recipe_reproduced=False,new_family_credit=0,whole_goal_complete=False)
    write(root / 'SUMMARY.json',summary)
    print(json.dumps({k:summary[k] for k in ['status','edition','complete_original_output_rows','positive_commands','skip3_commands','fail2_commands']}))
    return 0


if __name__=='__main__':
    sys.exit(main())
