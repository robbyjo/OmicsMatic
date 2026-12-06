"""Compare original WARP WDL tasks in Cromwell with Java on published study allele spans."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess

PRODUCER = '413a8f601310ef9ef60459fa82080e805241f29f6046857d289f209a08c65fc5'
RELEASES = {'P168-exonic':'3.0.0','P168-imputed':'3.0.0','P230':'3.0.4'}


def digest(path):
    h = sha256()
    with path.open('rb') as fp:
        for chunk in iter(lambda: fp.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def run(command, cwd, log):
    with (cwd / log).open('xb') as stream:
        return subprocess.run(list(map(str,command)),cwd=cwd,stdout=stream,stderr=subprocess.STDOUT).returncode


def scientific_lines(path):
    """Retain the entire dictionary and all intervals; command/version strings in @PG are runtime-specific."""
    lines = path.read_bytes().splitlines()
    return [line for line in lines if not line.startswith(b'@PG\t')]


def control(args, group, op):
    version = RELEASES[group]
    wdl = args.original / ('direct-'+version) / (op+'.wdl')
    provided = args.study_inputs / (group+'.interval_list')
    work = args.scratch / (group+'-'+op)
    work.mkdir()
    retained = args.out / (group+'-'+op)
    retained.mkdir()
    native = retained / 'native'
    bed = args.broad_resources / '1000g.phase3.100k.b38.vcf.gz.dat.bed'
    ud, mu = bed.with_suffix('.UD'), bed.with_suffix('.mu')
    if op == 'scatter':
        inputs = dict(interval_list=str(provided),scatter_count=50,break_bands_at_multiples_of=0)
        cli = ['--intervals',provided,'--scatter-count','50','--break-bands','0']
    else:
        inputs = dict(bait_set_name=group,target_interval_list=str(provided),contamination_sites_ud=str(ud),
                      contamination_sites_mu=str(mu),contamination_sites_bed=str(bed),preemptible_tries=0)
        cli = ['--targets',provided,'--sites-bed',bed,'--sites-ud',ud,'--sites-mu',mu,'--bait-set',group]
    params = work/'inputs.json'
    params.write_text(json.dumps({'WarpTask.'+k:v for k,v in inputs.items()}))
    nt = run(['java','-XX:ActiveProcessorCount=2','-Xmx1g','-jar',args.jar,'warp-exome',op,*cli,'--out',native],work,'native.log')
    original = run(['java','-XX:ActiveProcessorCount=2','-Xmx2g','-Dconfig.file='+str(args.config),'-jar',args.cromwell,
                    'run',wdl,'-i',params,'-m','metadata.json'],work,'cromwell.log')
    metadata = json.loads((work/'metadata.json').read_bytes())
    status = json.loads((native/'analysis-status.json').read_bytes())
    outputs = metadata.get('outputs',{})
    tasks = metadata['calls']['WarpTask.Run']
    assert len(tasks) == 1
    task = tasks[0]
    rc = task.get('returnCode')
    info = dict(group=group, release=version, operation=op, cromwell_exit=original, native_exit=nt,
                cromwell_status=metadata['status'], native_status=status['status'], task_return_code=rc,
                task_execution_status=task['executionStatus'], target_intervals=sum(not line.startswith('@') for line in provided.open()))
    if op == 'contamination-resources':
        counters = list(work.glob('cromwell-executions/**/execution/target_overlap_counts.txt'))
        assert len(counters) == 1
        counts = list(map(int,counters[0].read_text().splitlines()))
        assert len(counts) == 100000
        shutil.copyfile(counters[0],retained/'original-target_overlap_counts.txt')
        info.update(evaluated_sites=len(counts),overlapping_sites=sum(x>0 for x in counts),overlap_sum=sum(counts))
    if group=='P230' and op=='contamination-resources':
        message = (native/'WARNINGS.md').read_text()
        assert original != 0 and metadata['status']=='Failed' and nt==2 and status['status']=='failed'
        assert rc in (1,'1') and info['overlapping_sites']==0 and 'No VerifyBamID sites overlapped' in message
        assert not any(native.glob('*.dat.*')) and not outputs
        info.update(outcome='expected_empty_selection',partial_native_products=False)
    else:
        assert original == nt == 0 and metadata['status']=='Succeeded' and status['exit_code']==0 and rc in (0,'0')
        assert task['executionStatus']=='Done'
        if op=='contamination-resources':
            assert digest(counters[0])==digest(native/'target_overlap_counts.txt')
            for extension, source in [('bed',bed),('mu',mu),('ud',ud)]:
                p = Path(outputs['WarpTask.subsetted_contamination_'+extension])
                assert digest(p)==digest(native/(group+'.'+source.name))
                assert len(p.read_bytes().splitlines())==info['overlapping_sites']
                shutil.copyfile(p,retained/('original-'+p.name))
            info.update(outcome='matched',complete_source_site_counts_identical=True,
                        complete_selected_BED_UD_mu_byte_identical=True)
        else:
            paths = [Path(p) for p in outputs['WarpTask.out']]
            native_paths = {p.name:p for p in (native/'out').glob('*/*.interval_list')}
            assert len(paths)==len(native_paths)==int(outputs['WarpTask.interval_count'])
            original_store = retained/'original-scatter'
            original_store.mkdir()
            total = 0
            for p in paths:
                ref = scientific_lines(p)
                assert ref == scientific_lines(native_paths[p.name])
                total += sum(not line.startswith(b'@') for line in ref)
                shutil.copyfile(p,original_store/p.name)
            info.update(outcome='matched',shards=len(paths),sharded_interval_records=total,
                        all_ordered_intervals_and_dictionary_headers_identical=True,
                        ignored_header='@PG runtime implementation, command line and version')
    shutil.copyfile(work/'metadata.json',retained/'original-metadata.json')
    print(group,op,info['outcome'],flush=True)
    return info


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for option in ('study-inputs','original','config','cromwell','jar','broad-resources','scratch','out'):
        p.add_argument('--'+option,type=lambda value:Path(value).absolute(),required=True)
    args=p.parse_args()
    assert digest(args.jar)==PRODUCER
    args.scratch.mkdir(parents=True,exist_ok=False)
    args.out.mkdir(parents=True,exist_ok=False)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(control,args,group,op) for group in RELEASES for op in ('contamination-resources','scatter')]
        cases=[job.result() for job in jobs]
    (args.out/'STUDY-TASKS.json').write_text(json.dumps(dict(schema_version=1,status='PASS',jar_sha256=PRODUCER,
        controls=cases,scope='Isolated original WARP tasks on released variant loci; the original participant reads and historical assay design were unavailable.'),indent=2)+'\n')


if __name__=='__main__':
    main()
