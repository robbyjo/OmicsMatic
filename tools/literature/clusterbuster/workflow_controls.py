"""Compare every packaged scanner result against complete independent original executions."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import random
import struct
import subprocess
import sys

from generate_reference import argv, matrix, options


def pin(path):
    return dict(bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())


def save(path,value):
    with path.open('x',encoding='utf8',newline='\n') as stream:stream.write(json.dumps(value,indent=2)+'\n')


def capacities():
    return dict(maximum_input_bytes=100_000_000,maximum_sequences=10000,maximum_total_bases=100_000_000,
        maximum_sequence_bases=10_000_000,maximum_groups=10000,maximum_motifs=100000,maximum_motif_width=10000,
        maximum_scan_cells=10_000_000_000_000,maximum_output_rows=10_000_000,maximum_output_bytes=1_000_000_000,
        maximum_member_bytes=500_000_000,maximum_files=100000,timeout_seconds=1200)


def command(a,args,logs):
    result=subprocess.run([str(a.java),'-Xmx1g','-cp',str(a.jar),'org.jlinalg.cli.ClusterBusterToolsCli']+args,capture_output=True,timeout=1500)
    logs.parent.mkdir(parents=True,exist_ok=True);logs.with_suffix('.stdout').write_bytes(result.stdout);logs.with_suffix('.stderr').write_bytes(result.stderr)
    assert result.returncode==0,(args[0],result.returncode,result.stderr.decode('utf8',errors='replace')[-5000:])


def compare_native(capture,original,fmt,system,group):
    native=json.loads((capture/f'native/group-{group}.json').read_bytes())
    text=original.decode('ascii').split('\n')
    if system=='Windows':text=[line[:-1] if line.endswith('\r') else line for line in text]
    rows=native['source_rows_or_lines']
    if fmt<4:
        assert [r['text'] for r in rows]==text
        return len(rows),0
    expected=[line.split('\t') for line in text if line and not line.startswith('#')]
    assert [r['original_fields'] for r in rows]==expected
    for row,fields in zip(rows,expected):
        score=fields[1] if fmt==4 else fields[4]
        assert struct.pack('<d',row['printed_score'])==struct.pack('<d',float(score))
        assert row['sequence_index']==int(fields[2]) if fmt==4 else row['sequence_index']==int(fields[9])-1
    return len(rows),len(rows)


def original(a,root,group,o):
    worker=root/f'source/group-{group}/worker';worker.mkdir(parents=True)
    command_args=argv(a.runtime,o);command_args[-2]=f'../../../inputs/group-{group}.cb'
    result=subprocess.run(command_args,cwd=worker,capture_output=True,timeout=600)
    (worker/'stdout.log').write_bytes(result.stdout);(worker/'stderr.log').write_bytes(result.stderr)
    assert result.returncode==0,(group,result.returncode,result.stderr[-3000:])
    return result.stdout,result.stderr


def case(a,label,reference,groups,o,expected_sequences,expected_motifs,system):
    work=a.out/label;work.mkdir();request=work/'request.json'
    spec=dict(schema_version=1,operation='ORIGINAL_CLUSTER_BUSTER_COMPLETE_GROUPS',runtime=str(a.binding),
        fasta=str(reference/'inputs/sequences.fa'),groups=[dict(label=g,matrices=str(reference/f'inputs/group-{i}.cb')) for i,g in enumerate(groups)],options=o,capacities=capacities())
    save(request,spec);capture=work/'capture'
    command(a,['--request',str(request),'--out',str(capture)],work/'analysis')
    original_bytes=0;native_rows=0;numeric=0
    for group in range(len(groups)):
        for kind in ['stdout','stderr']:
            before=reference/f'source/group-{group}/worker/{kind}.log';after=capture/f'source/group-{group}/worker/{kind}.log'
            assert before.read_bytes()==after.read_bytes(),(label,group,kind,'Every original byte must match')
            original_bytes+=before.stat().st_size
        count,values=compare_native(capture,(reference/f'source/group-{group}/worker/stdout.log').read_bytes(),o['output_format'],system,group)
        native_rows+=count;numeric+=values
    census=json.loads((capture/'native/input-census.json').read_bytes())
    assert len(census['sequences'])==expected_sequences and len(census['groups'])==len(groups)
    assert sum(len(g['motifs']) for g in census['groups'])==expected_motifs
    assert [g['index'] for g in census['groups']]==list(range(len(groups)))
    command(a,['--verify',str(capture)],work/'native-verify')
    command(a,['--replay-original',str(capture),'--runtime',str(a.binding),'--out',str(work/'fresh-replay')],work/'fresh')
    replay=json.loads((work/'fresh-replay/REPLAY-COMPARISON.json').read_bytes())
    assert replay['status']=='PASS_FRESH_COMPLETE_ORIGINAL_CLUSTERBUSTER_REPLAY' and replay['source_reexecuted']
    assert len(replay['complete_files_compared'])==3*len(groups)+2
    value=dict(case=label,complete_sequences=expected_sequences,complete_groups=len(groups),complete_motifs=expected_motifs,
        original_stdout_stderr_bytes_compared=original_bytes,native_output_entries_compared=native_rows,
        printed_score_ieee_values_compared=numeric,original_comparison='Every original stdout/stderr byte; no tolerance or normalization',
        native_saved_replay='PASS',fresh_original_replay='PASS',fresh_files_compared=len(replay['complete_files_compared']),
        all_input_records_groups_and_matrices_retained=True,biological_dataset=False)
    print(json.dumps(value),flush=True)
    return value


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['java','jar','runtime','build-record','binding','out']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    for name in ['java','jar','runtime','build_record','binding','out']:setattr(a,name,getattr(a,name).resolve())
    a.out.mkdir()
    ref=a.out/'REFERENCE.json'
    result=subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('generate_reference.py')),'--runtime',str(a.runtime),
        '--build-record',str(a.build_record),'--work',str(a.out/'original-reference'),'--out',str(ref)],capture_output=True,timeout=600)
    assert result.returncode==0,result.stderr.decode('utf8',errors='replace')
    data=json.loads(ref.read_bytes());system=data['system'];records=[]
    for c in data['cases']:
        records.append(case(a,c['case'],a.out/'original-reference'/c['case'],['same literal group label'],c['options'],c['complete_sequences'],c['complete_motifs'],system))
    # A complete larger population; no row/group/motif/base sampling or fitted model.
    root=a.out/'large-original';(root/'inputs').mkdir(parents=True)
    rng=random.Random(60961337);sequences=[];width=1001;rows=128;group_count=64;motifs_per_group=8
    for i in range(rows):
        seq='N'*width if i%11==0 else ''.join(rng.choice('ACGT') for _ in range(width))
        if i%11!=0:seq=seq[:200]+'ACGTACGTACGT'+seq[212:]
        sequences.append(f'>duplicate{i%7} original row {i}\n{seq}\n')
    (root/'inputs/sequences.fa').write_text(''.join(sequences),encoding='ascii',newline='\n')
    group_labels=[]
    for i in range(group_count):
        text=''
        for j in range(motifs_per_group):
            seq='ACGTACGTACGT' if j==0 else ''.join(rng.choice('ACGT') for _ in range(12))
            text+=matrix(f'motif{j} complete group {i}',seq,weight=1+(j%3)*0.25,gap=8+i%5 if j==motifs_per_group-1 else None)
        (root/f'inputs/group-{i}.cb').write_text(text,encoding='ascii',newline='\n');group_labels.append('duplicate group label' if i%9==0 else f'group {i}')
    o=options(output_format=4,local_range=31)
    for i in range(group_count):original(a,root,i,o)
    records.append(case(a,'complete-64-groups-512-matrices-128-sequences',root,group_labels,o,rows,group_count*motifs_per_group,system))
    summary=dict(schema_version=1,status='PASS_COMPLETE_ORIGINAL_CLUSTERBUSTER_WORKFLOW_CONTROLS',system=system,
        source_commit=data['source_commit'],original_binary=pin(a.runtime),producing_jar=pin(a.jar),cases=records,
        complete_original_bytes_compared=sum(r['original_stdout_stderr_bytes_compared'] for r in records),
        complete_native_entries_compared=sum(r['native_output_entries_compared'] for r in records),
        complete_printed_score_ieee_values_compared=sum(r['printed_score_ieee_values_compared'] for r in records),
        original_source_patched=False,author_recipe_reproduced=False,whole_goal_complete=False)
    save(a.out/'SUMMARY.json',summary);print(json.dumps(dict(status=summary['status'],cases=len(records),system=system)),flush=True)


if __name__=='__main__':main()
