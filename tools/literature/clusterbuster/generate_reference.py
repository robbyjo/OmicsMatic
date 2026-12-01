"""Generate complete synthetic original-scanner fixtures; no Java code or article data used."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess


def matrix(name,sequence,weight=None,gap=None):
    text='>'+name+'\n'
    if weight is not None:text+='# WEIGHT '+str(weight)+'\n'
    if gap is not None:text+='# GAP '+str(gap)+'\n'
    return text+''.join(' '.join('100' if base==b else '0' for b in 'ACGT')+'\n' for base in sequence)


def options(**extra):
    value=dict(cluster_score=0,motif_score=3,expected_gap=None,local_range=100,background_padding=0,
        mask_lowercase=False,pseudocount=0.375,keep_top=0,genomic_coordinates=None,tau=0,output_format=5)
    value.update(extra)
    return value


def argv(executable,o):
    result=[str(executable),'-v']
    for flag,key in [('-c','cluster_score'),('-m','motif_score'),('-g','expected_gap'),('-r','local_range'),('-b','background_padding'),('-p','pseudocount'),('-t','keep_top'),('-G','genomic_coordinates'),('-e','tau'),('-f','output_format')]:
        if o[key] is not None:result.extend([flag,str(o[key])])
    if o['mask_lowercase']:result.append('-l')
    return result+['../../../inputs/group-0.cb','../../../inputs/sequences.fa']


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--runtime',type=Path,required=True);p.add_argument('--build-record',type=Path,required=True)
    p.add_argument('--work',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    executable=a.runtime.resolve();build=json.loads(a.build_record.read_bytes())
    assert hashlib.sha256(executable.read_bytes()).hexdigest()==build['binary']['sha256']
    work=a.work.resolve();work.mkdir()
    motifs=matrix('ACGT motif','ACGTACGT')+matrix('AT motif','ATATATAT')
    fasta='>chr1:100-200@@same alpha\n'+'G'*30+'ACGTACGT'+'G'*30+'\n>chr1:100-200@@same beta\n'+'N'*30+'ATATATAT'+'N'*30+'\n>none\n'+'N'*100+'\n'
    definitions=[('format-'+str(f),fasta,motifs,options(output_format=f),3,2) for f in range(6)]
    unusual='>dup alpha\r\nAcgTNNry.-123ACGT\r\n>dup beta\r\nTT#discard ACGT\r\nacgtACGT\r\n>none\r\nNNNN\r\n'
    definitions += [('comments-unmasked',unusual,motifs,options(),3,2),('comments-masked',unusual,motifs,options(mask_lowercase=True),3,2)]
    weighted=matrix('repeat first','ACGTACGT',2.5,7.5)+matrix('repeat second','ACGTACGT',0)+matrix('other','ATATATAT',0.5,2.25)
    definitions += [('weights-gap-padding',fasta,weighted,options(local_range=9,background_padding=4,tau=0.02),3,3),
        ('genomic-zero',fasta,motifs,options(genomic_coordinates=0),3,2),('genomic-one',fasta,motifs,options(genomic_coordinates=1),3,2),
        ('no-hits','>allN\n'+'N'*100+'\n>onebase\nN\n',motifs,options(),2,2)]
    cases=[]
    for label,fa,cb,o,nseq,nmotif in definitions:
        root=work/label;(root/'inputs').mkdir(parents=True);worker=root/'source/group-0/worker';worker.mkdir(parents=True)
        fa=fa.encode('ascii');cb=cb.encode('ascii');(root/'inputs/sequences.fa').write_bytes(fa);(root/'inputs/group-0.cb').write_bytes(cb)
        command=argv(executable,o)
        r=subprocess.run(command,cwd=worker,capture_output=True,timeout=30)
        assert r.returncode==0,(label,r.returncode,r.stderr)
        (worker/'stdout.log').write_bytes(r.stdout);(worker/'stderr.log').write_bytes(r.stderr)
        def b64(raw):return base64.b64encode(raw).decode('ascii')
        cases.append(dict(case=label,fasta_base64=b64(fa),matrices_base64=b64(cb),options=o,complete_sequences=nseq,complete_motifs=nmotif,
            original_stdout_base64=b64(r.stdout),original_stderr_base64=b64(r.stderr),original_exit=r.returncode,
            all_input_records_scanned=True,biological_dataset=False))
    failures=[]
    for label,fa,cb in [('late-empty-sequence','>valid\nNNNN\n>empty\n',motifs),('incomplete-last-matrix',fasta,motifs+'>broken\n100 0\n')]:
        root=work/label;(root/'inputs').mkdir(parents=True);worker=root/'source/group-0/worker';worker.mkdir(parents=True)
        (root/'inputs/sequences.fa').write_text(fa,encoding='ascii',newline='');(root/'inputs/group-0.cb').write_text(cb,encoding='ascii',newline='')
        r=subprocess.run(argv(executable,options()),cwd=worker,capture_output=True,timeout=30)
        (worker/'stdout.log').write_bytes(r.stdout);(worker/'stderr.log').write_bytes(r.stderr)
        failures.append(dict(case=label,fasta_base64=b64(fa.encode()),matrices_base64=b64(cb.encode()),options=options(),
            original_stdout_base64=b64(r.stdout),original_stderr_base64=b64(r.stderr),original_exit=r.returncode,
            invalid_complete_population=True,wrapper_must_admit_no_prefix=True))
    assert failures[0]['original_exit']!=0
    value=dict(schema_version=1,status='COMPLETE_SYNTHETIC_ORIGINAL_CLUSTERBUSTER_PRINTED_OUTPUT_REFERENCES',
        source_commit=build['source_commit'],system=build['system'],build_record=build,cases=cases,invalid_original_controls=failures,
        original_program_modified=False,java_used_to_generate_references=False,whole_goal_complete=False)
    with a.out.open('x',encoding='utf8',newline='\n') as f:f.write(json.dumps(value,indent=2)+'\n')
    print(json.dumps(dict(status=value['status'],complete_cases=len(cases),system=build['system'],bytes=a.out.stat().st_size)))


if __name__=='__main__':main()
