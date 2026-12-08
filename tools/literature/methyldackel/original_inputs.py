"""Restore two measured human alignments and their verified GRCh38 references for the historical MethylDackel comparison."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
from original_references import FASTA

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('workspace',type=Path);p.add_argument('bwa_archive',type=Path)
    p.add_argument('--samtools',default='samtools')
    a=p.parse_args();root=a.workspace.resolve();human=root/'human';human.mkdir(mode=0o700,parents=True,exist_ok=True)
    if sha(a.bwa_archive)!='f2ce1c2f7ffc98069fddd4db650c6c2c404f27de93b8527b065d75b2b8697879':raise ValueError('Supply verified human BWA-meth evidence archive')
    profiles={'chr1':'direct/published-GEM-locus/alignment.bam','chr21':'direct/human-paired/alignment.bam'}
    with tarfile.open(a.bwa_archive,'r:gz') as tar:
        for name,member in profiles.items():
            bam=human/(name+'.bam')
            with tar.extractfile(member) as src:
                if bam.is_file():
                    assert hashlib.file_digest(src,'sha256').hexdigest()==sha(bam)
                else:
                    with bam.open('xb') as dst:shutil.copyfileobj(src,dst)
            if not Path(str(bam)+'.bai').exists():subprocess.run([a.samtools,'index',str(bam)],check=True)
    for local,(name,gen,digest) in FASTA.items():
        file=human/local
        if not file.exists():
            subprocess.run(['gcloud','storage','cp','gs://fhs-data/joehanes/omicsmatic/references/bwa-meth/original-v0.2.2/'+name+'#'+gen,str(file)],check=True)
        assert sha(file)==digest
        if file.suffix=='.gz':
            fasta=file.with_suffix('')
            if not fasta.exists():
                with gzip.open(file,'rb') as src,fasta.open('xb') as dst:shutil.copyfileobj(src,dst)
            else:
                with gzip.open(file,'rb') as src: assert hashlib.file_digest(src,'sha256').hexdigest()==sha(fasta)
        else:fasta=file
        if not Path(str(fasta)+'.fai').exists():subprocess.run([a.samtools,'faidx',str(fasta)],check=True)
    result={'status':'PASS','read_provenance':'ENCODE GM12878 WGBS, ENCSR890UQO; retained BWA-meth 0.2.2 alignments with hg38 reference.',
           'bwa_meth_private_archive_sha256':sha(a.bwa_archive),'panels':{}}
    for name,member in profiles.items():
        bam=human/(name+'.bam');fa=human/(name+'.fa')
        result['panels'][name]={'archive_member':member,'bam_sha256':sha(bam),'fasta_sha256':sha(fa),
           'input_alignment_records':int(subprocess.check_output([a.samtools,'view','-c',str(bam)])),
           'mapped_alignment_records':int(subprocess.check_output([a.samtools,'view','-c','-F','4',str(bam)]))}
    (root/'ORIGINAL-INPUTS.json').write_text(json.dumps(result,indent=2)+'\n')
    (human/'READY').touch()
    print('Verified human panels',len(profiles))

if __name__=='__main__': main()
