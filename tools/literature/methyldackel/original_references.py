"""Publish the MIT release and verify the existing public reference genome generations."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from original_setup import sha,SOURCES

FASTA={
 'chr1.fa':('GRCh38.chr1.1-300000.fa','1796696848364259','836d2d530c105855dbb3b78ae11c431e1078b94d097572a42e9c4761920cc158'),
 'chr21.fa.gz':('GRCh38.chr21.fa.gz','1796696837830871','c979ca1e5065c2521a50773473e0d0cc018fd6f3e9bb3aa90493fe7b45d57d1b')}

def verify(item):
    file,uri,generation,source=item
    if generation is None:
        probe=subprocess.run(['gcloud','storage','objects','describe',uri,'--format=value(generation)'],capture_output=True)
        if probe.returncode:subprocess.run(['gcloud','storage','cp','--if-generation-match=0',str(file),uri],check=True)
    info=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',uri+('#'+generation if generation else ''),'--format=json']))
    gen=str(info['generation']);obj=uri+'#'+gen;digest=sha(file)
    if generation:assert gen==generation
    with subprocess.Popen(['gcloud','storage','cat',obj],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,'sha256').hexdigest()==digest and proc.wait()==0
    assert int(info['size'])==file.stat().st_size
    return dict(uri=uri,generation=gen,bytes=file.stat().st_size,sha256=digest,crc32c=info.get('crc32c_hash') or info['crc32c'],
                complete_generation_readback=True,source=source,restore=['gcloud','storage','cp',obj,file.name])

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve()
    prefix='gs://fhs-data/joehanes/omicsmatic/references/'
    items=[(root/'downloads'/n,prefix+'methyldackel/0.5.2/'+n,None,u) for n,u in SOURCES.items()]
    for local,(name,gen,digest) in FASTA.items():
        f=root/'human'/local;assert sha(f)==digest
        items.append((f,prefix+'bwa-meth/original-v0.2.2/'+name,gen,'UCSC hg38; see bwa-meth/ORIGINAL-REFERENCES.json'))
    with concurrent.futures.ThreadPoolExecutor(4) as pool:objects=list(pool.map(verify,items))
    report=dict(status='PASS',reference_objects=objects,scope='Open-source release and public human reference FASTAs. Measured methylation outputs remain private.')
    (root/'ORIGINAL-REFERENCES.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Fully restored source objects:',len(objects))
