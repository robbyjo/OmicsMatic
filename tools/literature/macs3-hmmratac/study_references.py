"""Archive the source WT/mock human ATAC control, its GEO signal and coordinate chain and read back every byte."""
import argparse,concurrent.futures,datetime,hashlib,json,subprocess
from pathlib import Path
URI='gs://fhs-data/joehanes/omicsmatic/references/macs3-hmmratac/p023-rpe1-v1/'
def run(stage):
    sra=json.loads((stage/'sra-source.json').read_bytes())
    sources={'SRR30621812.sra':sra,**json.loads((stage/'signal-sources.json').read_bytes())}
    def save(item):
        name, record=item;path=stage/name
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==record['sha256']
        assert path.stat().st_size==record['bytes']
        url=URI+name
        subprocess.run(['gcloud','storage','cp','--no-clobber',path,url],check=True)
        meta=json.loads(subprocess.check_output(['gcloud','storage','objects','describe',url,'--format=json']))
        exact=url+'#'+str(meta['generation']);assert int(meta['size'])==record['bytes']
        count=0;h=hashlib.sha256()
        with subprocess.Popen(['gcloud','storage','cat',exact],stdout=subprocess.PIPE) as proc:
            while chunk:=proc.stdout.read(16*1024*1024):h.update(chunk);count+=len(chunk)
            if proc.wait():raise RuntimeError('Exact generation readback failed: '+name)
        assert count==record['bytes'] and h.hexdigest()==record['sha256']
        return dict(filename=name,exact_object=exact,bytes=count,sha256=h.hexdigest(),crc32c=meta['crc32c_hash'],origin=record['source'],
                    restore=['gcloud','storage','cp',exact,name])
    with concurrent.futures.ThreadPoolExecutor(2) as pool:objects=list(pool.map(save,sources.items()))
    report=dict(status='PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),objects=objects,all_generations_fully_read_back=True,
                scope='Public RPE1 WT/mock original SRA run and same-sample pre-existing GEO BigWig plus UCSC assembly conversion chain. No newly calculated individual-level values are included.')
    (stage/'STUDY-REFERENCES.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args();run(a.stage.resolve())
