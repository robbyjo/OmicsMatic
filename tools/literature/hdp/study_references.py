"""Pin public aggregate HDP references and restore study workspaces from the original publishers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import requests

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from study_mendeley import extract

PREFIX='gs://fhs-data/joehanes/omicsmatic/references/hdp/paper-spectra-v1/'
PMC='https://pmc-oa-opendata.s3.amazonaws.com/'
REPOS={'P036':('oriolpich/normal_tissues_nature_2025','e7bbb9e48c41ddec2a87db557f1d937bfd6d5042'),
       'P146':('Solafsson/somaticPsoriasis','98bd7ff8f1afc777962c4fe411b8e49eb6acf868')}


def sources():
    urls={}
    for n in [4,6,11]:
        name=f'41588_2023_1545_MOESM{n}_ESM.'+('txt' if n==11 else 'xlsx');urls[name]=PMC+'PMC10632143.1/'+name
    files={'P036':{'figure5_2.ipynb':'src/analyses/selection/figure5_2.ipynb',**{n:'src/signatures/'+n for n in
             ['HDP_extractor.R','HDP_postextractor.R','patient_tissue_layer.tsv','COSMIC_v3.4_SBS_GRCh38.nanos.txt']}},
           'P146':{'workspace.RData':'07_signature_extraction/.RData',**{n:'07_signature_extraction/'+n for n in
             ['00_hdp_preparation.r','01_hdp_posterior_sampling_worker.r','02_plot_hdp_diagnostics_and_results.r','03_analyze_signature_burden.r','run_hdp_posterior_sampling.sh']}}}
    for pid,items in files.items():
        repository,version=REPOS[pid]
        for key,value in items.items():urls[pid+'-'+key]=f'https://raw.githubusercontent.com/{repository}/{version}/{value}'
    return urls


def check(path,row):
    assert path.stat().st_size==row['bytes'] and sha256(path.read_bytes()).hexdigest()==row['sha256'],path.name


def main():
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('--refs',type=Path,required=True)
    m=a.add_mutually_exclusive_group(required=True);m.add_argument('--archive',type=Path);m.add_argument('--restore',type=Path)
    opt=a.parse_args();refs=opt.refs;refs.mkdir(mode=0o700,exist_ok=True,parents=True)
    if opt.restore:
        receipt=json.loads(opt.restore.read_bytes())
        for row in receipt['objects']+receipt['publisher_objects']:
            dst=refs/row['name']
            if not dst.exists():
                if 'uri' in row:subprocess.run(['gcloud','storage','cp',row['uri']+'#'+row['generation'],str(dst)],check=True)
                elif 'member' in row:extract(refs)
                else:
                    resp=requests.get(row['source'],timeout=180);resp.raise_for_status();dst.write_bytes(resp.content)
            check(dst,row)
        return
    urls=sources();ms=json.loads((refs/'P146-mendeley-sources.json').read_bytes());by_name={x['name']:x for x in ms['objects']}
    def metadata(name,url):
        path=refs/name
        return dict(name=name,source=url,bytes=path.stat().st_size,sha256=sha256(path.read_bytes()).hexdigest())
    ed2='41588_2023_1545_MOESM10_ESM.txt';signature='PUVA_signature_hdp_component.txt'
    def mirror(name):
        row=metadata(name,PMC+'PMC10632143.1/'+name if name==ed2 else ms['url']);
        if name==signature:row['member']=by_name[name]['member'];check(refs/name,by_name[name])
        return mirror_original(refs/name,name,row,PREFIX)
    with ThreadPoolExecutor(max_workers=2) as pool:objects=list(pool.map(mirror,[ed2,signature]))
    name='41586_2025_9792_MOESM3_ESM.xlsx';row=metadata(name,PMC+'PMC13190248.1/'+name)
    uri='gs://fhs-data/joehanes/omicsmatic/references/nanoseq/study-v1/P036-MOESM3.xlsx';generation='1796563146977084'
    assert row['sha256']=='1bca995a52ded01414849fc9190a1af68a1c558d5c99e0a4f9a083ac8c63f854'
    received=subprocess.check_output(['gcloud','storage','cat',uri+'#'+generation]);assert len(received)==row['bytes'] and sha256(received).hexdigest()==row['sha256']
    objects.append(dict(**row,uri=uri,generation=generation,full_generation_readback_verified=True,reused=True,restore=['gcloud','storage','cp',uri+'#'+generation,name]))
    original=[metadata(n,u) for n,u in urls.items()];name='clone_mutation_burden_pruned_maxVAF03.txt';original.append(dict(**by_name[name],source=ms['url']))
    result=dict(status='PASS',schema_version=1,objects=objects,gcs_bytes=sum(o['bytes'] for o in objects),publisher_objects=original,
                mendeley=ms,retention='Individual records, original posterior workspace and the named study-code inputs can be restored privately from their source. Aggregates and the existing P036 pin have generation-bound readback.')
    with opt.archive.open('x') as out:out.write(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
