"""Pin authors' source trees, inspect analysis scripts and record where the released workflow begins."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import re
import time
import urllib.request
from urllib.parse import quote

PROJECTS = {'P056':'fcLourenco/ENU_mutagenesis_decay_driver_mutations','P082':'amleppa/scNOVA-CITE_paper','P146':'Solafsson/somaticPsoriasis'}
PROGRAM = re.compile(r'biobambam|bamadapterfind|bamadapterclip|bamsormadup|bamstreamingmarkduplicates|bammarkduplicates',re.I)
EXTENSIONS = {'.r','.rmd','.rscript','.py','.sh','.pl','.md','.yaml','.yml','.ipynb','.wdl','.nf','.cwl','.smk','.toml','.config'}
PINS = {'P056':'2dddfc4f3da6a553f26e5d65b44784e394f89aef','P082':'34dba322b1be72b40ca4c0e76fe31fada5668f66','P146':'98bd7ff8f1afc777962c4fe411b8e49eb6acf868'}


def get(url):
    for attempt in range(4):
        try:
            request=urllib.request.Request(url,headers={'User-Agent':'OmicsMatic public study source provenance'})
            with urllib.request.urlopen(request,timeout=35) as f:return f.read()
        except OSError:
            if attempt==3:raise
            time.sleep(attempt+1)


def inspect(item):
    pid,repo=item
    selected=PINS.get(pid,'HEAD')
    commit=json.loads(get(f'https://api.github.com/repos/{repo}/commits/{selected}'))['sha']
    tree=json.loads(get(f'https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1'))
    assert not tree.get('truncated'),repo
    blobs=[f for f in tree['tree'] if f['type']=='blob']
    reviewed=[f for f in blobs if Path(f['path']).suffix.lower() in EXTENSIONS or Path(f['path']).name.lower() in {'makefile','snakefile'}]
    def read(f):
        path=f['path']
        data=get(f'https://raw.githubusercontent.com/{repo}/{commit}/'+quote(path,safe='/'))
        assert len(data)==f['size'] and hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()==f['sha']
        txt=data.decode('utf-8',errors='replace')
        if path.endswith('.ipynb'):
            book=json.loads(txt); txt='\n'.join(''.join(c.get('source',[])) for c in book.get('cells',[]))
        names=sorted({v.group().lower() for v in PROGRAM.finditer(txt)})
        return dict(path=path,blob=f['sha'],bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),tools_named=names,
                    workflow_evidence=[line[:250] for line in txt.splitlines() if pid=='P056' and 'readme_variant_calling' in path and re.search('stitche|[.]bam|[.]cram',line,re.I)][:8])
    with concurrent.futures.ThreadPoolExecutor(6) as pool:files=list(pool.map(read,reviewed))
    return dict(repository=repo,commit=commit,files_in_tree=len(blobs),all_script_or_readme_paths_checked=len(files),
                matching_paths=[f['path'] for f in files if f['tools_named']],reviewed_files=files)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);args=p.parse_args()
    with concurrent.futures.ThreadPoolExecutor(3) as pool:all_results=dict(zip(PROJECTS,pool.map(inspect,PROJECTS.items())))
    args.out.write_text(json.dumps(dict(status='PASS',papers=all_results),indent=2)+'\n')
