"""Verify the four published P046 indexed tracks, their complete scores and the source downsampling rule."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
from native_contact_compare import compare, digest

NAMES = {'vRG':69, 'oRG':66, 'Oligo':51, 'Microglia':120}
VIEW = dict(chr='chr11',start=60858809,end=61088944)


def boundary_control(root):
    data=root/'cap-order.bed.gz'
    if not data.exists():
        rows=root/'cap-order.bed'
        with rows.open('w') as out:
            out.write('chr1\t0\t100\tchr2:2-3,100\n')
            for i in range(100001):
                mate = 'invalid' if i in (1,2) else f'chr2:2-3,{i}'
                out.write(f'chr1\t100\t101\t{mate}\n')
            out.write('chr1\t101\t110\tchr2:2-3,200\n')
        with data.open('wb') as out:
            subprocess.run(['bgzip','-c',str(rows)],check=True,stdout=out)
        subprocess.run(['tabix','-p','bed',str(data)],check=True)
    return data


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('jar','node','frontend','refs','work','receipt'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    root=args.work.resolve()
    root.mkdir(exist_ok=True,parents=True)
    dep=args.frontend.resolve()
    assert json.loads((dep/'node_modules/@gmod/tabix/package.json').read_text())['version']=='1.5.2'
    files={'src/dataSources/bed/TabixSource.js':'d10209eaa90a1a81ce34949f4646544f1bc0084e8505ecb2440c9114d1e11af0',
           'src/components/trackConfig/LongRangeTrackConfig.ts':'eb863380c1dc25145230d6ee7eb0b5d1085d18ba6f5240931b9957d28aa020a4',
           'src/util.ts':'2206bfd7efccea50247f0abebfae6dc12bab0425e353ec7a1f78d82a8946bdf8'}
    for name,expected in files.items():
        assert digest(dep/name)==expected
        shutil.copyfile(dep/name,root/Path(name).name)
    jar=args.jar.resolve(); producer=digest(jar)
    dest=root/('indexed-'+producer[:12])
    dest.mkdir()
    targets=[(name,args.refs.resolve()/(name+'_100bp.fastp.60mil.FRIP.2k.2.arcplot.gz'),VIEW) for name in NAMES]
    targets.append(('cap-order',boundary_control(root),dict(chr='chr1',start=100,end=101)))
    results={}
    for name,file,r in targets:
        index=Path(str(file)+'.tbi')
        conf=dest/(name+'.json')
        conf.write_text(json.dumps(dict(kind='indexed',frontend=str(dep),file=str(file),index=str(index),regions=[r])))
        expected=dest/(name+'.tsv')
        proc=subprocess.run([str(args.node.resolve()),str(Path(__file__).with_name('native_contact_oracle.cjs').resolve()),
                             str(root),str(conf),str(expected)],capture_output=True,text=True)
        assert proc.returncode==0,(name,proc.stderr[-2000:])
        native=dest/name
        pos=f'{r["chr"]}:{r["start"]+1}-{r["end"]}'
        proc=subprocess.run(['java','-jar',str(jar),'washu','longrange','--bed',str(file),'--index',str(index),'--genome','hg38',
                             '--region',pos,'--out',str(native)],capture_output=True,text=True)
        assert proc.returncode==0,(name,proc.stderr[-2000:])
        data=compare(expected,native/'contacts.tsv')
        count=sum(1 for _ in subprocess.check_output(['tabix',str(file),pos]).splitlines())
        results[name]=dict(data,query=pos,source_file=file.name,source_sha256=digest(file),tbi_sha256=digest(index),
                           tabix_candidates=count,original_exit=0,packaged_exit=0)
        if name in NAMES:
            assert data['rows']==count==NAMES[name]
        else:
            assert count==100001 and data['rows']==99999
            with expected.open() as f:
                rd=csv.reader(f,delimiter='\t');next(rd);assert float(next(rd)[-1])==0 and float(next(rd)[-1])==3
    receipt=dict(status='PASS',jar_sha256=producer,source_commit='97a18543afb410c8b03785a37bd22c88082a45e9',
                 tabix_module_version='1.5.2',original_sources=files,published_records=sum(NAMES.values()),cases=results,
                 scope='The actual P046 hg38 session has 35 tracks. Four longrange tracks were compared at the deposited viewport. '
                       'The separate engineered high-density case checks original 100000-row selection before malformed mates are discarded.')
    args.receipt.write_text(json.dumps(receipt,indent=2)+'\n')


if __name__=='__main__':
    main()
