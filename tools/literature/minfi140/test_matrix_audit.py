# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Contract checks for complete-table admission and marker/integrity rejection."""
import argparse
import json
from pathlib import Path
import shutil
import struct
import subprocess


def check(args):
    args.out.mkdir(); fixture=args.out/'valid'; fixture.mkdir()
    (fixture/'PROFILE.txt').write_text('noob\n',encoding='ascii')
    (fixture/'samples.tsv').write_text('sample_id\tbasename\nS1\tS1\n',encoding='utf8')
    # Literal independently known accessor values; the 3rd element is an R NA.
    na=struct.pack('<Q',0x7ff00000000007a2)
    values={'raw-red':[100.,200.,300.],'raw-green':[110.,210.,310.],
      'raw-meth':[4.,1.,na],'raw-unmeth':[1.,0.,1.],'detection-p':[.01,.02,na],
      'meth':[4.,1.,na],'unmeth':[1.,0.,1.],'beta':[.8,1.,na],
      'm-value':[2.,float('inf'),na],'copy-number':[2.321928094887362,0.,na]}
    for name, numbers in values.items():
        path=fixture/'assays'/name;path.mkdir(parents=True)
        (path/'rows.txt').write_text('A\nB\nC\n',encoding='utf8');(path/'columns.txt').write_text('S1\n',encoding='utf8')
        (path/'values.f64le').write_bytes(b''.join(v if isinstance(v,bytes) else struct.pack('<d',v) for v in numbers))
    command=[args.java,'-cp',args.classpath,'org.jlinalg.omics.methylation.MinfiMatrixAudit']
    cases={}
    def run(name,path,success):
        p=subprocess.run(command+[str(path)],capture_output=True,text=True,timeout=30)
        assert (p.returncode==0)==success,(name,p.stdout,p.stderr)
        cases[name]=dict(exit=p.returncode,stdout=p.stdout,stderr=p.stderr)
    run('complete-valid-with-NA-and-infinity',fixture,True)
    for name in ['wrong-accessor','truncated-assay','duplicate-probe','sample-order','NA-became-NaN','missing-assay','removed-MethylSet-assays']:
        path=args.out/name;shutil.copytree(fixture,path)
        beta=path/'assays/beta/values.f64le'
        if name=='wrong-accessor':beta.write_bytes(struct.pack('<d',.7)+beta.read_bytes()[8:])
        elif name=='truncated-assay':beta.write_bytes(beta.read_bytes()[:-1])
        elif name=='duplicate-probe':(path/'assays/beta/rows.txt').write_text('A\nB\nB\n',encoding='utf8')
        elif name=='sample-order':(path/'assays/beta/columns.txt').write_text('OTHER\n',encoding='utf8')
        elif name=='NA-became-NaN':beta.write_bytes(beta.read_bytes()[:16]+struct.pack('<Q',0x7ff8000000000000))
        elif name=='missing-assay':shutil.rmtree(path/'assays/copy-number')
        elif name=='removed-MethylSet-assays':
            shutil.rmtree(path/'assays/meth');shutil.rmtree(path/'assays/unmeth')
        run(name,path,False)
    for profile in ['quantile','funnorm']:
        path=args.out/('valid-'+profile);shutil.copytree(fixture,path)
        shutil.rmtree(path/'assays/meth');shutil.rmtree(path/'assays/unmeth')
        (path/'PROFILE.txt').write_text(profile+'\n',encoding='ascii')
        if profile=='quantile':
            beta=path/'assays/beta/values.f64le';beta.write_bytes(beta.read_bytes()[:8]+struct.pack('<Q',0x7ff8000000000000)+na)
        run('complete-valid-'+profile+'-stored-assay',path,True)
        broken=args.out/('wrong-'+profile+'-derived-assay');shutil.copytree(path,broken)
        target=broken/'assays'/('beta' if profile=='quantile' else 'm-value')/'values.f64le'
        target.write_bytes(struct.pack('<d',.7 if profile=='quantile' else 3.)+target.read_bytes()[8:])
        run('wrong-'+profile+'-derived-assay',broken,False)
    (args.out/'RESULTS.json').write_text(json.dumps(cases,indent=2)+'\n',encoding='utf8')
    print('PASS 3 complete native audits and 9 explicit malformed/changed assay rejections')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--java',default='java');parser.add_argument('--classpath',required=True)
    parser.add_argument('--out',type=Path,required=True);check(parser.parse_args())
