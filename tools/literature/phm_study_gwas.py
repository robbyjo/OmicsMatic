"""Verify PHM GWAS preparation on immutable GO and GWAS Catalog summary extracts."""
import argparse
import ast
import csv
import hashlib
import inspect
import json
import logging
import math
import subprocess
from functools import wraps
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import scipy.stats


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_oracle(refs):
    """Load the two upstream source files' unchanged numerical functions without unrelated BioMart I/O."""
    env = dict(np=np, pd=pd, sp=scipy, logging=logging, inspect=inspect, wraps=wraps)
    for name, checksum, names in (
        ("util.py", "99ce038618c0d61d3387c6d626cfb6a08801dd4e3f0c3c4438e7defafac246b4", {"add_logger"}),
        ("check_summ_stat.py", "9f2262aecbad6547c3f29790201192c67d88069e9ea179d72db4caa2582c379f",
         {"fix_odds_ratio_to_beta","fix_CI_and_beta_to_SE","fix_pvalue_and_beta_to_SE"}),
    ):
        file = refs / name
        if digest(file) != checksum:
            raise ValueError("Upstream source checksum changed: " + name)
        tree = ast.parse(file.read_text())
        functions = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
        if {n.name for n in functions} != names:
            raise ValueError("Source function inventory changed")
        exec(compile(ast.Module(body=functions,type_ignores=[]),str(file),"exec"),env)
    return env


def read(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def invoke(jar, path, out, fmt, build, method):
    args = ["java","-jar",str(jar),"phm","prepare-gwas","--input",str(path),"--format",fmt,
            "--build",build,"--sort","true","--invalid","skip","--out",str(out),"--no-log","--no-config"]
    if method is not None:
        args += ["--se-method",method]
    subprocess.run(args,check=True,stdout=subprocess.DEVNULL)


def compare(source, cols, expected_beta, expected_se, output):
    fields = read(output/"gwas.tsv")
    expected = []
    for index,r in enumerate(source):
        c, p, marker, other, effect = [r[key] for key in cols]
        beta, se = expected_beta[index], expected_se[index]
        if not math.isfinite(beta) or not math.isfinite(se) or se <= 0:
            continue
        expected.append((int(c),int(p),index,marker,other.upper(),effect.upper(),beta,se))
    expected.sort(key=lambda x:x[:3])
    assert len(fields)==len(expected) and len(read(output/"rejected.tsv"))==len(source)-len(expected)
    diffs = [0.,0.]
    for observed,(c,p,i,marker,other,effect,beta,se) in zip(fields,expected):
        assert (int(observed['chrom']),int(observed['pos']),observed['variant'],
                observed['other_allele'],observed['effect_allele'],observed['other_effect_id']) == (
                c,p,marker,other,effect,f"{c}:{p}:{other}:{effect}")
        for j,key,want in [(0,'beta',beta),(1,'se',se)]:
            got=float(observed[key]); assert math.isclose(got,want,rel_tol=1e-11,abs_tol=1e-14),(marker,key,got,want)
            diffs[j]=max(diffs[j],abs(got-want))
    return dict(input_rows=len(source),kept=len(fields),rejected=len(source)-len(fields),
                distinct_chromosomes=len({v[0] for v in expected}),negative_beta=sum(float(v[6])<0 for v in expected),
                max_abs_beta_diff=diffs[0],max_abs_se_diff=diffs[1],gwas_tsv_sha256=digest(output/"gwas.tsv"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("refs","jar","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--jar-sha256",required=True)
    args=parser.parse_args()
    if digest(args.jar)!=args.jar_sha256:
        raise ValueError("Unexpected package")
    args.out.mkdir(exist_ok=False,parents=True)
    oracle=source_oracle(args.refs)
    result=dict(jar_sha256=args.jar_sha256,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,cases={})
    all_portal_rows=[]
    for file in sorted(args.refs.glob("R035-*.tsv")):
        source=read(file)
        all_portal_rows.extend(source)
        frame=pd.DataFrame({col:[float(x[src]) for x in source] for col,src in
                [('hm_odds_ratio','OR'),('hm_ci_upper','OR_U95'),('p_value','P')]})
        frame=oracle['fix_odds_ratio_to_beta'](frame)
        beta=frame.hm_beta.to_numpy(copy=True)
        up=oracle['fix_CI_and_beta_to_SE'](frame.copy()).standard_error.to_numpy()
        wp=np.array([(np.log(float(x['OR_U95']))-np.log(float(x['OR_L95'])))/3.92 for x in source])
        pv=oracle['fix_pvalue_and_beta_to_SE'](frame.copy()).standard_error.to_numpy()
        cases={}
        for key,se in [('primary',up),('ci-width',wp),('beta-p',pv)]:
            out=args.out/(file.stem+'-'+key)
            invoke(args.jar,file,out,'go2025','GRCh37',None if key=='primary' else key)
            cases[key]=compare(source,('CHR','POS','CPTID','NEA','EA'),beta,se,out)
        cases['source_ci_vs_width']={}
        for name,mask in [('protective',beta<0),('risk',beta>0)]:
            valid=mask & (wp>0) & np.isfinite(up) & (up>0)
            ratio=up[valid]/wp[valid]
            cases['source_ci_vs_width'][name]=dict(n=int(sum(valid)),median_se_ratio=float(np.median(ratio)),
                    min_se_ratio=float(min(ratio)),max_se_ratio=float(max(ratio)),
                    outside_twofold=int(np.sum((ratio<.5)|(ratio>2))))
        result['cases'][file.stem]=cases

    file=args.refs/'R021-knee.tsv';source=read(file)
    beta=np.array([float(x['EffectSize.Beta']) for x in source])
    frame=pd.DataFrame(dict(hm_beta=beta,p_value=[float(x['Pvalue']) for x in source]))
    with np.errstate(divide='ignore',invalid='ignore'):
        se=oracle['fix_pvalue_and_beta_to_SE'](frame).standard_error.to_numpy()
    out=args.out/'R021-knee';invoke(args.jar,file,out,'boer2021','GRCh37',None)
    result['cases'][file.stem]=compare(source,('Chromosome','Position','SNPID','AlternateAllele','EffectAllele'),beta,se,out)

    file=args.refs/'R021-alpha-angle.tsv';source=read(file)
    cols=('chromosome','base_pair_location','variant_id','other_allele','effect_allele')
    converted=args.out/'curated.tsv'
    with converted.open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(['chrom','pos','variant','other_allele','effect_allele','beta','se'])
        for r in source:
            writer.writerow([r[k] for k in (*cols,'beta','standard_error')])
    out=args.out/'R021-alpha-angle';invoke(args.jar,converted,out,'canonical','GRCh38',None)
    result['cases'][file.stem]=compare(source,cols,[float(x['beta']) for x in source],
                                      [float(x['standard_error']) for x in source],out)
    panel=pd.DataFrame(all_portal_rows)
    beta=np.log(panel.OR.astype(float).to_numpy())
    upper=np.log(panel.OR_U95.astype(float).to_numpy())
    lower=np.log(panel.OR_L95.astype(float).to_numpy())
    ratio=(np.abs(upper-np.abs(beta))/1.96)/((upper-lower)/3.92)
    combined={}
    for key,flag in [('protective',beta<0),('risk',beta>0),('zero',beta==0)]:
        values=ratio[flag]
        combined[key]=dict(n=len(values),outside_twofold=int(sum((values>2)|(values<.5))),
                median=float(np.median(values)) if len(values) else None,
                min=float(min(values)) if len(values) else None,max=float(max(values)) if len(values) else None)
    alleles=panel.CPTID.str.split('_')
    combined['EA_matches_CPTID_REF']=int(sum(panel.EA.str.upper()==alleles.str[1]))
    combined['EA_matches_CPTID_ALT']=int(sum(panel.EA.str.upper()==alleles.str[2]))
    result['R035_combined']=combined
    (args.out/'comparison.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
