#!/usr/bin/env python3
"""Check released human fraction tables and invalid/missing licensed prerequisites.

The executable is never launched. The child receives an environment cleared of CIBERSORTx
credentials. All results published by this verifier are aggregate counts and discrepancies.
"""
import argparse
import csv
import hashlib
import json
import os
import pathlib
import statistics
import subprocess

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def rows(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",required=True,type=pathlib.Path); p.add_argument("--sha256",required=True)
    p.add_argument("--refs",required=True,type=pathlib.Path); p.add_argument("--work",required=True,type=pathlib.Path)
    p.add_argument("--output",required=True,type=pathlib.Path)
    p.add_argument("--bulk-csv",required=True,type=pathlib.Path,help="Released omnideconv bulk_small.csv matching the PBMC result")
    p.add_argument("--reference",required=True,type=pathlib.Path,help="Published or independently prepared human gene-by-phenotype expression reference")
    a=p.parse_args()
    assert sha(a.jar)==a.sha256
    work=a.work.resolve()
    work.mkdir(parents=True,exist_ok=False)
    refs=a.refs.resolve()
    lung=refs/"lung-fractions.tsv"
    pbmc=refs/"pbmc-fractions.tsv"
    signature=refs/"pbmc-signature.tsv"
    assert sha(lung)=="374a541b293d97d1e2d39da8cb5a9925e8d7ce8f51735a138086f7aa84f3a99e"
    assert sha(pbmc)=="7bf3ac533ea9ba7a5b538dcea4a9034708df0383f1fa845d43f24bc7e94f6ae2"
    env={k:v for k,v in os.environ.items() if 'CIBERSORTX' not in k.upper()}
    def run(name,op,flags,code=0):
        dest=work/name
        cmd=["java","-jar",str(a.jar.resolve()),"cibersortx",op,*map(str,flags),"--out",str(dest)]
        process=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120)
        assert process.returncode==code,(name,process.returncode,process.stdout.decode("utf-8","replace")[-700:])
        status=json.loads((dest/"analysis-status.json").read_text())
        assert status["exit_code"]==code
        return dest

    published=[]
    for label,source,counts in [('first-party-lung',lung,(250,12)),('released-pbmc',pbmc,(8,3))]:
        r=run(label,'summarize-fractions',['--fractions',source])
        truth=rows(source)
        assert rows(r/'fractions.tsv')==truth
        types=[t for t in truth[0][1:] if t not in ('Correlation','RMSE','P-value')]
        assert counts==(len(truth)-1,len(types))
        observed=table(r/'group-summary.tsv')
        errors=[]
        for cell,summary in zip(types,observed,strict=True):
            ix=truth[0].index(cell)
            values=[float(row[ix]) for row in truth[1:]]
            assert summary["cell_type"]==cell and int(summary["n"])==len(values)
            for key,fn in [('mean',statistics.mean),('median',statistics.median),('sd',statistics.stdev),('min',min),('max',max)]:
                errors.append(abs(fn(values)-float(summary[key])))
        audit=table(r/'mixtures.tsv')
        assert all(row["status"]=="retained" for row in audit)
        if label=='released-pbmc':
            assert all(float(row["p_value"])==9999 and '9999' in row['p_value_status'] for row in audit)
        assert max(errors,default=0)<1e-12
        published.append(dict(name=label,mixtures=counts[0],cell_types=counts[1],original_abundances_exact=counts[0]*counts[1],
            original_fit_fields_exact=counts[0]*(len(truth[0])-1-counts[1]),summary_statistics=len(errors),max_absolute_summary_error=max(errors)))
    filtered=run('filtered-pbmc','summarize-fractions',['--fractions',pbmc,'--p-below','0.05'])
    assert len(rows(filtered/'fractions.tsv'))==1
    assert all(r['status']=='missing_p_value' for r in table(filtered/'mixtures.tsv'))

    mix=work/'published-mixture.tsv'
    with a.bulk_csv.open(newline='') as incoming, mix.open('w',newline='') as outgoing:
        reader=csv.reader(incoming); out=csv.writer(outgoing,delimiter='\t',lineterminator='\n')
        first=next(reader)
        assert first[1:]==[r[0] for r in rows(pbmc)[1:]]
        out.writerow(['Gene',*first[1:]])
        out.writerows(reader)
    common=['--mixture',mix,'--signature',signature]
    batch=common+['--source-geps',a.reference,'--mode','B','--permutations','100']
    probes=[]
    for name,op,flags,code in [
        ('unavailable-fractions','fractions-original',common,3),
        ('unavailable-b-mode','fractions-original',batch,3),
        ('unavailable-signature','signature-original',['--reference',a.reference],3),
        ('negative-permutations','fractions-original',common+['--permutations','-1'],2),
        ('invalid-b-mode','fractions-original',common+['--mode','X'],2),
        ('invalid-signature-range','signature-original',['--reference',a.reference,'--min-genes',700,'--max-genes',500],2),
        ('missing-local-sif','fractions-original',common+['--engine','singularity','--sif',work/'uninstalled.sif','--sif-sha256','0'*64],3)]:
        dest=run(name,op,flags,code)
        assert not any((dest/n).exists() for n in ['fractions.tsv','signature.tsv'])
        warning=(dest/'WARNINGS.md').read_text()
        assert ('SKIP3' if code==3 else 'FAIL2') in warning
        if name.startswith('unavailable'): assert 'CIBERSORTX_TOKEN' in warning
        probes.append(dict(name=name,exit_code=code,scientific_outputs=0))
    receipt={"schema":1,"producer_sha256":a.sha256,"status":"PASS published-output reuse and prerequisite diagnostics",
        "published_results":published,"uncomputed_permutation_filter":{"sentinel":9999,"excluded":8,"retained":0},
        "licensed_engine_executions":0,"licensed_original_status":"SKIP3 per user direction",
        "prerequisite_and_invalid_input_checks":probes}
    a.output.write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    main()
