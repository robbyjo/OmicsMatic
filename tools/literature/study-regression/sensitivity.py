# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild P137's 50 downsampled responses by matching on Sample, then refit in Java/R."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import json
import sys
from pathlib import Path
import subprocess
from urllib.request import Request, urlopen
from compare import table, require
import study

BASE = 'https://data.mendeley.com/public-api/datasets/cjfmmc95dm/files'
LISTING = BASE+'?folder_id=a5d0fb26-3bec-42b6-9c0c-c0f7d10f2f38&version=2'
HASH = 'def378a2e71b56793cb8068dd437527f9d8c15682644e963b9a1223bdcf11fdc'
TERMS = ['TissueAdenoma','SampleTypeGland','EscapeWeak','EscapeYes']
# Supplementary Fig. 1b (PDF p. 13), left to right. The publication reports
# 42 converging regressions. Its script reads $mu and prints a literal "/42".
FIGURE = {'SampleTypeGland':1,'TissueAdenoma':23,'EscapeWeak':6,'EscapeYes':8}


def get(url):
    with urlopen(Request(url,headers={'User-Agent':'OmicsMatic-study-regression'}),timeout=60) as f:
        return f.read(1024*1024)


def inputs(path,download):
    names = [f'Burden_downsampled.{i}.txt' for i in range(1,51)]
    if download:
        files = {r['filename']:r['content_details'] for r in json.loads(get(LISTING))}
        verify({n:files[n]['sha256_hash'] for n in names})
        for name in names:
            item = files[name]
            if not (path/name).exists():
                url = item['download_url']
                require(url.startswith('https://data.mendeley.com/public-files/datasets/cjfmmc95dm/files/'),url)
                data = get(url)
                require(sha256(data).hexdigest()==item['sha256_hash'],name)
                with (path/name).open('xb') as f:
                    f.write(data)
    verify({n:sha256((path/n).read_bytes()).hexdigest() for n in names})
    return names


def verify(digests):
    values = ''.join(digest+'  '+name+'\n' for name,digest in digests.items())
    require(sha256(values.encode()).hexdigest()==HASH,'Restore all 50 unmodified tables from version 2')


def prepare(base,case,dest):
    d = table(case)
    ds = {row['Sample']:row for row in d}
    require(len(d)==len(ds)==len(base)==495 and set(ds)=={r['Sample'] for r in base},case.name)
    boundaries = 0
    with dest.open('x',encoding='utf8',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=list(base[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        for r in base:
            sub = ds[r['Sample']]
            x,n = int(sub['SNVBurden']),int(sub['TotalSNV'])
            require(0<=x<=n and n>0,case.name)
            boundaries += int(x==0 or x==n)
            writer.writerow(dict(r,PropBurden=x/n))
    return boundaries


def check_figure(actual, expected):
    omitted = set()
    named = {term:[] for term in FIGURE}
    for row in actual:
        i, term = row['replicate'], row['term']
        r = expected[i,term]
        endpoint = int(r['zeros'])+int(r['ones'])>0
        require(endpoint==(row['distribution']=='xbetax'),('Endpoint disagreement',i))
        component = 'mu' if endpoint else 'mean'
        require(r['component']==component,('Unexpected reference component',i))
        lookup = r['named_lookup_p']
        if lookup=='NA':
            require(component=='mean',('Missing mu statistic',i,term))
            omitted.add(i)
        else:
            require(component=='mu' and float(lookup)==float(r['p']),('Lookup disagreement',i,term))
            named[term].append(row['p'])
    require(sorted(omitted)==[4,6,8,11,13,20,24,41],'Recheck coefficient names and betareg version')
    n = len(named[TERMS[0]])
    require(n==42 and all(len(v)==n for v in named.values()),'Inconsistent denominators')
    counts = {term:sum(p<=.05 for p in values) for term,values in named.items()}
    print('WARNING: All 50 reference fits converged. The published $mu lookup omits eight '
          'classical beta fits in betareg 3.2-6. Keep both denominators. See study-regression.md.',
          file=sys.stderr)
    if counts!=FIGURE:
        print('WARNING: The reconstructed counts differ from Supplementary Figure 1b. '
              'Check the published and observed counts in comparison.json.',file=sys.stderr)
    return dict(replicates=n,significant=counts,omitted_replicates=sorted(omitted),
                published_significant=FIGURE,published_replicates=42,matches_figure=counts==FIGURE)


def verify_rejection(folder):
    # Never substitute reference coefficients for a failed Java invocation.
    status = json.loads((folder/'analysis-status.json').read_text(encoding='utf8'))
    warn = (folder/'WARNINGS.md').read_text(encoding='utf8')
    require(status==dict(status='failed',exit_code=2)
            and 'Undefined standard error for (phi)' in warn
            and not any(folder.glob('*.tsv')),'Unexpected failure on replicate 45')
    print('WARNING: Replicate 45 was withheld. Its precision standard error is undefined. '
          'Inspect analysis-45/WARNINGS.md. Only the R reproduction includes this replicate. '
          'Do not interpret its Wald tests.',file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--jar',type=Path,required=True)
    p.add_argument('--fetch',action='store_true',help='Download missing public tables and verify checksums')
    p.add_argument('--workers',type=int,default=1)
    p.add_argument('--java',default='java')
    p.add_argument('--rscript',default='Rscript')
    p.add_argument('--library',type=Path)
    p.add_argument('--reference',type=Path,help='Compare an existing run against sensitivity.R output')
    args = p.parse_args()
    root = args.out.resolve()
    jar = args.jar.resolve(strict=True)
    data = args.input.resolve(strict=True)
    require(args.workers>0,'--workers must be positive')
    study.verify(data,args.fetch)
    names = inputs(data,args.fetch)
    base = table(data/'wgs.txt')
    jar_hash = sha256(jar.read_bytes()).hexdigest()

    def fit(index):
        dest = root/f'analysis-{index}'
        temp = root/f'input-{index}.tsv'
        count = prepare(base,data/names[index-1],temp)
        cmd = [args.java,'-jar',jar,'study-regression','betareg','--input',temp,'--out',dest,
               '--profile','wgs','--boundary','xbetax','--rscript',args.rscript]
        if args.library:
            cmd.extend(['--library',args.library.resolve()])
        run = subprocess.run(cmd,cwd=root,text=True,capture_output=True)
        if run.returncode:
            print('Replicate',index,run.stderr,flush=True)
            return index,run.returncode
        require((dest/'runtime.tsv').exists()==bool(count),f'Wrong family for {index}')
        print('Checked',index,'xbetax' if count else 'beta',count,'endpoints',flush=True)
        return index,0

    withheld = []
    if not args.reference:
        root.mkdir()
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            statuses = dict(pool.map(fit,range(1,51)))
        failed = {i:s for i,s in statuses.items() if s!=0}
        if failed=={45:2}:
            withheld.append(45)
        elif failed:
            print('Incomplete fits. Read each affected WARNINGS.md and retry with a new output directory.',failed)
            raise SystemExit(3 if set(failed.values())=={3} else 2)
    else:
        check = json.loads((root/'inputs.json').read_text(encoding='utf8'))
        require(check['jar']==jar_hash,'Supply the same JAR used for the fits')
        withheld = check['withheld']
        require(withheld in ([],[45]),'Unexpected withheld fits')
    if withheld:
        verify_rejection(root/'analysis-45')
    digest = {}
    for i in range(1,51):
        files = ('WARNINGS.md','analysis-status.json') if i in withheld else ('coefficients.tsv','fit.tsv')
        for path in (f'input-{i}.tsv',*(f'analysis-{i}/{n}' for n in files)):
            f = (root/path).resolve()
            require(f.is_relative_to(root),path)
            digest[path] = sha256(f.read_bytes()).hexdigest()
    if args.reference:
        require(check['files']==digest,'Missing, altered or unexpected inputs or results')
    else:
        with (root/'inputs.json').open('x',encoding='utf8') as f:
            json.dump(dict(jar=jar_hash,files=digest,withheld=withheld),f,indent=2)
            f.write('\n')
    actual = []
    for i in range(1,51):
        if i in withheld:
            continue
        dest = root/f'analysis-{i}'
        family = 'xbetax' if (dest/'runtime.tsv').exists() else 'beta'
        rows = table(dest/'coefficients.tsv')
        coeff = {row['term']:row for row in rows}
        require(len(rows)==len(coeff)==(36 if family=='xbetax' else 35),i)
        model = table(dest/'fit.tsv')
        require(len(model)==1 and model[0]['rows']=='495' and int(model[0]['parameters'])==len(rows),i)
        for term in TERMS:
            r = coeff[term]
            require(r['component']==('mu' if family=='xbetax' else 'mean'),(i,term))
            actual.append(dict(replicate=i,term=term,distribution=family,
                               **{k:float(r[k]) for k in ['estimate','se','z','p']}))
    summary = dict(replicates=50,admitted=50-len(withheld),withheld=withheld,comparisons=len(actual),
                   xbetax=sum(r['distribution']=='xbetax' for r in actual if r['term']==TERMS[0]),
                   significant={term:sum(r['term']==term and r['p']<=.05 for r in actual) for term in TERMS})
    if args.reference:
        require(table(root/'sensitivity.tsv')==[{k:str(v) for k,v in r.items()} for r in actual],
                'The collected estimates differ from the individual fits')
        reference = table(args.reference)
        expected = {(int(r['replicate']),r['term']):r for r in reference}
        require(len(reference)==len(expected)==200,'Require all 200 reference estimates')
        errors = {}
        for row in actual:
            key = (row['replicate'],row['term'])
            r = expected[key]
            require(r['converged']=='TRUE' and r['distribution']==row['distribution'],key)
            require((float(r['p'])<=.05)==(row['p']<=.05),key)
            for field in ['estimate','se','z','p']:
                delta = abs(float(r[field])-row[field])
                require(delta<=1e-6,(key,field,delta))
                errors[field] = max(errors.get(field,0),delta)
        # Reproduce the original selections directly from R, including the
        # numerical diagnostic on 45. Do not add it to the accepted fits.
        require(set(expected)=={(i,t) for i in range(1,51) for t in TERMS},'Wrong reference contrasts')
        source = []
        for (i,term),r in expected.items():
            p = float(r['p'])
            require(r['converged']=='TRUE' and r['distribution'] in ('beta','xbetax') and 0<=p<=1,(i,term))
            source.append(dict(replicate=i,term=term,distribution=r['distribution'],p=p))
        summary.update(max_absolute_errors=errors,reference_sha256=sha256(args.reference.read_bytes()).hexdigest(),
                       reference_converged=50,reference_comparisons=len(source),
                       reference_significant={t:sum(r['term']==t and r['p']<=.05 for r in source) for t in TERMS},
                       named_lookup=check_figure(source,expected))
        file = root/'comparison.json'
    else:
        print('WARNING: Counts in results.json cover admitted fits only. Supplementary Fig. 1b uses 42. '
              'Run sensitivity.R and compare with --reference to inspect the difference.',file=sys.stderr)
        with (root/'sensitivity.tsv').open('x',encoding='utf8',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=list(actual[0]),delimiter='\t',lineterminator='\n')
            writer.writeheader()
            writer.writerows(actual)
        file = root/'results.json'
    with file.open('x',encoding='utf8') as f:
        json.dump(summary,f,indent=2)
        f.write('\n')
    print(summary)


if __name__ == '__main__':
    main()
