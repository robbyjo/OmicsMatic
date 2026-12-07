"""Compare the two matched Human Origins ascertainment columns in Patterson et al. Table 5."""
import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

PDF_SHA = '5f45c338c596fd9e6c0c621e9e673672e756d9a5885405d6682d1f1d2e48e8e9'
ALIASES = {'Bantu-SA': 'BantuSouthAfrica', 'Bantu-Kenya': 'BantuKenya',
           'Biaka': 'BiakaPygmy', 'Mbuti': 'MbutiPygmy'}


def published_population_counts(data):
    """Independently verify the 53 source population sizes using the original supplement."""
    import pypdf
    path = data / 'Patterson_Ancient Admixture_supp_2012.pdf'
    if hashlib.sha256(path.read_bytes()).hexdigest() != '9de7ba2eb9397782b27971575c58898be5137907683e525a5fea09a4e3255a48':
        raise ValueError('Unexpected supplemental table PDF')
    pages = (' '.join(page.extract_text(extraction_mode='layout').split()) for page in pypdf.PdfReader(path).pages)
    page = next(text for text in pages if 'Number of CEPH-H' in text and 'BantuKenya' in text)
    cells = page.split('Number of CEPH-H', 1)[1].split('* Indicates', 1)[0]
    cells = cells.replace('Ma ya','Maya').replace('P ima','Pima')
    pattern = r'([\w-]+)\*? (?:Africa|West Eurasia|East Asia|South Asia|Oceania|America) (\d+) (\d+)'
    reported = {ALIASES.get(name,name):int(count) for name, _, count in re.findall(pattern,cells)}
    counts = Counter(row.split()[-1] for row in (data/'allmap.ind').read_text().splitlines())
    if len(reported) != 53 or sum(reported.values()) != 828:
        raise ValueError('Unexpected Table 8 dimensions')
    for name, count in reported.items():
        if counts[name] + counts[name+'_discover'] != count:
            raise ValueError('Different Table 8 head count for '+name)
    return dict(published_populations=53,published_people=828,all_53_population_sizes_equal=True,
                ind_file_rows=sum(counts.values()),additional_reference_rows=sum(
                    n for key,n in counts.items() if key.removesuffix('_discover') not in reported),
                separately_labeled_discovery_people=sum(n for key,n in counts.items() if key.endswith('_discover')),
                note='Discovery labels were folded for this head count only. Source labels were untouched for qp3Pop.')


def published_rows(pdf):
    # This specific PDF's font encodes a printed minus as '2' in pypdf 5.9.0.
    import pypdf
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError('Unexpected publisher PDF')
    text = [' '.join(line.split()) for page in pypdf.PdfReader(pdf).pages[:20]
            for line in page.extract_text(extraction_mode='layout').splitlines()]
    start = text.index('Table 5 Three-population test in HGDP')
    rows = []
    for line in text[start + 1:]:
        if line.startswith('This table only'): break
        words = line.split()
        if len(words) >= 9 and re.fullmatch(r'20\.\d{4}', words[3]):
            if not all(re.fullmatch(r'2\d+\.\d+', x) for x in words[7:9]):
                raise ValueError('Unexpected printed Z-score encoding')
            key = tuple(ALIASES.get(x, x) for x in words[:3])
            rows.append((key, -float(words[7][1:]), -float(words[8][1:])))
    if len(rows) != 29 or rows[0][1:] != (-46.08, -42.31):
        raise ValueError('Unexpected table structure')
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('pdf', 'runtime', 'data', 'out'):
        p.add_argument('--' + key, type=Path, required=True)
    p.add_argument('--release', default='7.0.1')
    p.add_argument('--jar', type=Path)
    p.add_argument('--sha256')
    p.add_argument('--java', default='java')
    args = p.parse_args()
    if args.jar and hashlib.file_digest(args.jar.open('rb'), 'sha256').hexdigest() != args.sha256:
        p.error('Input jar differs from required checksum')
    work = args.out.resolve()
    work.mkdir(parents=True, exist_ok=False)
    rows = published_rows(args.pdf)
    pops = work / 'triplets.txt'
    pops.write_text(''.join(' '.join(labels)+'\n' for labels, _, _ in rows))
    cases = {}
    for panel, column, label in [('panel4', 1, 'San'), ('panel2', 2, 'Han')]:
        matrix = args.data.resolve()
        ind = matrix / (panel + '.ind')
        labels = {line.split()[-1] for line in ind.read_text().splitlines() if line.strip()}
        if set(v for k, _, _ in rows for v in k) - labels: raise ValueError('Unknown source population')
        files = {k:matrix / (panel+'.'+v) for k,v in [('genotypename','geno'),('snpname','snp'),('indivname','ind')]}
        files['popfilename'] = pops
        output = work / panel
        output.mkdir()
        if args.jar:
            cmd = [args.java,'-jar',str(args.jar.resolve()),'admixtools','qp3pop-original','--release',args.release,
                   '--runtime-dir',str(args.runtime.resolve()),'--geno',str(files['genotypename']),'--snp',str(files['snpname']),
                   '--ind',str(ind),'--populations',str(pops),'--out',str(output / 'package')]
        else:
            par = output / 'parameters'
            par.write_text(''.join(f'{k}: {v}\n' for k,v in files.items()))
            cmd = [str(args.runtime.resolve() / 'qp3Pop'), '-p', str(par)]
        with (output / 'report.txt').open('wb') as out:
            subprocess.run(cmd,stdout=out,stderr=subprocess.STDOUT,cwd=output,check=True,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',LC_ALL='C'))
        report = output / ('package/report.txt' if args.jar else 'report.txt')
        observed = [line.split() for line in report.read_text().splitlines() if line.lstrip().startswith('result:')]
        if [tuple(v[1:4]) for v in observed] != [v[0] for v in rows]: raise ValueError('Unmatched paper triplet')
        scores = [float(v[-2]) for v in observed]
        changes = [s - row[column] for s,row in zip(scores,rows)]
        cases[label] = {'rows':len(scores),'snps_in_published_demo_panel':len(files['snpname'].read_text().splitlines()),
                        'within_printed_rounding_including_ties':sum(abs(e)<=0.005000001 for e in changes),
                        'same_sign':sum(s*row[column]>0 for s,row in zip(scores,rows)),
                        'same_below_minus_four':sum((s < -4) == (row[column] < -4) for s,row in zip(scores,rows)),
                        'maximum_absolute_z_difference':max(map(abs,changes)),
                        'mean_absolute_z_difference':sum(map(abs,changes))/len(changes),
                        'pairs':[dict(source1=row[0][0],source2=row[0][1],target=row[0][2],
                                      published_z=row[column],recomputed_z=s)
                                 for row,s in zip(rows,scores)]}
    (work/'paper.json').write_text(json.dumps(cases,indent=2)+'\n')


if __name__ == '__main__':
    main()
