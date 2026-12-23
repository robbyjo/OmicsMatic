# SPDX-License-Identifier: GPL-3.0-or-later
"""Test the original P183 scripts unmodified, the Java command and the workbook tables."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
from audit import audit, require
from example import generate

ORIGINAL = {
    'Q': '412889d3c6270a357bebf34c86d4e86671fc88f1e543b36f7d9ce23eef66a01b',
    'CC': '39e91ea069fcce51212277b900e8541e0138bae6f942215861674d9480bff97e',
}


def read(path):
    with path.open(encoding='utf8', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def large(source, target):
    # Exercise both the 10,000 and 100,000 variant prior adjustments of newer versions.
    data = list(read(source))
    with target.open('x', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, delimiter='\t', lineterminator='\n', fieldnames=list(data[0]))
        w.writeheader()
        for j in range(100001):
            r = dict(data[j % len(data)], SNP=f'v{j}', Probe='large', Gene='G', Probe_bp='81000',
                     BP=str(50000+j), b=str((j % 21-9)*0.01), beta2=str((j % 12-3)*0.005),
                     p='0.2' if j else '0.09', p2='0.3' if j else '0.07')
            w.writerow(r)
        # The original R script loses the matrix shape on a single probe.
        for r in data[:18:6]:
            w.writerow(r)


def check_summary(java, original):
    calc, ref = list(read(java)), list(read(original))
    require(calc and len(calc) == len(ref), 'Incomplete probe summary')
    error = 0
    for i, (a,b) in enumerate(zip(calc,ref), 1):
        require(list(a) == list(b), 'Column names or order')
        for k in a:
            if k.startswith('PP.') or k.endswith('_p'):
                x, y = float(a[k]), float(b[k])
                require(math.isfinite(x) and math.isfinite(y) and
                        math.isclose(x,y,rel_tol=1e-10,abs_tol=1e-11 if k.startswith('PP.') else 0),
                        f'probe {i} {k} {x} vs {y}')
                if k.startswith('PP.'):
                    error = max(error,abs(x-y))
            else:
                require(a[k] == b[k], f'probe {i} {k}')
        require((float(a['PP.H4.abf']) > .8) == (float(b['PP.H4.abf']) > .8), 'H4 boundary')
    return dict(probes=len(calc), fields=len(calc)*len(calc[0]), max_abs_pp_error=error)


def details(source, dest, cc, scalar):
    groups = {}
    for line,r in enumerate(read(source),2):
        groups.setdefault(r['Probe'],[]).append((line,r))
    values = iter(read(dest / 'variants.tsv'))
    metadata = list(read(dest / 'probes.tsv'))
    require(list(groups) == [r['probe_id'] for r in metadata], 'Probe order')
    checked = 0
    for group,record in zip(groups.values(),metadata):
        variable = not scalar
        scalar = scalar or float(group[0][1]['N2'])
        require(float(record['gwas_n']) == scalar and record['mode'] ==
                ('RAW' if cc else 'ROW_N2' if variable else 'FIXED'), 'Incorrect N carryover')
        mass = 0
        for line,r in group:
            v = next(values)
            n = float(r['N2']) if variable else scalar
            freq = float(r['Freq'])
            require(int(v['input_row']) == line and v['probe_id'] == r['Probe'] and v['snp'] == r['SNP']
                    and float(v['gwas_n']) == n and float(v['maf']) == min(freq, 1-freq), 'Mismatched pair')
            for key,b,se,size in [('qtl','b','se',2865),('gwas','beta2','se2',n)]:
                z = float(r[b])/float(r[se])
                variance = float(r[se])**2 if cc else 1/(2*freq*(1-freq)*(size+z*z))
                sd = 0.2 if cc and key == 'gwas' else 0.15 * float(record[key+'_sd'])
                shrink = sd**2/(sd**2 + variance)
                logbf = (math.log(1-shrink)+shrink*z*z)/2
                for name,x in [('varbeta',variance),('z',z),('log_abf',logbf)]:
                    require(math.isclose(float(v[name+'_'+key]), x, rel_tol=1e-11, abs_tol=1e-13),
                            f'row {line} {key} {name}')
            mass += float(v['snp_pp_h4'])
            checked += 1
        require(abs(mass-1)<1e-9, 'Conditional mass')
    require(next(values,None) is None, 'Unexpected paired rows')
    return checked


def verify(args):
    root = args.out.resolve()
    root.mkdir(parents=True)
    sample = root/'example.tsv'
    generate(sample)
    scripts = {k:args.scripts.resolve()/f'ColocAnalysis{k}.R' for k in ORIGINAL}
    for key,p in scripts.items():
        require(hashlib.sha256(p.read_bytes()).hexdigest() == ORIGINAL[key], f'Restore {p.name}')

    def run(command, env=None):
        return subprocess.run(command,cwd=root,env=env,capture_output=True,text=True,errors='replace',timeout=360)

    def r_env(path,version):
        env = dict(os.environ, R_LIBS_USER=str(path.resolve())+os.pathsep+str(args.library.resolve()),
                   LC_ALL='C',LANG='C')
        chk = run([args.rscript,'--vanilla','-e','cat(as.character(packageVersion("coloc")))'],env)
        require(chk.returncode==0 and chk.stdout.strip()==version, 'Need coloc '+version)
        return env

    def java(path, name, source, *options, status=0):
        d = root/name
        cmd = [args.java,'-jar',args.jar.resolve(),'study-stats','brain-coloc','--source',source,
               '--input',path,'--out',d,'--no-config','--no-log',*options]
        p = run(cmd)
        require(p.returncode == status, (p.stdout+p.stderr)[-1200:])
        warnings = (d/'WARNINGS.md').read_text(encoding='utf8')
        if status:
            require(('SKIP3' if status==3 else 'FAIL2') in warnings and not list(d.glob('*.tsv')), name)
        return d

    legacy = r_env(args.legacy,'5.1.0')
    recent = r_env(args.library,'5.2.3')
    cases = {}
    failed = []
    large(sample,root/'large.tsv')
    for name,src,mode,nums in [('fixed',sample,'Q',[41000]),('carry',sample,'Q',[0]),
                               ('binary',sample,'CC',[876,9012]),('large',root/'large.tsv','Q',[41000])]:
        prefix = root/('original-'+name)
        command = [args.rscript,'--vanilla',scripts[mode],src,prefix,'2865',*map(str,nums)]
        if name in ('fixed','binary'):
            incompatible = run(command,recent)
            require(incompatible.returncode and 'missing required element(s) snp' in incompatible.stderr
                    and not prefix.with_suffix('.txt').exists(), 'Check expected 5.2.3 failure')
            failed.append(mode)
        p = run(command,legacy)
        require(p.returncode==0, p.stderr[-1200:])
        cc = mode=='CC'
        selection = ['case-control','--cases',str(nums[0]),'--controls',str(nums[1])] if cc else [
            'quantitative','--gwas-n',str(nums[0])]
        d = java(src,name,*selection)
        cases[name] = check_summary(d/'results.tsv',prefix.with_suffix('.txt'))
        cases[name]['paired_rows'] = details(src,d,cc,sum(nums))
    require((root/'fixed/results.tsv').read_bytes() != (root/'carry/results.tsv').read_bytes(), 'N2 not exercised')
    single = root/'single.tsv'
    records = sample.read_text(encoding='utf8').splitlines()
    single.write_text('\n'.join([records[0]]+records[1::6])+'\n',encoding='utf8')
    for script, nums in [('Q',['41000']),('CC',['876','9012'])]:
        target = root/('single-'+script)
        p = run([args.rscript,'--vanilla',scripts[script],single,target,'2865',*nums],legacy)
        require(p.returncode and "names(RES2)" in p.stderr and not target.with_suffix('.txt').exists(),
                'Expected original one-probe dimension failure')
        d = java(single,'single-native-'+script,*(['quantitative','--gwas-n',nums[0]] if script=='Q' else
                 ['case-control','--cases',nums[0],'--controls',nums[1]]))
        base = root/('original-'+('fixed' if script=='Q' else 'binary')+'.txt')
        first = root/('first-'+script+'.txt')
        first.write_text('\n'.join(base.read_text().splitlines()[:2])+'\n')
        check_summary(d/'results.tsv',first)
    workbook = args.workbook.resolve()
    d = java(workbook,'published','p183')
    study = audit(workbook,d)
    java(root/'absent.tsv','missing','p183',status=3)
    java(sample,'wrong','p183',status=2)
    java(sample,'invalid','case-control','--cases','5',status=2)
    return dict(cases=cases,single_probe_source_failures_checked=2,unmodified_523_missing_snp=failed,workbook=study,
                workbook_sha256=hashlib.sha256(workbook.read_bytes()).hexdigest(), exit_checks=[3,2,2])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('java','jar','rscript','library','legacy','scripts','workbook','out'):
        parser.add_argument('--'+arg, type=Path, required=True)
    result = verify(parser.parse_args())
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
