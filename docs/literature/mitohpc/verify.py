"""Pinned public statistical comparison for anonymous human summary tables. Python 3.10+."""
import argparse
import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import random
import re
import shutil
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

MITO = 'https://raw.githubusercontent.com/ArkingLab/MitoHPC/fe5a733c4c16a325c016507ab6e3cd1475e18e77/scripts/'
THORIN = ('https://raw.githubusercontent.com/RJHFMSTR/THORIN/76ece99787ef1be60cf63857d9fbd7d6d04865b8/'
          'pipeline/step3_parental_side_determination/step2_mtDNA/src/')
PAPER = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12527933.1/PMC12527933.1.xml'
DIGESTS = {
    'study.xml': 'de7c74db9f7080809cdc399abb1bbd725f2c044221f6d9e1e3fdeaf36c7f7131',
    'mtdna_mvs.R': '64642ab09af6b0fea351efde35c69a9bf51d8888dd9203d797c86d8c45f368a8',
    'mtdna_predictions.R': '6ea630defbc0bcc01bdc13c926319c45fcc51b3ab6cbba54331b77613b93840d',
    'filterVcf.pl': '9377f0c56d43ff9ce577214d009538c0d60486f978955f23c817ea579d7b15bf',
    'init.sh': 'd53e7fceb064ecd991941deaed35c297928c759ab915d87756b1678697b8984e',
    'filter.sh': '9f2337126056d5187572f9ed4831caef76e0a19ec838c3c0f4947cef95e5c3b7',
    'snpCount.sh': '153abe004beb95afcd53e9b45e9b92a5e045d1b751aacfc07edf7182a49b03a0',
}


def sources(folder):
    result = {}
    for name, pin in DIGESTS.items():
        file = folder / name
        if file.exists():
            content = file.read_bytes()
        else:
            url = PAPER if name == 'study.xml' else (THORIN if name.endswith('.R') else MITO) + name
            with urllib.request.urlopen(url, timeout=60) as r:
                content = r.read(2_000_000)
        if sha256(content).hexdigest() != pin:
            raise ValueError("Check original source version for " + name)
        result[name] = content.decode('utf8').splitlines()
    return result


def excerpt(src, start, stop):
    return '\n'.join(src[start - 1:stop]) + '\n'


def write(folder, name, columns, rows):
    path = folder / name
    with path.open('w', newline='', encoding='utf8') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n')
        w.writerow(columns.split())
        w.writerows(rows)
    return path


def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def invoke(a, folder, op, data, tag, *params, code=0):
    dest = folder / tag
    p = subprocess.run([a.java, '-jar', a.jar.resolve(), 'mitohpc', op, '--input', data,
                        '--out', dest, *params, '--no-config', '--no-log'],
                       cwd=folder, capture_output=True, timeout=60)
    assert p.returncode == code, (tag, p.returncode, p.stderr[:300])
    assert json.loads((dest / 'analysis-status.json').read_text())['exit_code'] == code
    assert (dest / (op + '.tsv')).is_file() == (code == 0)
    if code:
        assert ('SKIP3' if code == 3 else 'FAIL2') in (dest / 'WARNINGS.md').read_text()
    return dest


def public(lines):
    xml = ET.fromstring('\n'.join(lines))
    section, = [s for s in xml.findall('.//sec') if s.findtext('title') == 'mtDNA']
    text = ' '.join(''.join(section.itertext()).split())
    assert 'MitoHPC' in text and 'default parameters' in text and '274,525' in text
    select = text[text.index('This methodology was applied'):]
    values = [int(x.replace(',', '')) for x in re.findall(r'\d{1,3},\d{3}', select)]
    assert values[:8] == [19022,114965,312447,17625,95151,204924,69580,9948]
    return dict(pairs=values[:3], selected=values[3:6], above_099=values[6], multiple=values[7])


def quality(a, folder, source):
    init = '\n'.join(source['init.sh'])
    assert re.findall(r'export HP_T\d=(\d+)', init) == ['03','05','10']
    assert 'export HP_DP=50' in init
    assert '-depth $HP_DP' in source['filter.sh'][153]
    flags = source['snpCount.sh']
    assert '-suspicious /dev/null' in flags[54]
    rules = [re.search(r'\bif\(([^\n]+)\)\s*;?', flags[j-1]).group(1) for j in (24,25,28,44)]
    assert all('if($F[0]>1)' in flags[j-1] for j in (34,41))
    # Selected arithmetic only. All inputs to Perl are synthetic scalar columns.
    code = r'''
use strict;
use warnings;
open my $in, "<", "quality.tsv" or die;
<$in>;
while (<$in>) {
    chomp;
    my ($id,$depth,$af,$min,$mean,$copy,$hg,$numt,$flag,$cont)=split /\t/;
    for my $p (3,5,10) {
        $ENV{T}=$p;
        my @F=("", "", $min, "", $copy, "", "", $mean);
        my @bad = map {$_ ? 1 : 0} (COND1,COND2,COND3,$hg>1,$numt>1);
        @F=("",$flag,$cont);
        push @bad, (COND4 ? 1 : 0);
        my %h=(AF=>$af,DP=>$depth);
        my %opt=(percent=>$p/100, depth=>50);
        my $result="NA";
        for (1) {
''' + excerpt(source['filterVcf.pl'],102,108) + r'''
            $result=$h{AF};
        }
        print join("\t",$id,$p,$result,@bad),"\n";
    }
}
'''
    for i, rule in enumerate(rules, 1):
        code = code.replace("COND"+str(i), '('+rule+')')
    (folder/'numeric.pl').write_text(code, encoding='utf8')
    rng = random.Random(36)
    data = []
    for frac in ['0','0.0','0.029999','0.03','0.04','0.05','0.1','0.11','0.9','0.91','0.95','0.96','0.97','0.98','1']:
        for depth in (49,50,51,150):
            for _ in range(5):
                data.append(['q'+str(len(data)),depth,frac,rng.choice([99,100]),rng.choice([499,500,810]),
                             rng.choice(['0','0.0','27','50','74','75','89']),rng.randrange(3),rng.randrange(3),
                             rng.choice(['YES','NO']),rng.choice(['0.03','0.05','0.08','0.1','0.11'])])
    labels = 'id depth fraction minimum mean copy_number discordant_max numt_max haplocheck contamination'
    table = write(folder, 'quality.tsv', labels, data)
    q = invoke(a,folder,'quality',table,'q')
    actual = read(q/'quality.tsv')
    p = subprocess.run([a.perl,'numeric.pl'],cwd=folder,capture_output=True,check=True,text=True,timeout=45)
    expected = p.stdout.splitlines()
    assert len(actual) == len(expected) == 900
    retained = flagged = 0
    for r, e in zip(actual, expected):
        key, pct, value, *checks = e.split('\t')
        assert (key,pct,value) == (r['id'],r['percent'],r['reported_fraction']), (r,e)
        expected_state = ('low-depth' if data[int(key[1:])][1] < 50 else 'below-cutoff') if value=='NA' else (
            'full' if value=='1' else 'partial')
        assert r['state'] == expected_state
        assert [v == '1' for v in checks] == [r[c]=='true' for c in (
            'low_minimum','low_mean','low_copy_number','discordant','multiple_numt','haplocheck_fail')]
        assert (r['flagged']=='true') == ('1' in checks)
        retained += value != 'NA'
        flagged += value != 'NA' and '1' in checks
    assert 'Literal 0' in (q/'WARNINGS.md').read_text()
    invoke(a,folder,'quality',folder/'absent.tsv','missing',code=3)
    duplicate = write(folder,'duplicate.tsv',labels,[data[0]]*2)
    invoke(a,folder,'quality',duplicate,'invalid',code=2)
    return dict(records=len(data), decisions=len(actual), flag_checks=6*len(actual),
                retained=retained, flagged_retained=flagged)


def sharing(a, folder, source):
    rng = random.Random(2026)
    values = []
    rows = []
    for k in (2,3,4):
        for side, n, base in [('maternal', 70 + k, 62), ('paternal', 47 + k, 17)]:
            values.extend([[k,side, (base + rng.randrange(22))/100] for _ in range(n)])
            values.append([k,side,0 if side=='maternal' else 1])
        for i in range(120):
            matrix = [rng.randrange(15) for _ in range(9)]
            if i%2 == 0:
                for j in (2,5,6,7,8):
                    matrix[j] = 0
            if i == 0:
                matrix = [2,0,0,0,1,0,0,0,0]
            if i == 1:
                matrix = [0,0,0,0,0,1,0,0,0]
            rows.append(['p'+str(len(rows)),k,*matrix])
    labels = 'id degree n00 n01 n02 n10 n11 n12 n20 n21 n22'
    ref = write(folder,'ref.tsv','degree side mvs',values)
    inp = write(folder,'pairs.tsv',labels,rows)
    results = invoke(a,folder,'sharing',inp,'sharing','--reference',ref)
    predictions = source['mtdna_predictions.R']
    mvs = source['mtdna_mvs.R']
    code = excerpt(predictions,26,33) + r'''
options(digits=17)
obs <- read.delim('pairs.tsv')
ref <- read.delim('ref.tsv')
out <- NULL
for (k in 2:4) {
  train <- subset(ref,degree==k)
  train$target <- seq_len(nrow(train))
  train$mtdna <- train$mvs
''' + excerpt(predictions,220,258) + r'''
  for (i in which(obs$degree==k)) {
    j <- rep(0:8,as.integer(obs[i,3:11]))
    comp <- data.frame(target=j %/% 3,relative=j %% 3)
    binary <- if (max(j %% 3)<2 && max(j %/% 3)<2) {
       sum(comp$target * comp$relative)/length(j)
    } else {NA}
''' + excerpt(mvs,59,60) + r'''
    res <- data.frame(N=nrow(comp),N_diff=sum(comp$target!=comp$relative))
''' + excerpt(mvs,88,88) + r'''
    x <- res$mtdna
    am <- value2accuracyM(x,train)
    ap <- value2accuracyP(x,train)
    out <- rbind(out,data.frame(id=obs$id[i],paper_binary_mvs=binary,thorin_mvs=x,
                                maternal_upper=am,paternal_lower=ap,max_tail=max(am,ap)))
  }
}
write.table(out,"expected.tsv",sep="\t",quote=FALSE,row.names=FALSE)
'''
    (folder/'numeric.R').write_text(code,encoding='utf8')
    subprocess.run([a.rscript,'--vanilla','numeric.R'],cwd=folder,check=True,timeout=60)
    expected = read(folder/'expected.tsv')
    observed = read(results/'sharing.tsv')
    assert len(expected) == len(observed) == len(rows)
    errors = []
    clipped = 0
    for q, r, vals in zip(observed,expected,rows):
        assert q['id'] == r['id'] == vals[0]
        assert int(q['union']) == sum(vals[3:])
        assert int(q['different']) == sum(vals[j+2] for j in (1,2,3,5,6,7))
        clipped += q['clipped']=='true'
        for key, v in r.items():
            if key == 'id':
                continue
            if v == 'NA':
                assert q[key]=='NA'
            else:
                errors.append(abs(float(q[key])-float(v)))
    assert max(errors) < 1e-13
    cal = read(results/'calibration.tsv')
    excluded = sum(int(c['initial'])-int(c['retained']) for c in cal)
    assert excluded==6 and clipped>=6
    return dict(pairs=len(observed),tail_clips=clipped,reference_rows=len(values),
                excluded=excluded,values_checked=len(errors),max_abs_error=max(errors))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('source','java','jar','out'):
        parser.add_argument('--'+key,required=True,type=Path)
    parser.add_argument('--perl',default=shutil.which('perl') or
                        ('C:/cygwin64/bin/perl.exe' if os.name=='nt' else 'perl'))
    parser.add_argument('--rscript',default=shutil.which('Rscript') or
                        ('C:/Program Files/R/R-4.6.1/bin/Rscript.exe' if os.name=='nt' else 'Rscript'))
    opts = parser.parse_args()
    scripts = sources(opts.source)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        report = dict(jar_sha256=sha256(opts.jar.read_bytes()).hexdigest(),
                      upstream_sha256=DIGESTS, quality=quality(opts,path,scripts),
                      sharing=sharing(opts,path,scripts), article=public(scripts['study.xml']),
                      scope='Anonymous numerical controls and R036 published counts. No individual study data.')
    with opts.out.open('x',encoding='utf8') as f:
        json.dump(report,f,indent=2)
        f.write('\n')
