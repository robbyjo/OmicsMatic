"""Validate Pisces 5.2.10.49 anonymous quality scores and P056 display summaries."""
import argparse
import csv
import hashlib
import io
import json
import math
import os
import random
import subprocess
import tempfile
import urllib.request
from pathlib import Path

import openpyxl
from scipy.stats import poisson

REL = 'https://github.com/Illumina/Pisces/releases/download/v5.2.10.49/'
STUDY = 'https://pmc-oa-opendata.s3.amazonaws.com/PMC12804087.1/'
AUTHOR = ('https://raw.githubusercontent.com/fcLourenco/ENU_mutagenesis_decay_driver_mutations/'
          '2dddfc4f3da6a553f26e5d65b44784e394f89aef/Hyb_capture_variant_calling/scripts/pisces/')
ARCHIVE = 'VariantQualityRecalibration_5.2.10.49.tar.gz'
FILES = {
    ARCHIVE: (REL + ARCHIVE, '56a97e0f44a9072dddc2be70ef9d4207d59563b3d9c34c8a4a50405d21b0d184'),
    'fig11.xlsx': (STUDY + '41586_2025_9762_MOESM11_ESM.xlsx',
                   'b7ff0f2c0ab9f673ac3287374f818cf8b629f459082f238a54f406db37f87b37'),
    'run_pisces_stitched.sh': (AUTHOR + 'run_pisces_stitched.sh',
                               'c91d87bd64f8f6e719b1c8c557da85c93e7f677f5c693535e5484c94cebabaf5'),
    'run_pisces_germline_stitched.sh': (AUTHOR + 'run_pisces_germline_stitched.sh',
                                        '29b35ed7f6218a562cbad789c1baeb3627320f3046a97a03c22a61a483952b78'),
    'run_VQR_stitched.sh': (AUTHOR + 'run_VQR_stitched.sh',
                            'd318dcd385b449a583825ebc354b6ff46e56052cd4f49899090218b67fdec39a'),
}

def pinned(folder, name):
    url, sha = FILES[name]
    if (folder/name).is_file():
        data = (folder/name).read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=60) as response:
            data = response.read(2000000)
    assert hashlib.sha256(data).hexdigest() == sha, name
    return data

import tarfile,shutil
CS = r"""using System;
using System.Globalization;
using System.Collections.Generic;
using System.Reflection;
using Pisces.Domain.Types;
using Pisces.Domain.Models.Alleles;
using Pisces.Calculators;
using Pisces.Genotyping;
using VariantQualityRecalibration;

class Review {
    static void Main(string[] args) {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        var calibration = new Dictionary<MutationCategory,int>();
        var profile = new CountData();
        if (args.Length > 0) {
            foreach (string line in System.IO.File.ReadLines(args[0])) {
                string[] a = line.Split('\t');
                if (a[0] == "category") continue;
                profile.CountsByCategory[(MutationCategory)int.Parse(a[0].Substring(1))] = int.Parse(a[1]);
                profile.NumPossibleVariants = int.Parse(a[2]);
            }
            var method = typeof(QualityRecalibration).GetMethod("GetPhredScaledCalibratedRates",BindingFlags.NonPublic|BindingFlags.Static);
            calibration = (Dictionary<MutationCategory,int>)method.Invoke(null,new object[]{20, 2.0, profile});
            foreach (var entry in calibration)
                Console.WriteLine("rate\tc"+(int)entry.Key+"\t"+entry.Value);
        }
        string l;
        while ((l = Console.ReadLine()) != null) {
            var a = l.Split('\t');
            if (a[0] == "id") continue;
            int k = int.Parse(a[2]), n = int.Parse(a[3]), noise = int.Parse(a[4]);
            var gt = a[5]=="het" ? Genotype.HeterozygousAltRef :
                     a[5]=="hom-alt" ? Genotype.HomozygousAlt :
                     a[5]=="hom-ref" ? Genotype.HomozygousRef : Genotype.AltLikeNoCall;
            var obs = new CalledAllele { TotalCoverage=n, AlleleSupport=k, Genotype=gt };
            VariantQualityCalculator.Compute(obs,100,noise);
            int som = SomaticGenotypeQualityCalculator.Compute(obs,float.Parse(a[6]),0,100);
            int dip = DiploidGenotypeQualityCalculator.Compute(obs,0,100);
            var cat = (MutationCategory)int.Parse(a[1].Substring(1));
            int final = obs.VariantQscore;
            if (calibration.ContainsKey(cat))
                final = VariantQualityCalculator.AssignPoissonQScore(k,n,calibration[cat],100);
            Console.WriteLine(a[0]+"\t"+obs.VariantQscore+"\t"+som+"\t"+dip+"\t"+final);
        }
    }
}"""
def reference(work,archive):
    dotnet=shutil.which("dotnet")
    sdk=subprocess.check_output([dotnet,"--list-sdks"], text=True).splitlines()
    choices=[s for s in sdk if s.startswith("6.0.")]
    if not choices:
        raise RuntimeError("Verification requires .NET 6 SDK and runtime")
    version,path=choices[-1].split(" [")
    root=Path(path[:-1])
    compiler=root/version/"Roslyn"/"bincore"/"csc.dll"
    libs=list((root.parent/"packs/Microsoft.NETCore.App.Ref").glob("6.0.*/ref/net6.0"))
    refs=list(libs[-1].glob("*.dll"))
    with tarfile.open(archive)as z:
        for member in z:
            name=Path(member.name).name
            if name in {"Pisces.Domain.dll","Pisces.Calculators.dll","Pisces.Genotyping.dll",
                        "Pisces.IO.dll","MathNet.Numerics.dll","Common.IO.dll",
                        "VariantQualityRecalibration.dll","Alignment.Domain.dll"}:
                assert member.isfile()
                file=work/name
                file.write_bytes(z.extractfile(member).read())
                refs.append(file)
    (work/"Review.cs").write_text(CS)
    (work/"Review.runtimeconfig.json").write_text(json.dumps({"runtimeOptions":{"tfm":"net6.0","framework":{
        "name":"Microsoft.NETCore.App","version":"6.0.0"}}}))
    subprocess.run([dotnet,compiler,"/nologo","/noconfig","/nostdlib","/out:Review.dll",
                    *["/r:"+str(f) for f in refs],"Review.cs"],cwd=work,check=True)
    return [dotnet,"Review.dll"]

def read(folder, name):
    with (folder/name).open(encoding="utf-8") as f:
        return list(csv.DictReader(f,delimiter='\t'))
def verify(args, work):
    payloads = {k:pinned(args.source,k) for k in FILES}
    for k, mode in [('run_pisces_stitched.sh',b'somatic'),('run_pisces_germline_stitched.sh',b'diploid')]:
        assert b'--ploidy '+mode in payloads[k] and b'--minbq 30' in payloads[k]
    archive = work/ARCHIVE
    archive.write_bytes(payloads[ARCHIVE])
    cmd = reference(work,archive)

    def invoke(op, src, dest, status=0, *options):
        target = work/dest
        cli = [args.java,'-jar',args.jar.resolve(),'pisces',op,'--input',work/src,'--out',target,
               *options,'--no-config','--no-log']
        result = subprocess.run(cli,cwd=work,capture_output=True,timeout=60)
        assert result.returncode == status, (dest,result.returncode,result.stderr[:400])
        assert json.loads((target/'analysis-status.json').read_text())['exit_code']==status
        if status:
            assert not (target/(op+'.tsv')).exists()
            assert (b'SKIP3' if status==3 else b'FAIL2') in result.stderr
        return target

    examples = [(100,0),(100,1),(100,5),(200,10),(500,25),(5000,250)]
    seed = random.Random(971)
    controls = [(n,k,20,'het',0.01) for n,k in examples]
    for n in (0,1,10,31,100,308,344,500,1000,2000,10000,100000):
        for label in ('hom-alt','hom-ref','het','no-call'):
            for k in [0,min(1,n),int(n*0.01),int(n*0.499),n//2,max(n-3,0),n]+[seed.randint(0,n) for _ in range(10)]:
                controls.append((n,k,seed.choice([10,20,30,40]),label,seed.choice([0.01,0.05,0.15])))
    controls.extend([(10000,9200,30,'hom-ref',0.1),(10000,9301,30,'hom-alt',0.075)])
    data = 'id\tcategory\tsupport\tdepth\tnoise_q\tlabel\tlod\n'
    for i,(n,k,q,label,lod) in enumerate(controls):
        data+=f'i{i}\tc{i%12+1}\t{k}\t{n}\t{q}\t{label}\t{lod}\n'
    (work/'counts.tsv').write_text(data)
    independent = 0
    updated = 0
    rates = {}
    for j,values in enumerate(([8]*12,[4,5,9,7,2,0,8,5,8,7,70,150],[3]*10+[3,4])):
        profile = 'category\tcount\tpossible\n'+''.join(f'c{i+1}\t{c}\t1000\n' for i,c in enumerate(values))
        (work/'profile.tsv').write_text(profile)
        oracle = subprocess.run(cmd+['profile.tsv'],cwd=work,text=True,input=data,
                                capture_output=True,check=True,timeout=45).stdout
        original = {}
        for line in oracle.splitlines():
            first,*row = line.split('\t')
            if first=='rate':
                rates[j,row[0]]=int(row[1])
            else:
                original[first] = list(map(int,row))
        dest = invoke('score','counts.tsv',f'r{j}',0,'--profile',work/'profile.tsv')
        scores = read(dest,'score.tsv')
        assert len(scores)==len(controls)==len(original)
        for cat in read(dest,'calibration.tsv'):
            assert cat['noise_q']==str(rates.get((j,cat['category']),'NA'))
        for i,(src,row) in enumerate(zip(controls,scores)):
            n,k,noise,label,lod=src
            q,som,dip,final = original[row['id']]
            observed=[int(row[c])for c in ('quality','somatic_gq','diploid_gq','final_quality')]
            assert observed==[q,som,dip,final], (src,observed,[q,som,dip,final])
            change=(j,row['category']) in rates
            assert row['updated']==str(change).lower()
            assert int(row['final_somatic_gq'])==(final if change else som)
            assert int(row['final_diploid_gq'])==(final if change else dip)
            assert row['new_low_q']==str(change and final<30).lower()
            if change:
                updated+=1
            if j==0:
                raw = -10*poisson.logsf(k-1,n*10**(-noise/10))/math.log(10) if k else 0
                assert round(min(100,raw))==q,(src,raw,q)
                independent+=1
        assert [int(r['quality']) for r in scores[:6]]==[0,2,24,43,98,100]
    invoke('score','absent.tsv','missing',3)
    (work/'bad.tsv').write_text(data+data.splitlines()[1]+'\n')
    invoke('score','bad.tsv','invalid',2)

    book = openpyxl.load_workbook(io.BytesIO(payloads['fig11.xlsx']),read_only=True,data_only=True)
    group_ids, sample_ids, expected = {},{},{}
    fractions = ['cohort\tsample\tfraction']
    for g,s,f in book['ED_Fig_3a'].iter_rows(min_row=2,values_only=True):
        group = group_ids.setdefault(g,'g'+str(len(group_ids)))
        sample = sample_ids.setdefault((g,s),'s'+str(len(sample_ids)))
        fractions.append(f'{group}\t{sample}\t{f}')
    (work/'fractions.tsv').write_text('\n'.join(fractions)+'\n')
    for g,s,mean,n in book['ED_Fig_3c'].iter_rows(min_row=2,values_only=True):
        pair=(group_ids[g],sample_ids[g,s])
        assert expected.setdefault(pair,(n,mean))==(n,mean)
    total=sum(count for _,count in book['ED_Fig_3d'].iter_rows(min_row=2,values_only=True))
    book.close()
    rows = read(invoke('summarize','fractions.tsv','summary'),'summarize.tsv')
    actual = {(r['cohort'],r['sample']):(int(r['n']),float(r['mean_fraction'])) for r in rows}
    assert len(rows)==len(actual)==313 and len(expected)==239
    assert all(actual[k][0]==n for k,(n,_) in expected.items())
    maximum=max(abs(actual[k][1]-mean) for k,(_,mean) in expected.items())
    assert maximum < 1e-14
    assert sum(actual[k][0] for k in expected)==total==11122
    assert sum(n for n,_ in actual.values())==len(fractions)-1==14406
    return dict(jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                upstream_sha256={k:v[1]for k,v in FILES.items()},version='5.2.10.49',
                scores=dict(rows=len(controls),profiles=3,csharp_integer_checks=12*len(controls),
                            updated=updated,independent_poisson=independent),
                paper=dict(groups=len(rows),observations=len(fractions)-1,matched=len(expected),
                           matched_count=total,max_mean_error=maximum),
                missing=3,duplicate=2,
                scope='Anonymous count simulation against original numerical DLLs. P056 post-filter fractions only.')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for verification')
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('source','java','jar','out'):
        parser.add_argument('--'+key,type=Path,required=True)
    options=parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        result=verify(options,Path(folder))
    with options.out.open('x',encoding='utf8') as stream:
        json.dump(result,stream,indent=2)
        stream.write('\n')
