"""Compare mixed-counts with the original R tools, public numeric supplements and controlled models."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

try:
    import openpyxl
except ImportError:
    print("SKIP3. Install openpyxl for workbook verification.", file=sys.stderr)
    sys.exit(3)

HERE = Path(__file__).resolve().parent


def sources():
    return {
        "41586_2025_9887_MOESM6_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823418.1/41586_2025_9887_MOESM6_ESM.xlsx",
            "6f6a5cf60a12c6588b3b3e3dd52b0bef5a8120f4d9c37b86b2eeda19eb592390"
        ],
        "41586_2025_9770_MOESM9_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM9_ESM.xlsx",
            "19abbde040c9f8c783795cd4acf9e3464b8ec73275c30df2c2da5e22034d9caf"
        ],
        "P018.zip": [
            "https://zenodo.org/api/records/17156454/files/MicrogliaMorphologyAnalysis-main.zip/content",
            "eea06279e4b093603da84653e9b04f936e0911a0100a97734f0c8e085091293d"
        ],
        "41586_2025_9770_MOESM11_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM11_ESM.xlsx",
            "4288e5bad7c55ebe8401eae0e84f7d268497e88813149109dc61f0225e50ec02"
        ],
        "41586_2025_9770_MOESM12_ESM.xlsx": [
            "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/41586_2025_9770_MOESM12_ESM.xlsx",
            "b8cfa16d434f55e2dec1134bca2d53a47a31515a907e756619f0d64b262d66bb"
        ]
    }


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def prepare(d, source):
    def sheet(name, title, rows):
        file, = source.glob(name)
        book = openpyxl.load_workbook(file, data_only=True, read_only=True)
        values = list(book[title].iter_rows(max_row=rows, values_only=True))
        book.close()
        return values

    counts = sheet("*9887_MOESM6_ESM.xlsx", "2m - WDM timecourse", 308)
    records = {}
    for tag, base, n, subjects in [("panel1",1,225,27), ("panel2",20,171,29),
                                    ("panel3",39,170,28), ("literal",39,170,24)]:
        data, labels = [], {}
        for j, condition in enumerate(counts[base]):
            if j == 0 or condition is None:
                continue
            group, time = condition.split()
            animal = counts[base+1][j]
            require(animal is not None, "Missing grouping key")
            key = animal if tag=="literal" else (condition,animal)
            labels.setdefault(key, "S"+str(len(labels)+1))
            for i,row in enumerate(counts[base+2:base+14],1):
                v = row[j]
                if v is not None:
                    require(type(v) in (float,int) and v==int(v) and v>=0, "Invalid count")
                    data.append([group,time.zfill(3),labels[key],int(v)])
        require(len(data)==n and len(labels)==subjects, tag)
        data.sort(key=lambda x:(x[0]!="cKO",x[1]))
        write(d/(tag+".tsv"),"id group time subject value",
              [[f"r{i}"]+r for i,r in enumerate(data)])
        records[tag] = dict(rows=n, subjects=subjects)
    for tag, panel, num, start, groups in [
            ("six","ExtendedDataFig6J",11,6,["TdT","CCN1","TdT_MD","CCN1_MD"]),
            ("nine","ExtendedDataFig9K",12,3,["WT","WT_MD","KO","KO_MD"])]:
        data = []
        blocks = sheet(f"*9770_MOESM{num}_ESM.xlsx",panel,22)[start:]
        for g,j in zip(groups,[1,4,7,10]):
            v = [float(r[j]) for r in blocks if r[j] is not None]
            n = len(v)//4
            require(n in (3,4) and len(v)==4*n, panel)
            for i in range(n):
                require(abs(sum(v[i::n])-1)<1e-9, "Proportion block order has changed")
                for b,y in enumerate(v[i::n]):
                    data.append([blocks[n*b][j-1].strip(),g,g+str(i),y])
        data.sort(key=lambda x:(x[0],x[1]))
        write(d/(tag+".tsv"),"id Segment Group Mouse percent",
              [[f"r{i}"]+r for i,r in enumerate(data)])
        records[tag] = dict(rows=len(data),subjects=len(data)//4)
    return records,counts

def compare(args,d,jar,records,counts,source):
    checks, notes, tests, publication = {},{}, {},{}
    def run(tag, mode, data, *options, status=0):
        cmd = [args.java,"-jar",jar,"mixed-counts",mode,"--input",d/(data+".tsv"),
               "--out",d/tag,*options,"--no-config","--no-log"]
        p = subprocess.run(cmd,cwd=d,capture_output=True,text=True,timeout=300)
        require(p.returncode==status,(tag,p.returncode,p.stderr[-550:]))
        if status:
            require(("SKIP3" if status==3 else "FAIL2") in p.stderr and
                    {v.name for v in (d/tag).iterdir()}=={"analysis-status.json","manifest.yaml","WARNINGS.md"},
                    tag+" invalid failure handling")
            tests[tag]=status
        elif (d/tag/"WARNINGS.md").exists():
            notes[tag]=(d/tag/"WARNINGS.md").read_text(encoding="utf8").splitlines()[2:]

    def check(tag,name):
        got = read(d/tag/(name+".tsv"))
        want = read(d/(tag+"-"+name+".tsv"))
        require(len(got)==len(want)>0,(tag,name,len(got),len(want)))
        worst,n = 0,0
        for row,ref in zip(got,want):
            for k,x in ref.items():
                if k in ("term","contrast","group"):
                    require(x==row[k],(tag,k,x,row[k]))
                else:
                    a,b = float(row[k]),float(x)
                    error = abs(a-b)/max(1,abs(b))
                    require(math.isfinite(error) and error<1e-6,(tag,name,k,a,b,error))
                    worst=max(worst,error)
                    n+=1
        checks[tag+"-"+name]=dict(rows=len(got),values=n,max_scaled_error=worst)
        return got

    def fit(tag, data, *options):
        run(tag,"fit",data,*options,"--rscript",args.rscript)
        for table in ("models","coefficients","random","fitted"):
            check(tag,table)
        if "--test" in options:
            check(tag,"lrt")
        if "--emmeans" in options:
            check(tag,"pairs")
        if "--diagnostics" in options:
            check(tag,"diagnostics")
            check(tag,"residuals")

    cmp = ["--family","compois","--response","value","--terms","group,time,group:time",
           "--random","subject","--factors","group,time","--test","group:time",
           "--report","reduced","--emmeans","group,time"]
    for tag,base in [("panel1",66),("panel2",150),("panel3",234),("literal",234)]:
        fit(tag,tag,*cmp)
        got, = read(d/tag/"lrt.tsv")
        printed = counts[base-1][0].split()
        df, p, stat = int(printed[-2]),float(printed[-1]),float(printed[-3])
        ref = [float(counts[base+29+i][0].split()[2]) for i in range(4)]
        rows = [r for r in read(d/tag/"coefficients.tsv") if r["model"]=="reduced"]
        require(len(rows)==4,tag)
        error=max(abs(v-float(r["estimate"])) for v,r in zip(ref,rows))
        publication[tag] = dict(lrt=float(got["statistic"]),df=int(got["df"]),p=float(got["p"]),
                                printed_lrt=stat,printed_p=p,coefficient_max_error=error,
                                matches_printed_lrt=(df==int(got["df"]) and abs(stat-float(got["statistic"]))<.00051
                                                     and abs(p-float(got["p"]))<.000051))

    with zipfile.ZipFile(source/"P018.zip") as z:
        for file,offset in [("Code_Adult_updated.Rmd",65),("Code_Juvenile.Rmd",0)]:
            lines=z.read("MicrogliaMorphologyAnalysis-main/"+file).decode().splitlines()
            for start,end,anchor in [(425,440,"beta_family"),(446,450,"simulateResiduals"),(462,472,"sidak")]:
                require(anchor in "\n".join(lines[start-1+offset:end+offset]), file)
    book = openpyxl.load_workbook(next(source.glob("*9770_MOESM9_ESM.xlsx")),data_only=True,read_only=True)
    for tag,sheet in [("six","ExtendedDataFig6J"),("nine","ExtendedDataFig9K")]:
        fit(tag,tag,"--response","percent","--family","beta","--terms","Segment,Group,Segment:Group",
            "--factors","Segment,Group","--random","Mouse","--coding","sum","--diagnostics","true",
            "--emmeans","Segment,Group","--stratify","true","--pool","true","--adjust","sidak")
        published = {}
        for row in book[sheet].values:
            if "Inf" not in row:
                continue
            idx=row.index("Inf")
            key = (str(row[idx-3]),str(row[0])+" - "+str(row[1]))
            require(key not in published,key)
            published[key]=(float(row[idx-2]),float(row[idx-1]),row[idx+2])
        observed=read(d/tag/"pairs.tsv")
        require(len(published)==len(observed)==48,tag)
        diffs,decisions,details = [],0,[]
        for row in observed:
            key = row["stratum"],row["contrast"]
            require(key in published,(sheet,key,list(published)[:2]))
            x = published.pop(key)
            y = [float(row[name]) for name in ("estimate","se","adjusted")]
            if x[2]=="<.0001":
                error_p=max(0.0,y[2]-.0001)
                significant=True
                agrees=y[2]<.0001
            else:
                error_p=abs(float(x[2])-y[2])
                significant=float(x[2])<.05
                agrees=error_p<=(1e-4 if float(x[2])==1 else 5.01e-5)
            delta=[abs(x[0]-y[0]),abs(x[1]-y[1]),error_p]
            diffs.append(delta)
            decisions+=int(significant!=(y[2]<.05))
            details.append(dict(contrast_index=len(details)+1, adjusted_p_printed=x[2],
                                adjusted_p_calculated=y[2],p_agrees=agrees,
                                decision_changed=significant!=(y[2]<.05)))
        publication[tag] = dict(pairs=len(diffs),max_delta=[max(v) for v in zip(*diffs)],
                                adjusted_p_agree=sum(r['p_agrees'] for r in details),comparisons=details,
                                different_at_0_05=decisions,
                                intercept_sd=float(read(d/tag/"random.tsv")[0]["sd"]))
    book.close()
    for family in ("nbinom1","nbinom2"):
        fit(family,"nb-data","--family",family,"--response","count","--terms","x,w,u,x:w,x:u",
            "--random","block,person","--offset","off","--test","x:w,x:u")
    run("test","correlate","test-data")
    check("test","correlation")
    run("no-runtime","fit","panel1",*cmp,"--rscript",d/"missing-Rscript",status=3)
    run("invalid-family","fit","panel1","--family","beta","--terms","time",
        "--response","value","--factors","time",status=2)
    write(d/"deficient.tsv","id y x w",[(f"r{i}",i%5,i,i) for i in range(25)])
    run("singular","fit","deficient","--family","nbinom2","--terms","x,w","--response","y",
        "--rscript",args.rscript,status=2)
    return dict(checks=checks,records=records,publication=publication,tests=tests,notes=notes,
                numeric_values=sum(c["values"] for c in checks.values()))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("source","jar","out"):
        parser.add_argument("--"+arg, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    source, jar = args.source.resolve(), args.jar.resolve()
    files = {}
    for name, (url, sha) in sources().items():
        path = source/name
        require(digest(path) == sha, f"Restore original {name} from {url}")
        files[name] = dict(url=url, bytes=path.stat().st_size, sha256=sha)
    results = dict(jar_sha256=digest(jar), inputs=files)
    with tempfile.TemporaryDirectory() as directory:
        d = Path(directory)
        records, counts = prepare(d, source)
        subprocess.run([args.rscript, "--vanilla", HERE/"reference.R", source], check=True, cwd=d, timeout=600)
        results["reference_runtime"] = (d/"runtime.txt").read_text().splitlines()
        results.update(compare(args, d, jar, records, counts, source))
    for name, record in files.items():
        require(digest(source/name) == record["sha256"], "Input changed during test")
    require(digest(jar) == results["jar_sha256"], "JAR changed")
    report = json.dumps(results, allow_nan=False, ensure_ascii=False, indent=2)
    with args.out.open("x", encoding="utf8") as f:
        f.write(report+"\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            sys.exit(3)
        print("FAIL2. Check reference or Java command output.", exc, file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print("FAIL2. Check inputs, runtime and output path.", exc, file=sys.stderr)
        sys.exit(2)
