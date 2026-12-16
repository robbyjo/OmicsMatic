"""Run independent reference checks on a packaged JAR. Use a new work directory."""
import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O to enable all checks.")


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(p):
    with p.open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def command(label, *arguments, code=0):
    result = root / label
    p = subprocess.run([args.java, '-jar', args.jar, tool, *arguments, '--out', result,
                        '--no-config', '--no-log'],cwd=root,timeout=600,capture_output=True,text=True)
    assert p.returncode == code, (label,p.returncode,p.stderr)
    assert json.loads((result/'analysis-status.json').read_text())['exit_code'] == code
    if code:
        assert ('SKIP3' if code == 3 else 'FAIL2') in p.stderr
        assert not list(result.glob('*.tsv'))
    return result


def setup(*extra):
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ('java','jar','work','receipt',*extra):
        parser.add_argument('--'+flag,type=lambda x: Path(x).resolve(),required=True)
    a = parser.parse_args()
    a.work.mkdir(parents=True)
    assert not a.receipt.exists()
    return a, a.work


def finish(**checks):
    report = dict(tool=tool,jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),exits=[0,2,3],**checks)
    with args.receipt.open("x",encoding="utf8") as f:
        print(json.dumps(report,indent=2),file=f)
    print(report)


import math
import collections
import openpyxl

tool = "bone-enrichment"
args, root = setup("rscript","source")
ref = Path(__file__).with_name("reference.R")
files = {
    "06_Enrichment_MonogenicDysplasias.Rmd":"aa343e350610b87f0e09573fb0d477ed0d0c38a1c8fa1ba8096ffb2d81a205ce",
    "bone4.xlsx":"2d54ce03880cec6ddc762a1dac78353d99d1cd1308f1d7c57d1813c8f1fff1e9",
    "NCBI2Reactome_All_Levels.txt":"887e781f328ab337c0c95e7b15ddaa246c5a7c57d93254a3989f866220d72b86",
    "classes.R":"c7772a84cd3a525a5b3c56fd5c3cd00a3b81de57570dd70b9ef6db7408f1f638",
    "enricher.R":"f4c183d2ef526dcc9a6c8dc54208542eab7ff3575876fc009a69023326a3d9c1",
    "pathway.R":"1a4fe6238f9e690545a6886c3375988c8ae64e138c5f979ba96684c18dfc5769",
    "dbuild.R":"9cc72af0bacee2bdedda3fe77599779d64cec458d5f87ce3437f5d15cfb5980c",
    "qvalue.R":"8831b60897542b6603f9922fce883357202143872200efbec60dcfdf78d9f655",
    "lfdr.R":"7657234cf78fe72e32f0533d44ecc4c9ea53a97e4cb518dd2341da1336fceee9",
    "pi0est.R":"57b456ff997d44a044de565c11287eb9fe9b634952904ac43127f271d211115d"
}
for name,expected in files.items():
    assert sha(args.source/name)==expected,name


def write(path,header,rows):
    with path.open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    return path


def compare(case,groups,terms,bg):
    d=root/(case+"-input")
    d.mkdir()
    query=write(d/"queries.tsv",["group","gene"],((g,i) for g in groups for i in sorted(groups[g])))
    term=write(d/"terms.tsv",["term","gene"],((t,i) for t in terms for i in sorted(terms[t])))
    universe=write(d/"universe.tsv",["gene"],((i,) for i in sorted(bg)))
    output=command(case,case,"--queries",query,"--terms",term,"--universe",universe)
    subprocess.run([args.rscript,"--vanilla",ref,args.source,case],cwd=d,check=True,timeout=240)
    expected=read(d/"reference.tsv")
    actual=read(output/"results.tsv")
    got={(x["group"],x["term"]):x for x in actual}
    assert len(expected)==len(got)==len(actual)>0
    worst=0
    for r in expected:
        x=got.pop((r["group"],r["term"]))
        for k,v in r.items():
            if k in ("group","term","genes") or v=="NA":
                assert x[k]==v,(k,x[k],v)
            elif k=="significant":
                assert x[k]==v.lower()
            else:
                a,b=float(x[k]),float(v)
                assert math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-300),(k,a,b,r["term"])
                worst=max(worst,abs(a-b))
    assert not got
    return dict(groups=len(groups),terms=len(terms),background=len(bg),tests=len(actual),
                max_abs_error=worst,significant=sum(x["significant"]=="true" for x in actual))


# Recombine released Table 3 lists for a controlled software check.
book=openpyxl.load_workbook(args.source/"bone4.xlsx",read_only=True,data_only=True)
groups={}
for s in ("3a","3b","3c"):
    groups[s]={r[3] for r in book[s].iter_rows(min_row=3,values_only=True)
               if str(r[3]).startswith("ENSG")}
terms=collections.defaultdict(set)
# Column A group numbers span merged ranges. Never carry a label past its span.
import zipfile
from xml.etree import ElementTree
from openpyxl.utils.cell import range_boundaries
sheet=book["3d"]
with zipfile.ZipFile(args.source/"bone4.xlsx") as z:
    xml=ElementTree.fromstring(z.read(sheet._worksheet_path))
anchors={}
for node in xml.findall(".//{*}mergeCell"):
    lo,start,hi,end=range_boundaries(node.attrib["ref"])
    if lo==hi==1:
        for pos in range(start,end+1):
            assert pos not in anchors
            anchors[pos]=start
data=list(sheet.values)
for pos,r in enumerate(data[2:],start=3):
    if str(r[7]).startswith("ENSG"):
        group=data[anchors.get(pos,pos)-1][0]
        assert group is not None
        terms["group-"+str(group)].add(r[7])
assert sum(map(len,terms.values()))>300
book.close()
assert min(map(len,groups.values()))>100 and len(terms)>10
ritan=compare("ritan",groups,terms,set().union(*groups.values(),*terms.values()))

computed=read(root/"ritan/results.tsv")
assert any(int(r["hits"])>=10 for r in computed)
assert any(0<float(r["p"])<1 for r in computed)
assert any(int(r["hits"])==1 and float(r["p"])==1 for r in computed)
ritan["unique_term_memberships"]=sum(map(len,terms.values()))
ritan["multi_hit_tests"]=sum(int(r["hits"])>=2 for r in computed)

# Mouse Entrez membership from the fixed Reactome release, with controlled pathway queries.
paths=collections.defaultdict(set)
with (args.source/"NCBI2Reactome_All_Levels.txt").open(encoding="utf8") as f:
    for line in f:
        identifier,pathway,*_=line.rstrip("\n").split("\t")
        if pathway.startswith("R-MMU-"):
            paths[pathway].add(identifier)
bg=set().union(*paths.values())
assert len(bg)==8693
selected=sorted(k for k,v in paths.items() if 45<=len(v)<=65)[:3]
assert len(selected)==3
reactome=compare("reactome",{k:paths[k] for k in selected},paths,bg)
broken=write(root/"duplicate.tsv",["group","gene"],[("g","a"),("g","a")])
command("duplicate","ritan","--queries",broken,"--terms",root/"ritan-input/terms.tsv",
        "--universe",root/"ritan-input/universe.tsv",code=2)
command("missing","reactome","--queries",root/"missing.tsv",code=3)
finish(reference_sha256=sha(ref),ritan=ritan,reactome=reactome,inputs=files)
