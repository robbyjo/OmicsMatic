# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the released human base-workflow example, thresholds and R040 cutoffs."""
import argparse
import csv
from decimal import Decimal as D
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

PINS = {
    "uk.pdf":"0d4469489cd0e3f4ab19b37c6d9bc200405c2979150d64afab4aa233f3169a3c",
    "Axiom.pdf":"97fadf09b822f88c3ac4d0ad80010e39e37959338620143af8908ec6a1b7bc17",
    "paper-main.pdf":"279a6a3925a0f6e81da9300233e9415b26cf6e28f2e889fda8cf14607e6bc435",
}
EXTRACT = """
import pypdfium2 as pdf, json, sys
from pathlib import Path
from importlib.metadata import version
text = {"reader":version("pypdfium2")}
for file, pages in [("uk",[21]),("Axiom",[29,30,140,147,148]),("paper-main",[30,31])]:
    doc = pdf.PdfDocument(Path(sys.argv[1])/(file+".pdf"))
    for i in pages:
        page = doc[i-1]
        tp = page.get_textpage()
        text[file+str(i)] = tp.get_text_range().replace(chr(13),"").replace(chr(160)," ")
        tp.close()
        page.close()
    doc.close()
print(json.dumps(text))
"""


def check(test, why):
    if not test:
        raise ValueError(why)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(args):
    for name,pin in PINS.items():
        check(sha(args.source/name)==pin,"Restore byte-exact "+name)
    python = args.pdf_python
    if not python:
        try:
            import pypdfium2  # noqa: F401
            python = sys.executable
        except ImportError:
            python = Path.home()/".cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
            check(python.is_file(),"Supply --pdf-python with pypdfium2 installed")
    text = json.loads(subprocess.check_output([python,"-B","-X","utf8","-c",EXTRACT,args.source],timeout=90))
    old = text["uk21"].replace("–","-")
    new = text["Axiom140"]
    def find(s, label):
        return re.search(r"^"+re.escape(label)+r"\s+(\S+)",s,re.M)[1]
    labels = zip(("CR","FLD","HetSO","HetSO.OTV","HomRO1","HomRO2","HomRO3","nMinorAllele"),
                 ("cr","fld","het-so","het-so-otv","hom-ro-1","hom-ro-2","hom-ro-3","num-minor-allele"))
    cut = {}
    for old_key,new_key in labels:
        cut[old_key] = find(new,new_key+"-cutoff")
        check(D(cut[old_key])==D(find(old.split("Metric Human Diploid Polyploid")[-1],old_key)),"Different historical threshold "+old_key)
    cut["genotype_p"] = find(new,"genotype-p-value-cutoff")
    check("best CR value" in text["Axiom147"] and "98.5%" in text["Axiom148"],"Selection evidence")
    check("SNPolisher" in text["paper-main30"] and "95%" in text["paper-main30"],"Study profile")
    for term in ("<0.95 for Japonica NEO",">10 for Japonica NEO","(<0.005)","1.0×10-30"):
        check(term in text["paper-main31"],"Missing study cutoff "+term)
    fields = ["probeset_id","snpid","n_AA","n_AB","n_BB","n_NC","FLD","HomFLD","HetSO","HomRO"]
    rows = []
    for page,key in [(old.split("Table 3.2 Ps.performance")[-1],"affy_snp_id"),
                     (text["Axiom29"]+"\n"+text["Axiom30"],"snpid/affy_snp_id")]:
        example = {k: find(page,key if k=="snpid" else k) for k in fields+[
            "CR","Nclus","nMinorAllele","ConversionType","BestProbeset"]}
        rows.append(example)
    check(rows[0]["probeset_id"]==rows[1]["probeset_id"],"Published example mismatch")
    check(find(text["Axiom30"],"BestandRecommended")=="1","Published recommendation")
    return fields,rows,cut,text["reader"]


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def verify(a,root):
    fields,examples,cut,reader = source(a)
    def run(action,opts,dest,code=0):
        p = subprocess.run([a.java,"-jar",a.jar,"snp-polisher",action,*opts,"--out",dest],
                           cwd=root,capture_output=True,timeout=60)
        check(p.returncode==code,(p.returncode,p.stderr[-700:]))
        folder = root/dest
        check(json.loads((folder/"analysis-status.json").read_text())["exit_code"]==code,"Status")
        if code:
            label = "SKIP3" if code==3 else "FAIL2"
            check(label in p.stderr.decode(errors="replace") and label in (folder/"WARNINGS.md").read_text(),label)
            check(not list(folder.glob("*.ps")) and not list(folder.glob("*.tsv"))
                  and not (folder/"Ps.performance.txt").exists(),"Result leak")
        return folder
    header = "\t".join(fields)
    for i,e in enumerate(examples):
        (root/"example").write_text(header+"\n"+"\t".join(e[k] for k in fields)+"\n")
        folder = run("classify",["--input","example"],f"example{i}")
        actual, = read(folder/"Ps.performance.txt")
        for k in ("nMinorAllele","Nclus","ConversionType","BestProbeset"):
            check(actual[k]==e[k],"Guide mismatch "+k)
        check(abs(D(actual["CR"])-D(e["CR"])) < (D("1e-11") if i==0 else D("0.0001")),"Call rate")
        check(actual["BestandRecommended"]=="1" and
              read(folder/"recommended.ps")==[{"probeset_id":e["probeset_id"]}],"Recommendation")

    # Hand-labeled perturbations of the human boundary values in Axiom Table 18.
    P,N,M,O,U,C,X = ("PolyHighResolution","NoMinorHom","MonoHighResolution","OTV",
                     "UnexpectedGenotypeFreq","CallRateBelowThreshold","Other")
    base = dict(zip(fields[2:]+["min_genotype_p"],
                    ["10","6","3","1",cut["FLD"],"7",cut["HetSO"],cut["HomRO3"],cut["genotype_p"]]))
    cases = {}
    lines = [header+"\tmin_genotype_p"]
    def row(pid,snp,category,best,**diff):
        data = dict(base,probeset_id=pid,snpid=snp,**diff)
        lines.append("\t".join(str(data[k]) for k in fields+["min_genotype_p"]))
        cases[pid] = (category,str(best),str(int(best and category in (P,N,M))))
    row("edge","s1",P,1)
    row("mono","s2",M,0,n_AA=20,n_AB=0,n_BB=0,n_NC=0,FLD="NA",HomFLD="NA",HetSO="NA",HomRO=cut["HomRO1"])
    row("nmh","s2",N,1,n_AA=17,n_AB=2,n_BB=0,FLD="NA",HomFLD="NA",HetSO="NA",HomRO=cut["HomRO2"])
    row("off","s3",O,1,HetSO="-0.301")
    row("intermediate","s4",X,1,HetSO=cut["HetSO.OTV"])
    row("frequency","s5",U,1,min_genotype_p="0.0000009",HomRO="-1")
    row("lowCR","s6",C,1,n_NC=2)
    row("multi","s7",X,1,n_NC=2,FLD="3.599")
    row("lowHom","s8",X,1,HomRO="-0.901")
    row("lowFld","s9",X,1,FLD="3.599")
    # Rev F pp. 147-148. Same-class tie at each successive selection criterion.
    for key,left,right in [("CR",dict(n_AA=188,n_NC=3,FLD=9),dict(n_AA=191,n_NC=0)),
                           ("FLD",dict(HomFLD=10),dict(FLD=4)),
                           ("HomFLD",dict(HetSO=.8),dict(HomFLD=8)),
                           ("HetSO",{},dict(HetSO=.2)),("alpha",{}, {})]:
        row("Z"+key,key,P,0,**left)
        row("A"+key,key,P,1,**right)
    (root/"probes").write_text("\n".join(lines)+"\n")
    folder = run("classify",["--input","probes"],"thresholds")
    table = read(folder/"Ps.performance.txt")
    got = {r["probeset_id"]:(r["ConversionType"],r["BestProbeset"],r["BestandRecommended"]) for r in table}
    check(got==cases,"Threshold or selection mismatch")
    for category in (P,N,M,O,U,C,X):
        check([r["probeset_id"] for r in read(folder/(category+".ps"))] ==
              [k for k,v in cases.items() if v[:2]==(category,"1")],category)
    (root/"samples").write_text("sample_id\tcall_rate\theterozygosity_z\tsex_discordant\tpca_outlier\n"
                                "s1\t.95\t10\t0\t0\ns2\t.9499\t10.01\t1\t1\ns3\t1\t-11\t0\t0\n")
    (root/"variants").write_text("snpid\tcall_rate\tmaf\thwe_p\n"
                                 "v1\t.95\t.005\t1e-30\nv2\t.949\t.004\t9e-31\nv3\t1\t.5\t1\n")
    qc = run("study-qc",["--samples","samples","--variants","variants"],"qc")
    for file,reason in [("samples","low_call_rate,high_heterozygosity,sex_discordant,pca_outlier"),
                        ("variants","low_call_rate,low_maf,low_hwe_p")]:
        stats = read(qc/(file+".tsv"))
        check([r["pass"] for r in stats]==["1","0","1"] and stats[1]["reasons"]==reason,file)
    run("classify",["--input","absent"],"missing",3)
    (root/"probes").write_text("\n".join(lines+[lines[1]])+"\n")
    run("classify",["--input","probes"],"duplicate",2)
    run("study-qc",["--samples","samples","--variants","absent"],"rollback",3)
    return dict(jar_sha256=sha(a.jar),source_sha256=PINS,pypdfium2=reader,
                published_probeset=examples[0]["probeset_id"],published_examples=1,guide_renderings=2,
                human_thresholds=cut,synthetic_probesets=len(table),selection_ties=5,study_qc_rows=6,
                diagnostics={"missing":3,"duplicate":2,"rollback":3},vendor_executed=False,study_data=False,
                performance_sha256=sha(folder/"Ps.performance.txt"))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("source","java","jar","out"):
        ap.add_argument("--"+name,required=True,type=lambda p: Path(p).absolute())
    ap.add_argument("--pdf-python",type=Path)
    args = ap.parse_args()
    check(not args.out.exists(),"Choose a new output file")
    with TemporaryDirectory(dir=args.source,prefix="snpolisher-") as tmp:
        result = verify(args,Path(tmp))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(result,f,sort_keys=True,indent=2)
        f.write("\n")
    print("PASS: published AX-11481545, two guides, synthetic threshold, tie, study and diagnostic cases")
