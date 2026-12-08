"""Record the superseded original adapter's real high-coverage absent-contig rejection."""
import argparse,csv,hashlib,json,subprocess
from pathlib import Path
OLD="f31886f8500ce21d9d40d37a8e915abeed9e5d1323ad201773aff58e2d9ed6d6"
def run(root,jar,exe):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==OLD
    base=root/"guarded-previous";base.mkdir(exist_ok=False)
    source=root/"S8-depth31.tsv";contigs={r[0] for r in list(csv.reader(source.open(),delimiter="\t"))[1:]}
    out={}
    for key in ["as-bed","one-based-inclusive"]:
        bed=root/f"S8-{key}.bed";bedlines=list(csv.reader(bed.open(),delimiter="\t"))
        missing={row[0] for row in bedlines}-contigs
        cmd=["java","-jar",str(jar),"metilene","original-regions","--matrix",str(source),"--regions",str(bed),"--group-a","Bcell","--group-b","Mono","--executable",str(exe),"--out",str(base/key)]
        r=subprocess.run(cmd,capture_output=True,text=True);(base/(key+".stderr")).write_text(r.stderr)
        assert r.returncode==2 and "BED contig absent" in r.stderr and not (base/key/"original.tsv").exists()
        out[key]=dict(exit=2,reported_rows=None,guard="BED contig absent from the methylation matrix",matrix_contigs=len(contigs),
                      absent_contigs=len(missing),absent_contig_intervals=sum(x[0] in missing for x in bedlines))
    return dict(status="HISTORICAL_GUARDED_FAILURE",jar_sha256=OLD,profiles=out,
        scope="The former adapter rejected these genuine sparse matrices before source execution. Compare the final package receipt for the corrected behavior.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("binary",type=Path);a=p.parse_args()
    (a.root/"STUDY-ADAPTER-GUARD.json").write_text(json.dumps(run(a.root.resolve(),a.jar.resolve(),a.binary.resolve()),indent=2)+"\n")
