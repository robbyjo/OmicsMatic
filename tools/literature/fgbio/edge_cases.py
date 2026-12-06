"""Check original vs packaged statuses, warning visibility and scientific outputs for empty/invalid input."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("jar","original","fixture","out"):p.add_argument("--"+arg,required=True,type=Path)
    a=p.parse_args()
    a.out.mkdir()
    rows=a.fixture.read_text().splitlines()
    header=[r for r in rows if r.startswith("@")]
    data=[r for r in rows if not r.startswith("@")]
    trials={"empty":[],"all_filtered":[r for r in data if r.startswith("below-mapq-")],
            "missing_rx":[next(r for r in data if r.startswith("singletons-")).split("\tRX:Z:")[0]]}
    doc={"status":"PASS","jar_sha256":hashlib.sha256(a.jar.read_bytes()).hexdigest(),"original_version":"1.3.0","cases":{}}
    for label,records in trials.items():
        case=a.out/label;case.mkdir()
        f=case/"input.sam";f.write_text("\n".join(header+records)+"\n")
        for mode in ("original","adapter","native"):
            target=case/mode
            if mode=="original":
                target.mkdir();cmd=["java","-jar",a.original,"GroupReadsByUmi","--input",f,"--strategy","adjacency","--edits","1","--min-map-q","30",
                                   "--output",target/"output.bam","--family-size-histogram",target/"family-size-histogram.txt"]
            elif mode=="adapter":
                cmd=["java","-jar",a.jar,"fgbio","group","--profile","P137","--jar",a.original,"--input",f,"--out",target]
            else:
                cmd=["java","-jar",a.jar,"fgbio","group-native","--input",f,"--out",target]
            result=subprocess.run(list(map(str,cmd)),capture_output=True,text=True)
            expected=0 if label!="missing_rx" else (1 if mode=="original" else 2)
            assert result.returncode==expected,(label,mode,result.stderr)
            combined=result.stdout+result.stderr
            (case/(mode+".log")).write_text(combined)
            warning=(target/"WARNINGS.md").is_file()
            bam=target/"output.bam";hist=target/"family-size-histogram.txt"
            if expected==0:
                n=int(subprocess.check_output(["samtools","view","-c",bam]))
                assert n==0 and hist.read_text().splitlines()==["family_size\tcount\tfraction\tfraction_gt_or_eq_family_size"]
                if mode!="original": assert warning,(label,mode)
                action=({"records":0,"histogram_data_rows":0,"scientific_output_present":True})
            else:
                assert not hist.exists() and (not bam.exists() or bam.stat().st_size==0)
                assert "RX" in (combined+((target/"runtime.log").read_text() if (target/"runtime.log").exists() else "")),(label,mode,combined)
                action={"scientific_output_present":False}
            doc["cases"].setdefault(label,{})[mode]=dict(exit=result.returncode,warnings_file_present=warning,**action)
    (a.out/"EDGE-CASES.json").write_text(json.dumps(doc,indent=2)+"\n")


if __name__=="__main__":
    main()
