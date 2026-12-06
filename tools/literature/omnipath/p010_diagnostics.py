"""Check all-directed, mixed-direction and failure behavior against captured CellPhoneDB rows."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def table(path):
    with path.open(encoding="utf-8",newline="") as f:
        reader = csv.reader(f,delimiter="\t")
        return next(reader),list(reader)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","python","capture","out"):
        p.add_argument("--"+name,required=True,type=Path)
    args=p.parse_args()
    args.out.mkdir()
    head,records=table(args.capture/"interactions.tsv")
    col=head.index("is_directed")
    results={}
    for tag in ("directed","undirected","mixed","bad-direction","missing-runtime"):
        selected={"directed":[r for r in records if r[col]=="True"], "undirected":[r for r in records if r[col]=="False"]}.get(tag,records)
        inpath=args.capture/"interactions.tsv"
        if tag in {"directed","undirected","bad-direction"}:
            inpath=args.out/(tag+".tsv")
            with inpath.open("x",newline="") as f:
                writer=csv.writer(f,delimiter="\t",lineterminator="\n")
                writer.writerow(head)
                if tag=="bad-direction":
                    selected=[records[0].copy()]
                    selected[0][col]="unknown"
                writer.writerows(selected)
        target=args.out/tag
        interpreter=args.python if tag!="missing-runtime" else args.out/"no-such-python"
        cmd=["java","-jar",str(args.jar.absolute()),"omnipath","intercell","--python",str(interpreter.absolute()),
             "--interactions",str(inpath),"--transmitters",str(args.capture/"transmitters.tsv"),
             "--receivers",str(args.capture/"receivers.tsv"),"--out",str(target)]
        proc=subprocess.run(cmd,capture_output=True,text=True)
        expected={"bad-direction":2,"missing-runtime":3}.get(tag,0)
        assert proc.returncode==expected,(tag,proc.returncode,proc.stderr)
        if expected:
            log=proc.stderr+proc.stdout
            assert ("is_directed" if expected==2 else "python") in log and not (target/"intercell.tsv").exists()
            results[tag]={"exit":proc.returncode,"scientific_output_absent":True}
        else:
            cols,rows=table(target/"intercell.tsv")
            indices=[cols.index(k) for k in ("source","target","genesymbol_intercell_source","genesymbol_intercell_target")]
            warn = (target/"WARNINGS.md").exists()
            assert warn == (tag=="mixed") and ("WARNING: OmniPath" in proc.stderr) == warn
            if warn:
                assert "1982 directed, 1064 undirected" in proc.stderr and "rerun each direction subset" in proc.stderr
            results[tag]={"exit":0,"warnings_file_present":warn,"console_warning":warn,"input_rows":len(selected),"returned_rows":len(rows),"_edges":{tuple(row[i] for i in indices) for row in rows}}
    directed=results["directed"].pop("_edges")
    mixed=results["mixed"].pop("_edges")
    undirected=results["undirected"].pop("_edges")
    assert mixed==undirected and len(directed-mixed)>0
    results["direction_check"]={"mixed_returned_exactly_undirected_id_symbol_pairs":True,"directed_only_unique_id_symbol_pairs":len(directed),
                                "undirected_only_unique_id_symbol_pairs":len(undirected),"directed_only_pairs_absent_from_mixed":len(directed-mixed)}
    (args.out/"P010-DIAGNOSTICS.json").write_text(json.dumps({"status":"PASS","jar_sha256":hashlib.sha256(args.jar.read_bytes()).hexdigest(),"cases":results},indent=2)+"\n")


if __name__=="__main__":
    main()
