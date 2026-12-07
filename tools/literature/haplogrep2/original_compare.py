"""Compare every row, field and original report byte using the normal classification CLI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess

from original_runs import CASES, JARS, sha


def read_table(path):
    with path.open() as fp:
        reader=csv.DictReader(fp,delimiter="\t")
        rows=list(reader)
        assert reader.fieldnames and all(set(r)==set(reader.fieldnames) for r in rows)
    return reader.fieldnames,rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("refs","jar","out","receipt"): ap.add_argument(name,type=Path)
    ap.add_argument("--original",nargs="+",type=Path,required=True)
    a=ap.parse_args()
    refs, jar, out = a.refs.resolve(), a.jar.resolve(), a.out.resolve()
    out.mkdir()
    producer_sha=sha(jar)
    def run(t):
        ver,case=t
        src,fmt,build,extra=CASES[case]
        name=ver+"-"+case
        matches=[p.resolve()/name for p in a.original if (p/name/"run.json").is_file()]
        direct,=matches
        runinfo=json.loads((direct/"run.json").read_bytes())
        source=refs/src
        original=refs/("haplogrep-"+ver+".jar")
        assert JARS[ver]==runinfo["original_jar_sha256"]==sha(original)
        assert sha(source)==runinfo["source_sha256"]
        dest=out/name
        command=["java","-Xmx512m","-XX:ActiveProcessorCount=2","-jar",str(jar),"haplogrep",
                 "classify-original","--input",str(source),"--format",fmt,"--release",ver,
                 "--phylotree",build,"--haplogrep-jar",str(original),"--out",str(dest)]
        if extra==["--extend-report"]: command+=["--extend-report","true"]
        else:command+=extra
        with (out/(name+".console")).open("x") as log:
            code=subprocess.run(command,stdout=log,stderr=subprocess.STDOUT).returncode
        expected=direct/"report.tsv"
        result=dest/"classifications.tsv"
        if case=="HG00097_ranks" and ver=="2.1.16":
            assert "Unrecognized option: --hits" in (direct/"console.txt").read_text()
            assert not expected.exists() and code==2 and not result.exists(),(name,code)
            return ver,case,dict(original_console_rejected_option=True,
                original_exit_code=runinfo["exit_code"],native_exit_code=code,no_fabricated_rows=True)
        assert code==runinfo["exit_code"]==0,(name,code,(out/(name+".console")).read_text()[-500:])
        assert result.read_bytes()==expected.read_bytes(),name
        header,rows=read_table(result)
        _,old=read_table(expected)
        assert rows==old
        score="Overall_Rank" if ver=="2.1.16" else "Quality"
        scores = [float(r[score]) for r in rows]
        assert all(math.isfinite(x) for x in scores)
        evidence=dict(input_sha256=runinfo["source_sha256"],format=fmt,phylotree=build,
                      ordered_report_bytes_equal=True,table_fields_equal=True,rows=len(rows),
                      fields=header,distinct_input_labels=len({r["SampleID"] for r in rows}),
                      complete_report_sha256=sha(result),minimum_score=min(scores),maximum_score=max(scores),
                      scores_above_one=sum(x>1 for x in scores))
        if case.startswith("phase1_"): assert len(rows)==1074 and evidence["distinct_input_labels"]==1074
        if case.startswith("H100_") or case.startswith("HG00097_") or case=="accession_fasta":
            expected_call=("H100" if case.startswith("H100_") else
                           "B4g1a" if case=="accession_fasta" else "T2f1a1")
            assert rows[0]["Haplogroup"]==expected_call
            evidence.update(first_label=expected_call,first_score=float(rows[0][score]))
            if case.startswith("H100_"):
                key="Input_Sample"
                evidence.update(insertion_310_1C="310.1C" in rows[0][key].split(),
                                insertion_315_1C="315.1C" in rows[0][key].split())
            if case=="HG00097_ranks":
                assert [int(r["Rank"]) for r in rows]==list(range(1,11))
        if case=="build17_reference_profiles":
            assert len(rows)==5435
            exact=sum(r["SampleID"]==r["Haplogroup"] for r in rows)
            exception=sum(r["SampleID"]==r["Haplogroup"] or "__" in r["SampleID"] or
                          "M4" in r["SampleID"] for r in rows)
            evidence.update(exact_named_profiles=exact,nonidentical_named_profiles=len(rows)-exact,
                upstream_unit_assertion_matched_or_exempted=exception,
                upstream_unit_assertion_target=5434)
        return ver,case,evidence
    data=dict(status="PASS",jar_sha256=producer_sha,releases={v:dict(original_jar_sha256=JARS[v],cases={}) for v in JARS},
              independent_publication_comparison="ORIGINAL-PUBLISHED-DATA.json")
    with ThreadPoolExecutor(max_workers=2) as pool:
        for ver,case,report in pool.map(run,((v,c) for v in JARS for c in CASES)):
            data["releases"][ver]["cases"][case]=report
            print(ver,case,report.get("rows","original option unsupported"),flush=True)
    assert sha(jar)==producer_sha
    with a.receipt.open("x") as f:f.write(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":main()
