"""Exercise published-input and failure controls through the normal packaged annotation command."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def main(root, source, jar, run):
    data = root / "data"
    work = root / run
    work.mkdir()
    original = (data/"GRCh37-noAF.tsv").read_text().splitlines()
    chrom, pos, ref, alt, score = original[1].split("\t")
    assert (chrom, pos, ref, alt) == ("11","66975095","A","G")
    vcf_header = "##fileformat=VCFv4.2\n##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    rows = [
        [chrom,pos,"multi",ref,"G,T,AA,A",".",".","."],
        [chrom,pos,"wrong_ref","T","C",".",".","."],
        [chrom,"1","blank","A","G",".",".","."]]
    vcf=work/"controls.vcf"
    vcf.write_text(vcf_header+"".join("\t".join(row)+"\n" for row in rows))
    mixed_build=work/"mixed.vcf"
    mixed_build.write_text(vcf.read_text().replace("reference=GRCh37","reference=GRCh38"))
    conflict=work/"conflict.tsv"
    conflict.write_text("\n".join(original+[f"{chrom}\t{pos}\t{ref}\t{alt}\t0.0"])+"\n")
    missing=work/"missing-input.tsv"
    scores=data/"GRCh37-noAF.tsv"
    test=[]
    def call(label, code, options, marker=None, path=None):
        destination=path or work/label
        cmd=["java","-jar",str(jar),"bayesdel","annotate","--out",str(destination),*map(str,options)]
        process=subprocess.run(cmd,capture_output=True,text=True)
        assert process.returncode==code,(label,process.returncode,process.stdout,process.stderr)
        if marker:
            assert marker.lower() in process.stderr.lower(),(label,process.stderr)
        if path is None:
            status=json.loads((destination/"analysis-status.json").read_bytes())
            assert status["exit_code"]==code
            assert (destination/"annotations.tsv").exists() == (code==0)
            if marker:
                assert marker.lower() in (destination/"WARNINGS.md").read_text().lower()
        else:
            status={"status":"destination_preserved"}
        test.append(dict(case=label,code=code,status=status["status"],diagnostic=marker))
        return destination
    def args(table, *opts):
        return ["--input",table,"--build","GRCh37","--model","noAF",*opts]
    dest=call("mixed_alleles",0,args(vcf,"--no-af",scores),"unscored")
    with (dest/"annotations.tsv").open() as stream:
        results=list(csv.DictReader(stream,delimiter="\t"))
    expected=["scored","alt_absent","unsupported_allele","ref_equals_alt","source_ref_mismatch","no_score"]
    assert [r["noAF_status"] for r in results]==expected
    assert [r["alt_index"] for r in results[:4]]==["1","2","3","4"]
    assert float(results[0]["noAF"])==float(score) and all(r["noAF"]=="NA" for r in results[1:])
    negative=work/"wrong-ref.tsv"
    negative.write_text(f"chrom\tpos\tref\talt\n{chrom}\t{pos}\tT\tC\n")
    fastafile=source/"data/GRCh37.fa"
    refdest=call("fasta_ref_conflict",0,args(negative,"--no-af",scores,"--reference",fastafile),"no allele matched")
    with (refdest/"annotations.tsv").open() as stream:
        rejected,=csv.DictReader(stream,delimiter="\t")
    assert rejected["noAF_status"]=="ref_mismatch" and rejected["noAF"]=="NA"
    call("unavailable_input",3,args(missing,"--no-af",scores),"restore")
    call("unavailable_score",3,args(vcf,"--no-af",missing),"restore")
    call("contradictory_build",2,args(mixed_build,"--no-af",scores),"different genome assembly")
    call("conflicting_source",2,args(vcf,"--no-af",conflict),"conflicting duplicate")
    call("missing_track_reference",2,args(vcf,"--tracks",source/"data/tracks"),"supply --reference")
    call("unsupported_model",2,["--input",vcf,"--build","GRCh37","--model","unlabeled","--no-af",scores],"--model must")
    call("dbnsfp_build",2,args(vcf,"--dbnsfp",data/"dbnsfp-study.tsv"),"primary")
    before={p.name:p.read_bytes() for p in dest.iterdir() if p.is_file()}
    call("existing_destination",2,args(vcf,"--no-af",scores),"FAIL2",dest)
    assert before=={p.name:p.read_bytes() for p in dest.iterdir() if p.is_file()}
    with jar.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    report=dict(status="PASS",jar_sha256=digest,cases=test,expected_allele_statuses=expected,
                ref_disagreement_verified=True,existing_directory_byte_preserved=True)
    (root/"ANNOTATION-DIAGNOSTICS.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("work","original","jar"):
        ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--output",default="diagnostics")
    a=ap.parse_args()
    main(a.work,a.original,a.jar,a.output)
