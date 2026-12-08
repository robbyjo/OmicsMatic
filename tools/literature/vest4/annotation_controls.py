"""Qualify ambiguous P103 variants and the packaged decision to retain, skip or fail specific inputs."""
from annotation_compare import direct, read, table, sha
import argparse
import collections
import json
import subprocess


def verify(root,jar,label):
    out=root/label;out.mkdir()
    def call(label,query,scores,extra=(),code=0,existing=False):
        dest=out/label
        proc=subprocess.run(["java","-jar",str(jar),"vest4","annotate","--input",str(query),"--dbnsfp",str(scores),
                            "--build","GRCh38","--out",str(dest),*map(str,extra)],capture_output=True,text=True)
        assert proc.returncode==code,(label,proc.returncode,proc.stdout,proc.stderr)
        if not existing:
            assert json.loads((dest/"analysis-status.json").read_bytes())["exit_code"]==code
            assert (dest/"annotations.tsv").exists()==(code==0) and (dest/"transcripts.tsv").exists()==(code==0)
        return dest
    published={tuple(x[k] for k in ("chrom","pos","ref","alt")):list(map(float,x["scores"].split(";"))) for x in read(root/"P103-query.tsv")}
    report={}
    for chrom in ("11","19"):
        src=root/("conflicts-chr"+chrom+".tsv.gz");records=read(src);original=direct(records)
        primary={tuple(r[k] for k in ("#chr","pos(1-based)","ref","alt")):tuple(r[k] for k in ("hg19_chr","hg19_pos(1-based)","ref","alt")) for r in records}
        q=root/("conflicts-grch38-"+chrom+".tsv");table(q,["chrom","pos","ref","alt"],list(primary))
        prod=call("observed-"+chrom,q,src,["--aggregate","max"])
        details=read(prod/"transcripts.tsv");summ=read(prod/"annotations.tsv")
        assert len(summ)==len(primary) and len(details)==sum(map(len,original.values()))
        per=collections.defaultdict(list)
        for r in details:per[tuple(r[k] for k in ("chrom","pos","ref","alt"))].append(r)
        total=matched=atmax=0
        for r,key in zip(summ,primary,strict=True):
            actual=per[key]; exp=original[key]
            assert [[y[n] for n in e] for e,y in zip(exp,actual,strict=True)]==[[str(v) for v in e.values()] for e in exp]
            scores={float(x["VEST4_score"]) for x in actual if x["VEST4_score"]!="NA"}
            maximum=float(r["aggregated_score"]);assert max(scores)==maximum
            hist=published[primary[key]]
            total+=len(hist);matched+=sum(any(abs(h-f)<1e-8 for f in scores) for h in hist);atmax+=sum(abs(h-maximum)<1e-8 for h in hist)
        assert matched==total
        report[chrom]=dict(loci=len(summ),source_records=len(records),checked_transcript_slots=len(details),
                           distinct_published_values=total,matching_any_transcript=matched,matching_maximum=atmax)
    # All remaining cases are disposable controls derived from the first actual study row.
    source=root/"dbNSFP4.7a-chr11-measured.tsv.gz";variant=read(root/"P174-S5.tsv")[0]
    pos=variant["pos"];ref=variant["ref"];alt=variant["alt"];tx=variant["Ensembl_transcriptid"]
    q=root/"guard-queries.tsv"
    table(q,["chrom","pos","ref","alt","transcript"],[["11",pos,ref,alt,tx+".999"],["11",pos,ref,ref,"."],
          ["11",pos,ref,alt+"A","."],["11",1,ref,alt,"."],["11",pos,"T" if ref!="T" else "C",alt,"."]])
    d=call("guards",q,source)
    statuses=[x["status"] for x in read(d/"annotations.tsv")]
    assert statuses==["profile_absent","ref_equals_alt","unsupported_allele","position_absent","source_ref_mismatch"]
    assert "unscored" in (d/"WARNINGS.md").read_text().lower()
    before={p.name:sha(p) for p in d.iterdir() if p.is_file()}
    call("guards",q,source,code=2,existing=True)
    assert before=={p.name:sha(p) for p in d.iterdir() if p.is_file()}
    missing=call("unavailable_score",q,root/"absent.tsv",code=3)
    assert "Restore" in (missing/"WARNINGS.md").read_text()
    invalid=call("wrong_aggregation",q,source,["--aggregate","first"],2)
    assert "aggregate" in (invalid/"WARNINGS.md").read_text()
    bad=root/"invalid-vector.tsv";table(bad,["#chr","pos","ref","alt","Ensembl_transcriptid","VEST4_score"],
          [["11",pos,ref,alt,"ENST1;ENST2","0.3"]])
    malformed=call("invalid_vector",q,bad,code=2);assert "positional" in (malformed/"WARNINGS.md").read_text()
    (root/"ANNOTATION-P103.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha(jar),chromosomes=report,
        direct_full_chromosome_checks=json.loads((root/"P103-CONFLICTS-DIRECT.json").read_bytes())),indent=2)+"\n")
    (root/"ANNOTATION-DIAGNOSTICS.json").write_text(json.dumps(dict(status="PASS",jar_sha256=sha(jar),
        checked_statuses=statuses,missing_score_file=3,unsupported_aggregation=2,malformed_vector=2,existing_result_byte_preserved=True),indent=2)+"\n")


if __name__=="__main__":
    from pathlib import Path
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("--output",default="P103-qualified");a=p.parse_args();verify(a.root,a.jar,a.output)
