"""Compare independently generated discovery, alignment and FusionInspector scientific tables."""
from collections import Counter
import csv,gzip,json,subprocess,sys
from pathlib import Path
from original_profiles import RUNTIME,SAMPLES
from original_references import digest,save
PROFILES=("mcf7","bt474","k562","skbr3","junctions","permissive","empty","validate","inspect","validate-empty")
LISTS={"JunctionReads","SpanningFrags","LeftContraryReads","RightContraryReads"}

def compare(x,y):
    def rows(path):
        with path.open() as stream:
            table=csv.reader(stream,delimiter="\t",quoting=csv.QUOTE_NONE)
            header=next(table); records=list(table)
        canonical=[]
        for row in records:
            assert len(row)==len(header)
            values=[]
            for col,v in zip(header,row):
                if col in LISTS:
                    v=",".join(sorted(v.split(",")))
                elif col=="annots" and v.startswith("["):
                    v=json.dumps(sorted(json.loads(v)),separators=(",",":"))
                values.append(v)
            canonical.append(tuple(values))
        return header,records,canonical
    ah,ar,ac=rows(x);bh,br,bc=rows(y)
    assert ah==bh,(x.name,ah,bh)
    if Counter(ac)!=Counter(bc):
        raise ValueError(f"{x.name}: {sum((Counter(ac)-Counter(bc)).values())} different scientific rows")
    return dict(file=x.name,rows=len(ar),columns=len(ah),raw_identical=digest(x)==digest(y),all_scientific_rows_equal=True)

def alignment(x,y):
    def load(p):
        lines=p.read_text().splitlines()
        assert lines[-1].startswith("# Nreads ")
        return Counter(v for v in lines if v and not v.startswith("#")),lines[-1]
    a,ax=load(x);b,bx=load(y)
    assert a==b and ax==bx
    return {"alignment_rows_including_header":sum(a.values()),"nreads":int(ax.split()[2]),"all_mapping_records_equal":True}

def paired_fragments(sample):
    def ids(side):
        path=RUNTIME/"testing/data"/(SAMPLES[sample]+f"_{side}.fq.gz")
        with gzip.open(path,"rt") as stream:
            for header in stream:
                seq=next(stream).rstrip();separator=next(stream);quality=next(stream).rstrip()
                assert header.startswith("@") and separator.startswith("+") and len(seq)==len(quality)
                yield header[1:].split()[0].removesuffix("/"+str(side))
    first=list(ids(1));second=list(ids(2))
    assert first==second
    return len(first)

def inspector_evidence(direct,pack):
    results=[]
    for file in ("finspector.consolidated.bam","finspector.junction_reads.bam","finspector.spanning_reads.bam"):
        def records(root):
            lines=subprocess.check_output(["samtools","view",str(root/file)]).splitlines()
            values=(v.split(b"\t") for v in lines)
            return Counter(tuple(v[:11]+sorted(v[11:])) for v in values)
        a,b=records(direct),records(pack)
        assert a==b,(file,sum((a-b).values()),sum((b-a).values()))
        results.append(dict(file=file,alignment_records=sum(a.values()),all_sam_fields_equal=True))
    report="finspector.fusion_inspector_web"
    a=json.loads((direct/(report+".json")).read_text())
    b=json.loads((pack/(report+".json")).read_text())
    html=[(folder/(report+".html")).read_bytes() for folder in [direct,pack]]
    assert all(b"var tableJson" in contents for contents in html)
    return dict(alignments=results,report_json_equal=a==b,html_generated=True,html_byte_identical=html[0]==html[1])

def main(d,jar):
    discovery=[];inspections=[]
    for n in PROFILES:
        direct=d/"direct"/n;out=d/"packaged"/n;pack=out/"original"
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==0
        files=sorted(direct.glob("star-fusion.fusion_predictions*.tsv"))
        assert len(files)==(3 if n=="bt474" else 2)
        results=[compare(x,pack/x.name) for x in files]
        with (out/"summary.tsv").open() as stream:summary=next(csv.DictReader(stream,delimiter="\t"))
        assert int(summary["candidates"])==results[0]["rows"]
        case=dict(profile=n,candidates=int(summary["candidates"]),tables=results)
        if n in SAMPLES:
            case["junctions"]=alignment(direct/"Chimeric.out.junction",pack/"Chimeric.out.junction")
            case["observed_paired_fragments"]=paired_fragments(n)
            assert case["junctions"]["nreads"]==case["observed_paired_fragments"]
        discovery.append(case)
        if n in ("validate","inspect","validate-empty"):
            mode=n.removesuffix("-empty")
            folder="FusionInspector-"+mode
            fi=sorted((direct/folder).glob("finspector.FusionInspector.fusions*.tsv"))
            if n=="validate-empty":
                assert not fi and summary["inspector_status"]=="no-input-candidates" and summary["inspector_candidates"]==""
            else:
                assert len(fi)>=2 and summary["inspector_status"] in ("completed","header-only")
            compare_fi=[compare(x,pack/folder/x.name) for x in fi]
            inspection=dict(profile=n,mode=mode,status=summary["inspector_status"],candidates=int(summary["inspector_candidates"]) if summary["inspector_candidates"] else None,tables=compare_fi)
            if compare_fi:inspection["evidence"]=inspector_evidence(direct/folder,pack/folder)
            inspections.append(inspection)
    save(d/"ORIGINAL-COMPARISON.json",dict(status="PASS",release="1.10.1",fusioninspector_release="2.6.0",jar_sha256=digest(jar),
         dataset="Public authors' measured human MCF7, BT474, K562 and SKBR3 RNA read subsets. Regional selection and prior support enrichment limit interpretation of FFPM and detection rates.",
         discovery_profiles=discovery,inspection_profiles=inspections,
         equivalence="All fields with row multiplicities. Comma-separated evidence identifiers and source annotations are compared by membership including multiplicity. Raw byte equality is also recorded."))
if __name__=="__main__":main(*map(lambda x:Path(x).resolve(),sys.argv[1:]))
