"""Verify precomputed transcript scores on published human annotations using the normal CLI."""
import argparse, collections, csv, gzip, hashlib, json, math, re, subprocess, zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

def read(path):
    op=gzip.open if str(path).endswith(".gz") else open
    with op(path,"rt") as f:return list(csv.DictReader(f,delimiter="\t"))

def table(path,header,rows):
    with path.open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(header);w.writerows(rows)

def sha(path):
    with open(path,"rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def worksheet(root,book):
    assert sha(book)=="97ef32db7a98d80c9da5ebe045743e20f2ec3eeb73b330fe032d9cc5ec927e5b"
    ns="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(book) as z:
        ss=["".join(v.itertext()) for v in ET.fromstring(z.read("xl/sharedStrings.xml"))];rows=[]
        for row in ET.fromstring(z.read("xl/worksheets/sheet3.xml")).iter(ns+"row"):
            values={}
            for cell in row:
                s=cell.findtext(ns+"v")
                if s is not None:values[re.sub(r"\d","",cell.get("r",""))]=ss[int(s)] if cell.get("t")=="s" else s
            rows.append(values)
    keys={v:k for k,v in rows[0].items()}
    names=["chr","pos","ref","alt","hg19_chr","hg19_pos","aaref","aaalt","aapos","Ensembl_transcriptid","Ensembl_proteinid","HGVSp_VEP","VEST4_score","VEST4_rankscore"]
    data=[[r[keys[k]] for k in names] for r in rows[1:]];assert len(data)==11
    table(root/"P174-S5.tsv",names,data)
    table(root/"coords.tsv",["chrom","pos","ref","alt"],[r[:4] for r in data])

def direct(rows):
    grouped=collections.defaultdict(list)
    for row in rows:
        key=tuple(row[k] for k in ("#chr","pos(1-based)","ref","alt"))
        group=grouped[key];tx=row["Ensembl_transcriptid"].split(";");record=1 if not group else group[-1]["source_record"]+1
        def vec(name):
            s=row[name]
            return ["NA"]*len(tx) if s=="." else [x if x!="." else "NA" for x in s.split(";")]
        for i,(t,p,a,h,s) in enumerate(zip(tx,vec("Ensembl_proteinid"),vec("aapos"),vec("HGVSp_VEP"),vec("VEST4_score"),strict=True),1):
            group.append(dict(source_record=record,transcript_slot=i,Ensembl_transcriptid="NA" if t=="." else t,
                Ensembl_proteinid=p,aaref=row["aaref"].replace(".","NA"),aapos=a,aaalt=row["aaalt"].replace(".","NA"),
                HGVSp_VEP=h,VEST4_score=s,dbNSFP_variant_rankscore="NA" if row["VEST4_rankscore"]=="." else row["VEST4_rankscore"]))
    return grouped

def verify(a):
    root=a.work;src=root/"dbNSFP4.7a-chr11-measured.tsv.gz";comparison={};prods=root/a.output;prods.mkdir(exist_ok=False)
    paper=read(root/"P174-S5.tsv");original=direct(read(src))
    queries=root/"all-queries.tsv";table(queries,["chrom","pos","ref","alt"],list(original.keys()))
    indexed=root/"dbNSFP4.7a-tabix.tsv.gz"
    with gzip.open(src,"rb") as raw,indexed.open("wb") as output:
        subprocess.run(["bgzip","-c"],input=raw.read(),stdout=output,check=True)
    subprocess.run(["tabix","-f","-s","1","-b","2","-e","2",str(indexed)],check=True)
    def call(label,query,tablefile,opts=(),build="GRCh38",code=0):
        out=prods/label
        cmd=["java","-jar",str(a.jar),"vest4","annotate","--input",str(query),"--dbnsfp",str(tablefile),
             "--build",build,"--out",str(out),*map(str,opts)]
        run=subprocess.run(cmd,capture_output=True,text=True)
        assert run.returncode==code,(label,run.stdout,run.stderr)
        status=json.loads((out/"analysis-status.json").read_bytes());assert status["exit_code"]==code
        return out
    for label,db,aggregate in [("stream",src,"none"),("tabix-max",indexed,"max"),("tabix-mean",indexed,"mean")]:
        out=call(label,queries,db,["--aggregate",aggregate]);stored=read(out/"transcripts.tsv");answers=read(out/"annotations.tsv")
        actual=collections.defaultdict(list)
        for r in stored:actual[tuple(r[k] for k in ["chrom","pos","ref","alt"])].append(r)
        assert list(actual)==list(original.keys()) and len(answers)==len(original)
        missing=finite=rank=0;worst=0
        for summary,key in zip(answers,original,strict=True):
            expected=original[key];got=actual[key];assert len(expected)==len(got)
            numbers={}
            for x,y in zip(expected,got,strict=True):
                for field,val in x.items():assert str(val)==y[field],(label,field,val,y[field])
                ident=tuple(x[name] for name in ["Ensembl_transcriptid","Ensembl_proteinid","aaref","aapos","aaalt"])
                if x["VEST4_score"]!="NA" and ident[0]!="NA":
                    n=float(x["VEST4_score"]);assert numbers.setdefault(ident,n)==n;finite+=1
                else:missing+=1
                rank+=x["dbNSFP_variant_rankscore"]!="NA"
            assert summary["finite_effects"]==str(len(numbers))
            if numbers and aggregate!="none":
                expected=max(numbers.values()) if aggregate=="max" else math.fsum(numbers.values())/len(numbers)
                difference=abs(expected-float(summary["aggregated_score"]));assert difference<3e-16
                worst=max(worst,difference)
            else:assert summary["aggregated_score"]=="NA"
        comparison[label]=dict(input_alleles=len(answers),matched_slots=len(stored),finite_transcript_scores=finite,
                               missing_slots=missing,stored_variant_rank_cells=rank,max_aggregate_abs_difference=worst)
    for build,chrname,posname,extra in [("GRCh38","chr","pos",[]),("GRCh37","hg19_chr","hg19_pos",["--reference",root/"GRCh37.fa.gz"])]:
        q=root/(build+"-selected.tsv")
        table(q,["chrom","pos","ref","alt","transcript","protein","aaref","aapos","aaalt"],
              [[r[n] for n in (chrname,posname,"ref","alt","Ensembl_transcriptid","Ensembl_proteinid","aaref","aapos","aaalt")] for r in paper])
        dest=call(build+"-selected",q,indexed,extra+["--aggregate","max"],build)
        details=read(dest/"transcripts.tsv");summaries=read(dest/"annotations.tsv")
        assert len(details)==len(summaries)==11
        worst=max(abs(float(x["VEST4_score"])-float(y["VEST4_score"])) for x,y in zip(details,paper,strict=True));assert worst<1e-14
        for x,y in zip(details,paper,strict=True):
            assert [x[n] for n in ("Ensembl_transcriptid","Ensembl_proteinid","aaref","aapos","aaalt")]==[y[n] for n in ("Ensembl_transcriptid","Ensembl_proteinid","aaref","aapos","aaalt")]
        ranks=sum(abs(float(x["dbNSFP_variant_rankscore"])-float(y["VEST4_rankscore"]))<1e-8 for x,y in zip(details,paper,strict=True))
        comparison[build+"-selected"]=dict(study_alleles=11,exact_transcript_protein_and_amino_acid=11,reported_score_tolerance_1e_14=11,
                                           max_score_difference=worst,ranks_matching_study_at_1e_8=ranks)
    for label,args in [("secondary-index",["-s","8","-b","9","-e","9"]),("zero-based",["-0","-s","1","-b","2","-e","2"])]:
        axis=root/(label+"-control.tsv.gz")
        import shutil
        shutil.copyfile(indexed,axis)
        subprocess.run(["tabix","-f",*args,str(axis)],check=True)
        dest=call(label,root/"GRCh38-selected.tsv",axis,["--aggregate","max"])
        assert "another column or coordinate convention" in (dest/"WARNINGS.md").read_text()
        matched=prods/"GRCh38-selected"
        for name in ["annotations.tsv","transcripts.tsv"]:
            assert (dest/name).read_bytes()==(matched/name).read_bytes()
        comparison[label]=dict(study_alleles=11,numeric_and_transcript_tables_byte_identical=True,streaming_fallback_warning=True)
    ds=call("P174-unfiltered",root/"coords.tsv",indexed,["--aggregate","max"])
    results=read(ds/"annotations.tsv");assert len(results)==11
    comparison["P174-unfiltered"]=dict(alleles=11,available_slots=len(read(ds/"transcripts.tsv")),
        maxima_equal_published=sum(abs(float(x["aggregated_score"])-float(y["VEST4_score"]))<1e-12 for x,y in zip(results,paper,strict=True)))
    assert comparison["P174-unfiltered"]==dict(alleles=11,available_slots=37,maxima_equal_published=0)
    return dict(status="PASS",jar_sha256=sha(a.jar),source_subset_sha256=sha(src),source_release="dbNSFP academic 4.7a",
                source_match=json.loads((root/"REFERENCE-SLICE.json").read_bytes()),profiles=comparison)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["source","compare"]);p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path);p.add_argument("--output",default="qualified");p.add_argument("--book",type=Path)
    args=p.parse_args()
    if args.mode=="source":worksheet(args.work,args.book)
    else:(args.work/"ANNOTATION-COMPARISON.json").write_text(json.dumps(verify(args),indent=2)+"\n")
