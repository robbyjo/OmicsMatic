"""Compare packaged counting with the specified original releases and merge the published eight human gene-hit tables."""
import argparse
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import zipfile

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def run_cli(jar, output, args, expected=0):
    run=subprocess.run(["java","-jar",str(jar),"feature-counts",*map(str,args),"--out",str(output)],capture_output=True,text=True)
    if run.returncode!=expected:
        notice=output/"WARNINGS.md"
        raise RuntimeError(run.stderr+(notice.read_text() if notice.exists() else ""))

def table(path, comment=False):
    with path.open() as stream:
        lines=(s for s in stream if not (comment and s.startswith("#")))
        return list(csv.DictReader(lines,delimiter="\t"))

def compare_count(jar,root,out,edition,unit,peaks=False):
    label=edition+"-"+unit+("-peaks" if peaks else "")
    dest=out/label
    native=root/edition/"bin/featureCounts"
    annotation=root/"Homo_sapiens.GRCh37.75_subset.gtf"
    bams=[root/(acc+"_subset.bam") for acc in ("SRR1039508","SRR1039509")]
    manifest=out/"alignments.tsv"
    manifest.write_text("sample\talignment\tstrand\n"+"".join(f"S{i}\t{bam}\t0\n" for i,bam in enumerate(bams)))
    args=["--method","count","--edition",edition,"--home",native.parent.parent,"--inputs",manifest,
          "--annotation",annotation,"--library","paired","--unit",unit]
    if peaks:
        annotation=out/"interval-controls.saf"
        with annotation.open("w") as stream:
            stream.write("GeneID\tChr\tStart\tEnd\tStrand\n")
            for i in range(50):
                stream.write(f"region{i+1}\t1\t{11000001+8000*i}\t{11008000+8000*i}\t.\n")
        args[args.index("--annotation")+1]=annotation
        args.extend(["--format","SAF"])
    run_cli(jar,dest,args)
    ref=out/(label+".direct.tsv")
    direct=[str(native),"-a",str(annotation),"-o",str(ref),"-t","exon","-g","gene_id","-s","0","-T","1"]
    if peaks:
        direct.extend(["-F","SAF"])
    if edition in ("2.0.3","2.1.1"):
        direct.append("-p")
        if unit=="fragments":
            direct.append("--countReadPairs")
    elif unit=="fragments":
        direct.append("-p")
    direct.extend(map(str,bams))
    with (out/(ref.name+".log")).open("w") as log:
        subprocess.run(direct,stdout=log,stderr=subprocess.STDOUT,check=True)
    original={r["Geneid"]:r for r in table(ref,True)}
    got={r["feature_id"]:r for r in table(dest/"counts.tsv")}
    assert original.keys()==got.keys() and got
    for gene,row in got.items():
        assert original[gene]["Length"]==row["length"]
        for i,bam in enumerate(bams):
            assert original[gene][str(bam)]==row["S"+str(i)]
    summary={r["Status"]:r for r in table(Path(str(ref)+".summary"))}
    js={r["status"]:r for r in table(dest/"assignment-summary.tsv")}
    assert summary.keys()==js.keys()
    for status in summary:
        for i,bam in enumerate(bams):
            assert summary[status][str(bam)]==js[status]["S"+str(i)]
    return dict(features=len(got),counts_compared=len(bams)*len(got),assignment_categories=len(js),
                assigned=[int(js["Assigned"]["S"+str(i)]) for i in range(len(bams))],count_mismatches=0,summary_mismatches=0)

def controls(jar,root,out):
    manifest=out/"junction-input.tsv"
    manifest.write_text("sample\talignment\tstrand\nS\t"+str(root/"single.bam")+"\t0\n")
    args=["--method","count","--library","single","--unit","reads","--inputs",manifest,
          "--annotation",root/"features.gtf","--nh-policy","assume-unique","--junctions","true"]
    result={}
    for edition in ("1.5.2","2.0.3"):
        home=root/edition
        target=out/("junction-"+edition)
        run_cli(jar,target,[*args,"--edition",edition,"--home",home])
        direct=out/("direct-junction-"+edition)
        subprocess.run([str(home/"bin/featureCounts"),"-J","-a",str(root/"features.gtf"),"-o",str(direct),str(root/"single.bam")],
                       stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
        original=table(Path(str(direct)+".jcounts")); actual=table(target/"junction-counts.tsv")
        assert original and [list(r.values()) for r in original]==[list(r.values()) for r in actual]
        result[edition]=len(original)
    for name,home,edition,code in (("wrong-edition","2.0.3","1.5.2",3),("unsupported-junction","1.4.6","1.4.6",2)):
        dest=out/name
        run_cli(jar,dest,[*args,"--edition",edition,"--home",root/home],code)
        assert (dest/"WARNINGS.md").is_file() and not (dest/"counts.tsv").exists()
        result[name]=code
    return result

def compare_deposit(jar,root,out):
    archive=root/"paper.zip"
    assert digest(archive)=="8ce6a4ea8e1ffe29c1bb2fe3a8a360be346bec2f84961de564c1181a328c17db"
    lines=["sample\ttable\tcolumn"]
    sources={}
    groups=("iPSC","NPC")
    with zipfile.ZipFile(archive) as z:
        for name in sorted(z.namelist()):
            if name.startswith("hit-counts/") and name.endswith(".counts.txt"):
                f=out/Path(name).name
                with z.open(name) as src, f.open("xb") as dst:
                    shutil.copyfileobj(src,dst)
                sample=f.name.removesuffix(".counts.txt")
                lines.append(f"{sample}\t{f.name}\t{sample}")
                sources[sample]=digest(f)
        assert len(sources)==8
        manifest=out/"tables.tsv"
        manifest.write_text("\n".join(lines)+"\n")
        dest=out/"study-merge"
        run_cli(jar,dest,["--method","merge","--inputs",manifest])
        with (dest/"counts.tsv").open() as stream:
            rows={r["feature_id"]:r for r in csv.DictReader(stream,delimiter="\t")}
        exports={}
        for group in ("all",*groups):
            name="hit-counts/raw_counts.csv" if group=="all" else f"DEG/deseq2/{group}-control-vs-{group}-SMS/counts/raw_counts.csv"
            selected=[s for s in sources if group=="all" or s.startswith(group+"-")]
            # The authors' combined CSV uses R's dotted column names. The DESeq2 CSVs preserve hyphens.
            aliases={s:(s.replace("-",".") if group=="all" else s) for s in selected}
            with z.open(name) as src, io.TextIOWrapper(src,encoding="utf-8-sig",newline="") as stream:
                reader=csv.DictReader(stream)
                seen=set(); mismatches=0; absent=0; matched=0
                for r in reader:
                    gene=r[reader.fieldnames[0]]
                    assert gene not in seen
                    seen.add(gene)
                    if gene not in rows:
                        absent+=1
                        continue
                    for sample,label in aliases.items():
                        mismatches+=int(Decimal(r[label])!=Decimal(rows[gene][sample]))
                        matched+=1
            assert matched>0 and mismatches==0 and absent==0
            extra=rows.keys()-seen
            assert len(extra)==92 and all(gene.startswith("ERCC-") for gene in extra)
            exports[group]=dict(file=name,samples=len(selected),matched_values=matched,count_differences=mismatches,
                                only_reference_genes=absent,only_hit_table_genes=len(extra),all_extra_ids_are_ERCC=True)
    return dict(samples=len(sources),genes=len(rows),input_sha256=sources,comparisons=exports)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("jar",type=Path);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--editions",nargs="+",required=True)
    a=p.parse_args();root=a.root.resolve();out=a.out.resolve();out.mkdir()
    q={"jar_sha256":digest(a.jar),"editions":{}}
    for edition in a.editions:
        q["editions"][edition]={unit:compare_count(a.jar.resolve(),root,out,edition,unit) for unit in ("reads","fragments")}
    q["saf_intervals"]=compare_count(a.jar.resolve(),root,out,"1.4.6","reads",peaks=True)
    assert q["saf_intervals"]["features"]==50 and all(q["saf_intervals"]["assigned"])
    q["controls"]=controls(a.jar.resolve(),root,out)
    q["study"]=compare_deposit(a.jar.resolve(),root,out)
    (out/"comparison.json").write_text(json.dumps(q,indent=2)+"\n")
    print(json.dumps(q["study"]["comparisons"]))

if __name__=="__main__":
    main()
