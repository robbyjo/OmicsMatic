"""Compare ten genuine R graphics against the normal Gviz CLI, including original numerical tracks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess

RUNTIME=Path.home()/".local/opt/omicsmatic/gviz"
SCRIPTS=Path(__file__).resolve().parent
CASES=[("human-cpg-bigwig","1.38.4","png"),("human-cpg-bigwig","1.46.1","pdf"),
       ("human-gtf","1.38.4","pdf"),("human-gtf","1.46.1","png"),
       ("source-fusion-style","1.38.4","png"),("source-fusion-style","1.38.4","pdf"),
       ("tabular","1.38.4","png"),("tabular","1.46.1","pdf"),("arcs","1.46.1","png"),("arcs","1.46.1","pdf")]
# External file names are release-bundled original examples. Other tables are from qualify_data.R.
SPECS={
    "human-cpg-bigwig": ("hg19","chr7",26548000,26576500,[("Axis","axis",""),("CpG islands","annotation","cpg.tsv"),
        ("Example signal","bigwig","@test.bw")]),
    "human-gtf": ("hg19","chr1",66999000,67300000,[("Axis","axis",""),("SGIP1 gene model","gene-gtf","@test.gtf")]),
    "source-fusion-style": ("hg19","chr12",2966000,2986000,[("Gene","gene","chr12-gene.tsv"),
        ("Alignments","alignments","@gapped.bam")]),
    "tabular": ("hg38","chr1",100,300,[("Axis","axis",""),("Genes","gene","generic-gene.tsv"),
        ("Intervals","annotation","annotation.tsv"),("Signal","signal","signal.tsv"),
        ("CADD-style points","points","signal.tsv"),("Matrix","heatmap","heat.tsv")]),
    "arcs": ("hg38","chr1",100,300,[("Axis","axis",""),("Ordinary links","links","links.tsv"),
        ("P153 links","p153-links","stranded-links.tsv")])
}
CLASSES={"axis":"GenomeAxisTrack","gene":"GeneRegionTrack","gene-gtf":"ReferenceGeneRegionTrack",
         "annotation":"AnnotationTrack","signal":"DataTrack","points":"DataTrack","heatmap":"DataTrack",
         "bigwig":"DataTrack","alignments":"ReferenceAlignmentsTrack","links":"InteractionTrack","p153-links":"InteractionTrack"}


def call(args,log):
    with log.open("wb") as f:
        subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=600)


def rows(path):
    with path.open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def images(direct,packaged,fmt):
    from PIL import Image, ImageChops
    import pypdfium2
    def raster(p):
        if fmt=="png":
            with Image.open(p) as im: return im.convert("RGB")
        pdf=pypdfium2.PdfDocument(str(p))
        try:
            if len(pdf)!=1: raise ValueError("Expected a one-page PDF")
            page=pdf[0]
            try: return page.render(scale=1.5).to_pil().convert("RGB")
            finally: page.close()
        finally: pdf.close()
    a,b=raster(direct),raster(packaged)
    if a.size!=b.size: raise ValueError("Canvas dimensions disagree")
    different=ImageChops.difference(a,b)
    changed=sum(1 for p in different.getdata() if max(p)>0)
    ink=sum(1 for p in a.getdata() if min(p)<239)
    if ink<500: raise ValueError("Source plot has insufficient visible non-background content")
    return dict(width=a.width,height=a.height,source_nonbackground_pixels=ink,differing_pixels=changed,
                pixels_compared=a.width*a.height,maximum_channel_difference=max(i[1] for i in different.getextrema()))


def original(c,a):
    case,v,fmt=c; key="-".join(c)
    dest=a.work/"direct"/key;dest.mkdir(parents=True)
    call([a.runtimes/v/"bin/Rscript","--vanilla",SCRIPTS/"qualify_direct.R",case,v,fmt,a.work/"controls",dest],dest/"console.log")


def delivered(c,a,root):
    case,v,fmt=c;key="-".join(c);dest=root/key
    if a.action=="packaged": dest.mkdir(parents=True)
    assy,chrom,lower,upper,tracks=SPECS[case]
    r=a.runtimes/v/"bin/Rscript"
    manifest=dest/"input.tsv"
    expected=[]
    with manifest.open("w",newline="",encoding="utf-8") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["name","kind","file"])
        for label,kind,fname in tracks:
            if kind=="axis": p=""; counts=[0,0,0]
            elif fname.startswith("@"):
                p=a.runtimes/v/"library/Gviz/extdata"/fname[1:]
                if kind=="bigwig": n=1000
                elif kind=="alignments":
                    n=int(subprocess.check_output(["samtools","view","-c",p,f"{chrom}:{lower}-{upper}"],text=True))
                else:
                    with p.open() as f:
                        features=[line.split("\t") for line in f if line.strip() and not line.startswith("#")]
                    n=sum(x[0]==chrom and x[2]=="exon" and int(x[3])<=upper and int(x[4])>=lower for x in features)
                counts=[-1,-1,n]
            else:
                p=a.work/"controls"/fname
                all_rows=rows(p); same=[x for x in all_rows if x["chrom"]==chrom]
                hits=[x for x in same if int(x["start"])<=upper and int(x["end"])>=lower]
                counts=[len(all_rows),len(same),len(hits)]
            expected.append((label,kind,counts))
            writer.writerow([label,kind,str(p)])
    cli=["java","-Xmx1g","-jar",a.jar,"gviz","render","--tracks",manifest,"--genome",assy,"--chrom",chrom,
         "--from",str(lower),"--to",str(upper),"--format",fmt,"--version",v,"--out",dest/"run","--rscript",r]
    if case=="source-fusion-style":
        cli+=["--profile","p227-fusion","--highlights",a.work/"controls/highlight.tsv"]
    if a.action=="packaged": call(cli,dest/"packaged.log")
    return compare(c,a,root,expected)


def compare(c,a,root,expected):
    case,v,fmt=c;key="-".join(c)
    direct=a.work/"direct"/key;dest=root/key;res=dest/"run/results"
    run=json.loads((res/"run.json").read_text())
    if run["version"]!=v or run["track_count"]!=len(expected): raise ValueError("Unexpected reported software/track count")
    got=rows(res/"tracks.tsv")
    if len(got)!=len(expected): raise ValueError("Track count mismatch")
    for i,(record,(label,kind,counts)) in enumerate(zip(got,expected),1):
        assert int(record["track_index"])==i and record["kind"]==kind and record["name"]==label
        assert [int(record[k]) for k in ["input_rows","chrom_rows","locus_rows"]]==counts,(key,record,counts)
        assert record["class"]==CLASSES[kind] or (kind=="gene-gtf" and record["class"]=="GeneRegionTrack"),(key,record)
        if counts[2]>0:
            assert int(record["object_locus_rows"])>0 and int(record["object_rows"])>=int(record["object_locus_rows"])
    for n,h in run["outputs_sha256"].items():
        with (res/n).open("rb") as f: assert hashlib.file_digest(f,"sha256").hexdigest()==h
    im=images(direct/("plot."+fmt),res/("plot."+fmt),fmt)
    gene_boxes=int((direct/"gene-box-count.txt").read_text())
    if case in {"human-gtf","source-fusion-style","tabular"}:
        assert gene_boxes>0, "The original plot contains no exon glyph boxes"
    call([a.runtimes/v/"bin/Rscript","--vanilla",SCRIPTS/"qualify_objects.R",direct/"direct.rds",res/"track-objects.rds",
          dest/"objects.json",a.work/"controls",case],dest/"object-comparison.log")
    objects=json.loads((dest/"objects.json").read_text())
    warnings=run["warnings"]
    if case=="source-fusion-style": assert any("title background" in s for s in warnings)
    return {"case":case,"Gviz":v,"format":fmt,"track_rows_checked":len(got),"expected_rows_exact":True,
            "track_objects":objects,"plot":im,"source_drawn_gene_glyphs":gene_boxes,"status":run["status"],"warnings":warnings}


def missing_control(version,a,root):
    dest=root/("typed-metadata-"+version)
    exe=a.runtimes/version/"bin/Rscript"
    if a.action=="packaged":
        dest.mkdir()
        call([exe,"--vanilla",SCRIPTS/"qualify_missing.R","original",dest],dest/"original.log")
        manifest=dest/"input.tsv"
        manifest.write_text("name\tkind\tfile\nGenes\tgene\tmissing.tsv\n")
        call(["java","-Xmx1g","-jar",a.jar,"gviz","render","--tracks",manifest,"--version",version,
              "--genome","hg19","--chrom","chr7","--from","90","--to","280","--format","png",
              "--rscript",exe,"--out",dest/"run"],dest/"packaged.log")
    call([exe,"--vanilla",SCRIPTS/"qualify_missing.R","check",dest],dest/"checked.log")
    return {"Gviz":version,"gene_rows_checked":4,"exon_and_symbol_missing_vs_literal_NA_exact":True,
            "plot":images(dest/"direct.png",dest/"run/results/plot.png","png")}


def main(a):
    if not __debug__: raise ValueError("Run with Python assertions enabled")
    a.work=a.work.resolve();a.runtimes=a.runtimes.resolve()
    if a.action=="original":
        a.work.mkdir(exist_ok=True,parents=True)
        call([a.runtimes/"1.46.1/bin/Rscript","--vanilla",SCRIPTS/"qualify_data.R",a.work/"controls"],a.work/"prepare.log")
        with ThreadPoolExecutor(max_workers=a.workers) as pool: list(pool.map(lambda c:original(c,a),CASES))
    else:
        if not a.jar or not a.report: raise ValueError("Supply --jar and --report")
        a.jar=a.jar.resolve()
        with a.jar.open("rb") as f: sha=hashlib.file_digest(f,"sha256").hexdigest()
        dest=a.work/("packaged-"+sha[:16])
        if a.action=="packaged": dest.mkdir()
        with ThreadPoolExecutor(max_workers=a.workers) as pool:
            typed_fits=[pool.submit(missing_control,v,a,dest) for v in ["1.38.4","1.46.1"]]
            checked=list(pool.map(lambda c:delivered(c,a,dest),CASES))
            typed=[run.result() for run in typed_fits]
        result=dict(jar_sha256=sha,cases=checked,render_count=len(checked),renders_with_pixel_differences=sum(
                    x["plot"]["differing_pixels"]>0 for x in checked),typed_metadata_controls=typed,
                    scope="Human Gviz example data and constructed software controls")
        a.report.write_text(json.dumps(result,indent=2)+"\n")
        if result["renders_with_pixel_differences"] or any(x["plot"]["differing_pixels"] for x in typed):
            raise ValueError("A rendered image differs; inspect the recorded residuals")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["original","packaged","verify-existing"]);p.add_argument("work",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--report",type=Path)
    p.add_argument("--runtimes",type=Path,default=RUNTIME);p.add_argument("--workers",type=int,default=3)
    main(p.parse_args())
