"""Audit the author pipeline and figure, historically pinned transcript definitions and independent GTEx tissue medians."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3
import statistics
import urllib.request
from PIL import Image

STUDY="dbedae20b640a22c7c394a2bbc16be08505db698"
PIPE="04760d1318da98db22bd5c0717ed61da56d08d1c"
FIG="figs/interval_misexp_fig5_final.Rmd"
BOOK="7_mech_dissect/5_other_mechanisms/ropn1b_inversion/misexp_inversion_example.ipynb"
FILES={"study": [FIG,BOOK,"1_data_download/download_data.sh"],"pipeline":["pipelines/rna_seq.nf","modules/rna_seq/tximport.nf",
 "modules/rna_seq/salmon.nf","build_genome_index/build_salmon_index.sh","bin/rna_seq/tximport.R","bin/rna_seq/tximport_oldcontainer.R"]}
def sha(b):return hashlib.sha256(b).hexdigest()
def checkout(root):
    records={}
    for kind,repo,commit in (("study","tvdStichele/interval_misexpression_manuscript",STUDY),
                             ("pipeline","wtsi-hgi/nextflow-pipelines",PIPE)):
        tree=root/(kind+"-tree.json")
        if not tree.exists():
            with urllib.request.urlopen(f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1") as r:tree.write_bytes(r.read())
        t=json.loads(tree.read_bytes());assert t["sha"]==commit and not t["truncated"]
        manifest={e["path"]:e for e in t["tree"]}
        for n in FILES[kind]:
            p=root/n;u=f"https://raw.githubusercontent.com/{repo}/{commit}/{n}"
            if not p.exists():
                p.parent.mkdir(exist_ok=True,parents=True)
                with urllib.request.urlopen(u) as r:p.write_bytes(r.read())
            b=p.read_bytes();gid=hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
            assert gid==manifest[n]["sha"]
            records[n]=dict(url=u,git_blob=gid,sha256=sha(b),bytes=len(b))
    return records

def figure(im):
    # Journal Figure 5G. Calibrate colors from the legend and use only the displayed non-carrier average.
    labels=["ENST00000511862.5","ENST00000251776.8","ENST00000508088.1","ENST00000511082.1","ENST00000513830.5",
            "ENST00000504401.1","ENST00000505382.5","ENST00000511035.5","ENST00000510450.1"]
    assert im.size==(739,1041)
    colors=[im.getpixel((585,y)) for y in [548,566,584,602,620,638,656,674,687]]
    assert len(set(colors))==len(colors)
    def bars(y):
        result=dict.fromkeys(labels,0)
        for x in range(248,547):
            v=im.getpixel((x,y))
            j=min(range(9),key=lambda k:sum((q-r)**2 for q,r in zip(v,colors[k])))
            result[labels[j]]+=1
        return result
    samples=[bars(y) for y in range(683,689)]
    mid=bars(685);n=sum(mid.values());assert n==299
    if max(max(abs(b[k]-mid[k]) for k in mid) for b in samples)>3:raise ValueError("Check plot calibration")
    return dict(legend_transcripts=labels,noncarrier_average_approx_pct={k:round(100*v/n,2) for k,v in mid.items()},
                inspected_columns=[248,546],primary_pixel_row=685,sensitivity_rows=[683,688],bar_pixels=n,
                maximum_percentage_point_shift_over_rows=max(100*abs(b[k]-mid[k])/n for k in mid for b in samples),
                resolution="Approximately one percentage point including raster boundaries; the source percentage table is unavailable.")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for n in ("sources","references","ensdb","out"):parser.add_argument("--"+n,required=True,type=Path)
    a=parser.parse_args();s=a.sources;r=a.references;records=checkout(s)
    script=(s/"bin/rna_seq/tximport.R").read_text()
    assert 'query(AnnotationHub(), c(args[1], "Homo sapiens"))' in script and "queries[[1]]" in script and "Tx[,c(9,7)]" in script
    assert not any(n in script for n in ["BiocFileCache","BiocGenerics"])
    assert "Ensembl 99 EnsDb" in (s/"modules/rna_seq/tximport.nf").read_text()
    cells=json.loads((s/BOOK).read_bytes())["cells"];source=lambda i:"".join(cells[i]["source"])
    assert "gencode.v31.annotation.sorted.gtf.gz" in source(13) and ".isin(misexp_gene_transcript_ids)" in source(14)
    assert "sum(axis=1)" in source(15) and "100" in source(15)
    assert any("Number of RNA IDs: 10" in "".join(o.get("text",[])) for o in cells[16]["outputs"])
    rmd=(s/FIG).read_text()
    order=re.findall(r'ENST[0-9]+\.[0-9]+',re.search(r'transcript_order <- c\((.*?)\)',rmd,re.S)[1])
    assert len(order)==9
    gtf={}
    with gzip.open(r/"gencode.v31.annotation.gtf.gz","rt") as f:
        for line in f:
            if 'gene_id "ENSG00000114547.' in line and line.split("\t")[2]=="transcript":
                q=line.split("\t");gid=re.search(r'transcript_id "([^"]+)"',q[8])[1];gtf[gid]=[q[0],int(q[3]),int(q[4]),q[6]]
    with sqlite3.connect(a.ensdb.resolve().as_uri()+"?mode=ro",uri=True) as db:
        ens={t for t, in db.execute("select tx_id_version from tx where gene_id='ENSG00000114547'")}
    assert set(gtf)==ens and len(ens)==10 and ens-set(order)=={"ENST00000514116.6"}
    lim=(125966617,125980782)
    for gene,(chrom,lo,hi,strand) in gtf.items():assert chrom=="chr3" and strand=="+"
    fig=figure(Image.open(r/"gr5.jpg").convert("RGB"));assert set(fig["legend_transcripts"])==set(order)
    gt={}
    for tissue in ["Whole_Blood","Testis"]:
        d=json.loads((r/(tissue+"-ROPN1B-v8.json")).read_bytes())["data"]
        assert len(d)==10 and all(x["unit"]=="TPM" and x["gencodeId"]=="ENSG00000114547.9" and x["tissueSiteDetailId"]==tissue for x in d)
        q={x["transcriptId"]:x["median"] for x in d};total=sum(q.values())
        gt[tissue]=dict(source_median_tpm=q,total_of_transcript_medians=total,matches_with_v31=len(set(q)&ens),
                        normalized_tissue_medians={k:v/total for k,v in q.items()} if total else None,
                        aggregation="Normalized tissue medians and mean within-person proportions have distinct denominators.")
    result=dict(status="PASS",sources=records,query="Ensembl 99 EnsDb; Homo sapiens; first match",
      index_release="GRCh38 cDNA named; Salmon source filename has no embedded release",gencode31=gtf,ensdb99_versions=sorted(ens),
      figure5G=dict(**fig,author_order=order,canonical_omitted="ENST00000514116.6",reported_carriers=10,
                    inversion_grch38=list(lim),transcripts_within_inversion=sorted(k for k,(_,lo,hi,_) in gtf.items() if lim[0]<=lo and hi<=lim[1])),
      direct_carrier_normalization_source="Notebook uses exact GENCODE v31 transcript versions and TPM from quant.sf; denominator is all selected ROPN1B transcript TPM for that carrier.",
      gtex_v8=gt,controlled_rna="EGAD00001008015",participant_values_exported=False)
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":main()
