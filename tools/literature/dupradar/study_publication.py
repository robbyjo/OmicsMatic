"""Audit original QC supplement labels, biological data access and the authors' publicly listed code."""
import argparse
import base64
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import urllib.parse
import urllib.request
from xml.etree import ElementTree as ET
import zipfile
from study_inputs import sha

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC11639091.1/"
SHARE="https://hmgubox2.helmholtz-muenchen.de"
DAV="/public.php/webdav/"
TERMS=re.compile(r"dupRadar|analyzeDuprates|duprateExp|markDuplicates|Duplication_pct_fastp",re.I)
FIGURE_LABELS=["Duplication_pct_fastp","GC_content_fastp","Q30_rate_fastp","Uniquely_mapped_pct_star","rRNA","cds_exons_tag_pct","Assigned_to_features_pct","Total_reads_rseqc"]
def load_dav(path,method):
    encoded=base64.b64encode(b"Manuscript_code:").decode()
    req=urllib.request.Request(SHARE+urllib.parse.quote(path,safe="/%"),method=method,headers={"Depth":"1","Authorization":"Basic "+encoded})
    with urllib.request.urlopen(req,timeout=90) as response:return response.read()
def audit(stage):
    from pypdf import PdfReader
    refs=stage/"refs"
    refs.mkdir(exist_ok=True)
    for n,digest in [("mmc1.pdf","312637a1105c0ec0b7063dc81b97f4ee830c9d2edfd108921b63dfafc990214b"),
                     ("mmc2.xlsx","3ab315b900fad79212c9b9f0e3cdfcc8ce97c966f95ed92cf0ff556f7fe53c70")]:
        path=refs/n
        if not path.exists():urllib.request.urlretrieve(PMC+n,path)
        assert sha(path)==digest
    pdf=PdfReader(refs/"mmc1.pdf")
    assert len(pdf.pages)==30
    fig=pdf.pages[1]
    assert "Figure S1" in fig.extract_text()
    raster=fig["/Resources"]["/XObject"]["/X1"];buf=raster.get_data()
    assert raster["/Width"]==1431 and raster["/Height"]==977 and len(buf)==1431*977*3
    pages=[p.extract_text() or "" for p in pdf.pages]
    assert not any(re.search("dupRadar|analyzeDuprates",p,re.I) for p in pages)
    book=zipfile.ZipFile(refs/"mmc2.xlsx")
    strings=["".join(k.itertext()).strip() for k in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    sheet=ET.fromstring(book.read("xl/worksheets/sheet2.xml"))
    rownames=[]
    for r in sheet.findall(".//{*}row"):
        a=next((v for v in r.findall("{*}c") if re.match(r"A[0-9]+$",v.get("r",""))),None)
        if a is not None and a.get("t")=="s":
            rownames.append(strings[int(a.find("{*}v").text)])
    assert len([x for x in rownames if any(t in x for t in ("(RSeQC)","(STAR)","(FeatureCounts)","(fastp)","(RIN)"))])==7
    assert not any("dup" in x.lower() for x in rownames)
    inventory=set()
    for directory in (DAV,DAV+"functions/",DAV+"jupyter_notebooks/",DAV+"public_gene_lists/"):
        tree=ET.fromstring(load_dav(directory,"PROPFIND"))
        inventory.update(urllib.parse.unquote(n.text) for n in tree.findall(".//{*}href"))
    sources=sorted(n for n in inventory if n.lower().endswith((".ipynb",".r",".sh",".py",".smk")))
    def inspect(n):
        b=load_dav(n,"GET")
        if n.endswith(".ipynb"):
            cells=["".join(c.get("source",[])) for c in json.loads(b)["cells"] if c.get("cell_type")=="code"]
        else:cells=[b.decode(errors="replace")]
        fields=dict(path=n,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),
                    matching_terms=sorted({m.group() for cell in cells for m in TERMS.finditer(cell)}))
        if n.endswith("/1_Filtering_lowly_expressed_genes_and_checking_sample_outliers.ipynb"):
            notebook=json.loads(b)["cells"]
            txt=lambda i:"".join(notebook[i]["source"])
            assert "cartilage_info_counts_raw.RData" in txt(5) and "Duplication_pct_fastp" in txt(29)
            assert "Duplication_pct_picard_dupradar" in txt(41) and "PCAplots_stats" in txt(42) and "FigureS3" in txt(44)
            fields["notebook_QC_provenance"]=dict(zero_based_cells={"input":5,"S1_metrics":29,"S3_metrics":41,"S3_plot":42,"S3_output":44},
                S3_variable="Duplication_pct_picard_dupradar",input_path="../data/cartilage_info_counts_raw.RData",
                source_scope="The figure uses a per-sample numeric covariate from a separate input object.")
        return fields
    with ThreadPoolExecutor(4) as pool:code=list(pool.map(inspect,sources))
    assert not any(n.endswith("/cartilage_info_counts_raw.RData") for n in inventory)
    s3=pdf.pages[3];assert "Figure S3" in s3.extract_text()
    img=s3["/Resources"]["/XObject"]["/X1"]
    assert img["/Width"]==1382 and img["/Height"]==1478
    fig3=dict(source=PMC+"mmc1.pdf",page=4,panel="bottom right",raster_sha256=hashlib.sha256(img.get_data()).hexdigest(),
              colour="Duplication_pct_picard_dupradar",visible_colour_legend_ticks=[0.2,0.4,0.6,0.8],
              x_axis="PC1 (29.81%)",y_axis="PC2 (11.01%)",
              interpretation="The public panel displays a sample-level covariate on an expression PCA. The ticks are printed scale marks; individual values, a percentage conversion, and an expression-by-gene dupRadar model are unspecified.")
    return dict(status="PASS",supplementary_figure_S3=fig3,study="P182",article="10.1016/j.ajhg.2024.10.019",
        supplementary_figure=dict(source=PMC+"mmc1.pdf",sha256=sha(refs/"mmc1.pdf"),page=2,
             raster_sha256=hashlib.sha256(buf).hexdigest(),width=1431,height=977,
             inspected_axis_labels=dict(zip("ABCDEFGH",FIGURE_LABELS)),duplication_panel="A",
             explicit_panel_A_measurement="fastp duplicate percentage after study QC, by sequencing batch"),
        supplementary_table=dict(source=PMC+"mmc2.xlsx",sha256=sha(refs/"mmc2.xlsx"),sheet="Cartilage_samples_techincal_cov",
             source_column_A=rownames,study_samples=498,duplicate_metric_present=False),
        author_share="https://hmgubox.helmholtz-muenchen.de/index.php/s/Manuscript_code",
        inspected_public_entries=len(inventory),code_files_checked=code,
        public_BAM_or_dupRadar_result_filenames=[n for n in sorted(inventory) if re.search(r"[.]bam(?:[.]bai)?$|dupradar|duprateExp",n,re.I)],
        controlled_study_data_first_three_batches=["EGAD00001005215","EGAD00001003355","EGAD00001001331"],
        study_dupRadar_matrix_or_fit_available_in_inspected_sources=False,
        caveat="The three study accessions cover sequencing batches 1–3. The article reports summary data for five batches. Numerical dupRadar metrics, versions and marking commands remain unspecified.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args()
    (a.stage/"STUDY-PUBLICATION.json").write_text(json.dumps(audit(a.stage),indent=2)+"\n")
