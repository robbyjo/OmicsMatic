"""Verify the source code frontier, reported Figure 2B partition and figure/table reconciliation."""
import argparse
import hashlib
import json
import re
import urllib.parse as urlparse
import urllib.request as request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import pymupdf

BASE="https://gitlab.svi.edu.au/api/v4/projects/388/repository/"
COMMIT="035c9cf8c55bca4aa09152ff713eb2a54125b7df"

def fetch_tree_entry(entry):
    name=entry["path"]
    data=request.urlopen(BASE+"files/"+urlparse.quote(name,safe="")+"/raw?ref="+COMMIT,timeout=30).read()
    text=data.decode("utf8",errors="replace")
    found=[n for n,line in enumerate(text.splitlines(),1) if re.search(r"\b(liftOver|import\.chain|chainFile|hg19ToHg38)\b",line,re.I)]
    return {"path":name,"git_blob":entry["id"],"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"conversion_token_lines":found}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    entries=json.load(request.urlopen(BASE+"tree?recursive=true&per_page=100&ref="+COMMIT,timeout=30))
    blobs=[entry for entry in entries if entry["type"]=="blob"]
    with ThreadPoolExecutor(max_workers=4) as ex: scans=list(ex.map(fetch_tree_entry,blobs))
    paper=a.stage/"raw/P201.pdf"
    if pymupdf.VersionBind!="1.26.1":raise ValueError("Use PyMuPDF 1.26.1 for exact raster reproducibility")
    page=pymupdf.open(paper)[7]
    panel=page.get_pixmap(matrix=pymupdf.Matrix(3,3),clip=pymupdf.Rect(54,113,240,206),alpha=False)
    # Transcribed by inspecting the unchanged Figure 2B image on journal page 2465.
    n={"Indonesia_only":1008,"GTEx_only":1320,"BLUEPRINT_only":889,
       "Indonesia_GTEx_only":432,"Indonesia_BLUEPRINT_only":207,"GTEx_BLUEPRINT_only":364,"all_three":330}
    cohort={k:sum(v for name,v in n.items() if k in name or name=="all_three") for k in ["Indonesia","GTEx","BLUEPRINT"]}
    assert sum(n.values())==4550 and cohort=={"Indonesia":1977,"GTEx":2446,"BLUEPRINT":1790}
    study=next(r for r in scans if r["path"].endswith("/mashR_sharing.R"))
    with (a.stage/"mashR_sharing.R").open("rb") as src:
        assert hashlib.file_digest(src,"sha256").hexdigest()==study["sha256"]
    report={"source_commit":COMMIT,"scanned_files":len(scans),"source_files":scans,
            "sharing_script":{"path":study["path"],"sha256":study["sha256"],"BLUEPRINT_file_at_entry":"blueprint_wp10_qtl_query_result_subset.tsv",
            "lines":[35,51],"gene_key":"Remove suffix beginning at first dot in overlapped_EnsEMBL; concatenate gene_id and var_id with underscore","SE":"dmetar::se.from.p(beta,pval,198,effect.size.type='difference',calculate.g=FALSE)","methods_BLUEPRINT_n":197,
            "beta":"Full join on gene_rsID; first duplicated beta key retained and absent beta filled with 0.","se":"Full join on gene_rsID; absent SE filled with 10; no corresponding SE deduplication shown.",
            "random_sample":"Script sets seed 12345 and samples 500000 rows; Methods describe 40%.","other_missing_inputs":"GTEx file refers to a local EUR-specific subset; Indo entry assigns a filename string rather than reading a table."},
            "figure_2":{"source_pdf_sha256":hashlib.sha256(paper.read_bytes()).hexdigest(),"page_one_based":8,"crop_pdf_points":[54,113,240,206],"render_scale":3,"pymupdf":"1.26.1","png_sha256":hashlib.sha256(panel.tobytes("png")).hexdigest(),
                        "counts_transcribed_from_B":n,"disjoint_total":sum(n.values()),"cohort_totals":cohort,
                        "C":"Visual heat map with scale but without exact numeric matrix labels.",
                        "D":"312 Indonesia-specific SNP-sGene pairs reported in main text. No corresponding row-level mashr result file in the released P201 figure supplement or sharing-code tree."}}
    a.out.write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    main()
