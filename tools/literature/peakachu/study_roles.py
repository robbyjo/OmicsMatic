"""Reconcile the Peakachu census to the frozen 250-paper JATS catalog and the published P003 code deposit."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile


def sha(data):
    return hashlib.sha256(data).hexdigest()


def archive_metadata(path):
    data=path.read_bytes()
    assert len(data)==125924104 and hashlib.md5(data).hexdigest()=="cc57fcf6f83ebde93e2c14323f5036e4"
    with zipfile.ZipFile(path) as z:
        members=z.namelist()
        relevant=[n for n in members if not n.startswith("__MACOSX/") and
            "/Combine-loop-predictions/" in n and n.endswith((".py",".bedpe"))]
        assert len(relevant)==39
        return {"bytes":len(data),"sha256":sha(data),"reported_md5":hashlib.md5(data).hexdigest(),
            "entire_member_count":len(members),
            "compared_members":{n.split("/")[-1]:{"bytes":z.getinfo(n).file_size,"sha256":sha(z.read(n))} for n in sorted(relevant)},
            "serialized_file_inventory":[n for n in sorted(members) if not n.startswith("__MACOSX/") and n.endswith((".pkl",".joblib",".model"))],
            "coverage":"Component source calls and union script. Serialized files are downstream annotations and figure data. No released identification of the fitted study forests, score tables or actual Hi-C/Micro-C cutoffs."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--papers",type=Path,required=True)
    p.add_argument("--xml",type=Path,required=True)
    p.add_argument("--zenodo-zip",type=Path,help="Exact Zenodo 17456776 v1 author archive")
    p.add_argument("--deposit-receipt",type=Path,help="Previously calculated archive_metadata output from the full archive")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    papers=json.loads(a.papers.read_bytes())
    assert len(papers)==250
    observed=[]
    for paper in papers:
        raw=gzip.decompress((a.xml/(paper["pmcid"]+".xml.gz")).read_bytes())
        if b"peakachu" not in raw.lower():
            continue
        root=ET.fromstring(raw)
        hits=[]
        for i,para in enumerate(root.iter("p")):
            text=" ".join("".join(para.itertext()).split())
            if "peakachu" in text.lower():
                hits.append({"jats_p_index_zero_based":i,"sha256":sha(text.encode())})
        use,=[u for u in paper["tools"] if u["tool_id"]=="peakachu"]
        assert use["evidence_paragraph_sha256"] in [x["sha256"] for x in hits]
        observed.append(dict(paper=paper["paper_id"],pmcid=paper["pmcid"],doi=paper["doi"],
            article_sha256=sha(raw),anchors=hits,primary_sha256=use["evidence_paragraph_sha256"],
            catalog_locator=use["evidence_locator"],reported_version=use.get("version_reported_near_name")))
    assert [r["paper"] for r in observed]==["P003"]
    report={"fixed_corpus":len(papers),"direct_papers":1,"papers":observed,
        "roles":{"Hi-C and Micro-C":"GM12878 training with two-platform support among eight assays, then H1/HFFc6 prediction at 2, 5 and 10 kb; probability cutoffs set by visual inspection.",
                 "ChIA-PET":"2 and 5 kb, ChiaSig positive calls, leave-one-chromosome-out training and prediction, selected probability cutoff covering 90% of ChiaSig interactions.",
                 "PLAC-seq":"5 kb, comparable ChiaSig–Peakachu procedure, combined with independent MAPS at 10 kb."},
        "study_release":"https://doi.org/10.5281/zenodo.17456776","study_final_unions":"https://doi.org/10.5281/zenodo.17451616",
        "primary_method_doi":"10.1038/s41467-020-17239-9"}
    if a.zenodo_zip:
        report["author_archive"]=archive_metadata(a.zenodo_zip)
    if a.deposit_receipt:
        deposit=json.loads(a.deposit_receipt.read_text())
        assert deposit["entire_member_count"]==264 and deposit["all_39_members_equal_pinned_reference"]
        report["verified_deposit"]={"file":a.deposit_receipt.name,"sha256":sha(a.deposit_receipt.read_bytes()),
                                   "source_zip_sha256":deposit["sha256"],"release_count":len(deposit["released_unions"])}
    a.out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
