"""Write only public reference provenance and technical pass/fail outcomes for P139."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    original=json.loads((a.work/"P139-ORIGINAL.json").read_text())
    checked=json.loads((a.work/"P139-ORIGINAL-VS-NATIVE.json").read_text())
    if checked["original_receipt_sha256"] != sha(a.work/"P139-ORIGINAL.json"):
        raise ValueError("Technical audit belongs to a different original")
    positives=("study","strands","stars","empty")
    negatives=("mixed-stars","unknown","left-outside","right-outside","empty-outside","reversed")
    if set(checked["results"]) != set(positives+negatives):
        raise ValueError("Incomplete set of technical checks")
    for k in positives:
        test=checked["results"][k]
        if test["status"]!="identical" or test["exit"]!=0:
            raise ValueError("Expected complete original/Java agreement")
    for k in negatives:
        test=checked["results"][k]
        if test["status"]!="both rejected" or test["exit"]!=2:
            raise ValueError("Expected consistent rejection")
    public={
        "paper":"P139", "doi":"10.1038/s41588-024-01892-7",
        "public_peak_source":"https://doi.org/10.5281/zenodo.1405945",
        "published_peak_input_scope":"277,128 autosomal GRCh37 ATAC-seq peaks in the public source README",
        "original_engine":"BSgenome 1.80.0",
        "original_commit":"22c86ecbf9691bc41041bc09e0cbff1cd731fb4a",
        "original_method_source":"https://github.com/bioc/BSgenome/blob/22c86ecbf9691bc41041bc09e0cbff1cd731fb4a/R/getSeq-methods.R",
        "r":original["r"],"bioconductor_dependencies":{n:d["version"] for n,d in original["packages"].items()},
        "original_provider":"BSgenome.Hsapiens.UCSC.hg19 1.4.3, original unmasked UCSC hg19 provider",
        "native_jar_sha256":checked["jar_sha256"],
        "reference_conversion":{"source_member":"BSgenome.Hsapiens.UCSC.hg19/inst/extdata/single_sequences.2bit",
             "member_sha256":sha(a.work/"rlib/BSgenome.Hsapiens.UCSC.hg19/extdata/single_sequences.2bit"),
             "twoBitToFa":"UCSC 479","binary_url":"https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64.v479/twoBitToFa",
             "binary_sha256":checked["ucsc_twoBitToFa_sha256"],"samtools":checked["samtools"],
             "fasta_sha256":checked["full_fasta_sha256"],"fai_sha256":checked["fai_sha256"]},
        "study_technical_result":"PASS, named range metadata and complete DNA strings matched byte for byte.",
        "targeted_checks":{k:{"expected":"success","result":"PASS"} for k in positives if k!="study"},
        "rejection_checks":{k:{"expected":"original error, native exit 2, no output","result":"PASS"} for k in negatives}}
    a.out.write_text(json.dumps(public,indent=2)+"\n")
