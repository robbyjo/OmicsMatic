"""Verify all eight public reference objects needed to interpret the two human X studies."""
import argparse
import importlib.util
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
GCS="gs://fhs-data/joehanes/omicsmatic/references/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12711557.1/"
EAGER="https://raw.githubusercontent.com/nf-core/eager/10bfbdff86607f816c4e1819e8ede0f5f00ea2ac/"
O="fe3546fd4a8cb1f7462799b38b0aac620ca40fe0"
STUDY="Chen et al., Nature, DOI 10.1038/s41586-025-09799-x, original published supplementary material."
FILES={
    "P071-table.xlsx":("kin/published-supplements-v1/41586_2025_9799_MOESM3_ESM.xlsx","1796545231958600",PMC+"41586_2025_9799_MOESM3_ESM.xlsx",STUDY),
    "ref/P071-notes.pdf":("kin/published-supplements-v1/41586_2025_9799_MOESM1_ESM.pdf","1796545239932083",PMC+"41586_2025_9799_MOESM1_ESM.pdf",STUDY),
    "ref/P071-report.pdf":("ancibd/P071-public-inputs-v1/41586_2025_9799_MOESM2_ESM.pdf","1796445712933358",PMC+"41586_2025_9799_MOESM2_ESM.pdf",STUDY),
    "ref/p071-md5sum.txt":("kin/HRA008688/md5sum.txt","1796546577148269","https://download.cncb.ac.cn/gsa-human/HRA008688/md5sum.txt","Genome Sequence Archive for Human, public HRA008688 original file manifest."),
    "ref/HapMapChrX.gz":("angsd/upstream/"+O+"/HapMapChrX.gz","1796769119084407",EAGER+"assets/angsd_resources/HapMapChrX.gz","ANGSD CEU HapMap chrX panel. The ANGSD 0.935 and EAGER 2.3.4 payloads match."),
    "ref/eager-human-angsd.nf.txt":("angsd/eager-2.3.4-host-x/eager-human-angsd.nf.txt",None,EAGER+"main.nf","nf-core/eager 2.3.4. Two-line excerpt of only the human ANGSD workflow. See STUDY-P002-HOST.json for the original source digest."),
    "ref/eager-human-reference.txt":("angsd/eager-2.3.4-host-x/eager-human-reference.txt",None,EAGER+"assets/angsd_resources/README","nf-core/eager 2.3.4 reference ascertainment notes."),
    "ref/eager-print-x-contamination.py":("angsd/eager-2.3.4-host-x/eager-print-x-contamination.py",None,EAGER+"bin/print_x_contamination.py","nf-core/eager 2.3.4 human X report parser.")
}

def run(stage,helper_path):
    spec=importlib.util.spec_from_file_location("gcs_pin",helper_path)
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    def verify(item):
        local,(key,generation,source,credit)=item
        return helper.pin(helper.session(),stage,GCS+key,local,source,credit,generation)
    with ThreadPoolExecutor(4) as ex: records=list(ex.map(verify,FILES.items()))
    with (stage/"public/STUDY-REFERENCES.json").open("x") as f:
        json.dump(dict(status="PASS",objects=records,source_helper="tools/literature/ciri/study_references.py",
                       restore="Create local parent directories before running the row-specific gcloud storage cp command. Verify the byte count and SHA-256."),f,indent=2);f.write("\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path);p.add_argument("gcs_helper",type=Path)
    a=p.parse_args();run(a.stage,a.gcs_helper)
