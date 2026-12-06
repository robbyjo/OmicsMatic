"""Find browser mentions in every frozen JATS body and bibliography."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

NAMES = re.compile(r"wash\s*u(?:niversity)?(?:[’']s)?[\s-]*(?:(?:human |comparative )?(?:epi)?genom(?:e|ic)(?: browser)?|browser)|washington university (?:epi)?genome browser|epigenomegateway|epigenomebrowser\.org|(?<![a-z])epigenome browser", re.I)


def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_text())
    hits={}
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        digest=hashlib.sha256(raw).hexdigest()
        assert digest==paper["xml_sha256"]
        doc=ET.fromstring(raw)
        body=[]
        for paragraph in paragraphs(doc):
            text=paragraph["text"]
            matches=NAMES.findall(text)
            if matches:
                body.append(dict(section=paragraph["section"],paragraph_index=paragraph["paragraph_index"],
                                 paragraph_sha256=hashlib.sha256(text.encode()).hexdigest(),matched_names=matches))
        refs=[ref.get("id") for ref in doc.findall(".//ref-list/ref") if NAMES.search(" ".join(ref.itertext()))]
        if body or refs:
            hits[paper["paper_id"]]=dict(doi=paper["doi"],pmcid=paper["pmcid"],xml_sha256=digest,body=body,bibliography=refs)
    assert len(papers)==250
    return dict(articles_checked=len(papers),matches=hits,applied={
        "P003":dict(version_reported=None,role="The study used both WashU and IGV to plot its chromosome 2 chromatin profile over initiation zones in Figure 7f.",source_only_role="Separate input acquisition for ChromHMM used WashU-hosted EpiMap bigWigs.",region="chr2:20404583-58108703",public_H1_SPIN="4DNFI22FB8HD",public_H1_compartments="4DNFIOUDCJRH"),
        "P053":dict(version_reported=None,role="Published comparative browser views of aligned orthologous mammalian regions with cell-type-specific tracks, including L2/3 IT Hi-C/RNA/ATAC/mCG and FOXP2/RYR3. The authors also share their public comparative data hub.",scope="Comparative genome-alignment mode requires its published alignment tracks and multi-genome rendering.",hub="https://epigenome.wustl.edu/BrainComparativeEpigenome/"),
        "P089":dict(version_reported="54.0.4",role="Visualization of Hi-C contacts in Figure 5. The paper also describes separate GM12878 DpnII and SMC1A HiChIP inputs for 4C bait selection.",data_accession="4DNES3JX38V5"),
        "P126":dict(version_reported=None,role="Visualization of the 25-state Roadmap ChromHMM annotations across 127 epigenomes at the RBM28/LEP locus, Extended Data Figure 6a.",other_browser="The paper credits UCSC for other regulatory tracks and contact views.")},
        other_roles={"P046":"Deposited an hg38 session to share glial cell tracks. The repeated data availability paragraph points to the same session."})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--write",action="store_true")
    a=parser.parse_args()
    dest=ROOT/"docs/literature/washu/PAPERS-SOURCE-ROLES.json"
    expected=(json.dumps(audit(a.xml_cache),indent=2)+"\n").encode()
    if a.write:
        dest.parent.mkdir(exist_ok=True,parents=True)
        dest.write_bytes(expected)
    assert dest.read_bytes()==expected
