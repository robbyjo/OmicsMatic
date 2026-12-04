"""Locate the exact IBD detection, endpoint and downstream demographic roles in all 250 papers."""
import gzip
import hashlib
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

PATTERNS={"hapibd":r"(?<!\w)hap[\s_-]*ibd(?!\w)","ibd-ends":r"(?<!\w)ibd[\s_-]*ends(?!\w)",
          "hapne-ibd":r"(?<!\w)hapne[\s_-]*ibd(?!\w)"}
NAMES={"hapibd":"hap-ibd","ibd-ends":"ibd-ends","hapne-ibd":"HapNe-IBD"}
ROLES={
    "hapibd":{
        "P078":(21,"Benchmarked hapIBD on downsampled, imputed ancient genotypes against ancIBD. Supplementary Note 10 reports relaxed seed, extension and gap settings and fragmented calls.",
                "The detection profile covers the hapIBD settings. The study’s imputation, SNP quality filters, downsampling and precision/recall comparison require its inputs."),
        "P179":(4,"Called shared haplotype segments after Beagle phasing. Supplementary Table S1 gives five nested family sets with increasingly short seeds and output lengths to narrow the shared chromosome 16 interval.",
                "Four distinct detection settings cover the five family sets. Original affected and unaffected family haplotypes and their interval comparison were unavailable for verification."),
        "P180":(22,"Called IBD segments and discarded reported segments shorter than 3 cM before inferring population size histories with HapNe-IBD.",
                "Detection and post-filtering on the reported segment length are available. HapNe-IBD population-size inference is tracked separately."),
        "P209":(38,"Detected UK Biobank segments with 1.8 cM seeds, 0.5 cM extensions, 1.8 cM minimum output and a 0.001 minor allele frequency threshold. Combined hap-ibd with endpoint refinement in bottleneck simulations.",
                "Use a matched phased cohort and recombination map. The technical comparison used public CEU haplotypes. The original cohort selection scans and simulation FWER remain unverified.")},
    "ibd-ends":{
        "P209":(35,"Refined called IBD endpoints in TOPMed and UK Biobank, using mismatch probabilities of 0.00015 and 0.0003 after preliminary chromosome 19–22 estimates. Also varied effective population size in a simulation.",
                "The three parameter profiles and sampled and quantile endpoints are available. Original TOPMed, UK Biobank and simulated selection scan results remain unverified.")},
    "hapne-ibd":{
        "P180":(22,"Inferred changes in population size from the distribution of retained identity-by-descent segments of at least 3 cM.",
                "Requires the HapNe-IBD demographic inference engine and the study’s region-specific input summaries. The thresholded segment file is available as an upstream input.")}
}


def census(root,papers,cache):
    verify_fixed_cohort(root,root/"docs/literature/omics-2023-2026",papers)
    groups={key:{} for key in ROLES}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==paper["xml_sha256"]
        xml=ET.fromstring(raw)
        assert paper["doi"].lower() in [x.text.lower() for x in xml.findall("front/article-meta/article-id") if x.get("pub-id-type")=="doi"]
        rows=paragraphs(xml)
        for key,pattern in PATTERNS.items():
            hits=[]
            for r in rows:
                match=re.search(pattern,r["match_text"],re.I)
                if match:
                    hits.append(dict(section=r["section"],paragraph_index=r["paragraph_index"],matched_text=match[0],
                                     paragraph_sha256=hashlib.sha256(r["text"].encode()).hexdigest()))
            if hits:
                ix,use,scope=ROLES[key][pid]
                groups[key][pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],
                    primary=next(h for h in hits if h["paragraph_index"]==ix),paragraphs=hits,use_summary=use,scope=scope)
    assert all(groups[k].keys()==ROLES[k].keys() for k in groups)
    return dict(checked_papers=len(papers),roles=groups)
