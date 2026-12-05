"""Recheck DeepRVAT and adjacent human genetics programs across the frozen human omics corpus."""
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs
from paper_role_publication import require

NAMES = {"deeprvat":"DeepRVAT", "rareeffect":"RareEffect", "seak":"SEAK", "deepripe":"DeepRiPe"}
PATTERNS = {k: r"(?<![A-Za-z0-9_])"+s+r"(?![A-Za-z0-9_])" for k,s in
            {"deeprvat":"Deep[-_ ]?RVAT", "rareeffect":"Rare[-_ ]?Effect","seak":"SEAK","deepripe":"Deep[-_ ]?RiPe"}.items()}
ROLES = {
    "rareeffect":{"P141":dict(named=[3,5,10,11,12,15,18,19,20,21,23,24,26,28,29,30,32,54,58], primary_index=10,
        role="Estimate gene-level heritability and rare-variant effects for risk prediction",
        use_summary="The authors used RareEffect to estimate gene-level heritability and variant effects by empirical Bayes shrinkage. "
                    "They assessed signed estimates in UK Biobank exomes and used the estimated effects in rare-variant risk scores.",
        version_reported="SAIGE 1.5.2 (RareEffect implementation)", parent_software="SAIGE", archive="https://doi.org/10.5281/zenodo.20933696",
        scope="RareEffect is implemented in the authors' SAIGE 1.5.2 R package. Its heritability and empirical Bayes effect estimation require a separate implementation.")},
    "seak":{"P154":dict(named=[39,41,42,60,62],primary_index=60,
        role="Score tests for gene impairment and comparator variant sets",
        use_summary="The authors used SEAK 0.4.3 to test DeepRVAT gene impairment scores for association. They also used SEAK for conventional burden/SKAT "
                    "and Monti tests. Their conditional analysis included independently associated variants within 500 kb of the gene boundaries as covariates.",
        version_reported="0.4.3",scope="SEAK score tests, binary and quantitative nulls and conditional covariates need independent qualification. "
                    "The alternative DeepRVAT plus REGENIE study configuration used REGENIE 3.4.1.")},
    "deepripe":{
        "P154":dict(named=[11,55],primary_index=55,role="Predict RNA-binding protein binding for DeepRVAT annotation",
            use_summary="The authors predicted variant effects on binding of six RNA-binding proteins across three cell lines. Selected DeepRiPe scores "
                        "contributed to the 34 annotations supplied to DeepRVAT.",
            version_reported=None,scope="DeepRiPe binding prediction remains pending. The DeepRVAT scoring operation consumes supplied annotation values."),
        "P238":dict(named=[15,31],primary_index=15,role="Assess binding differences for exon-associated human cis-SNPs",
            use_summary="The authors applied DeepRiPe to human cis-SNPs within 500 bases of either splice site of associated exons. "
                        "They compared absolute differences in predicted binding between the reference and observed variant alleles with random controls.",
            version_reported=None,scope="The original DeepRiPe binding prediction and the paper's cohort and comparator selections remain pending.")},
}
PHEWAS_ROLES = {
    "P090": ("2018-03-12", "The authors tested polygenic-score associations across UK Biobank phenotypes with PheWAS in R 4.0.3. They mapped diagnosis codes to phecodes and used covariate-adjusted logistic regression."),
    "P141": (None, "The authors mapped ICD-10 diagnoses to phecodes to define binary phenotypes for the rare-variant study."),
    "P147": (None, "The authors used the PheWAS R library and PheCode Map 1.2 to generate 1,866 binary phenotypes from eMERGE-III records. The reported 1.2 version identifies the map."),
    "P235": (None, "The authors used the PheWAS R package for diagnosis-code mapping and condition-level genetic association. They applied aggregate.fun to duplicate EHR entries.")
}
FOCAL = {"phewas-r": ("PheWAS R package",r"\bphewas(?:s)?\b|\bcreatePhewasTable\b"),
         "bgen-python": ("bgen writer",r"\bbgen\b|bgenix|bgen[-_]reader"),
         "loftee": ("LOFTEE",r"\bloftee\b|\b(?:lof|loss[- ]of[- ]function)[- ]transcript[- ]effects?[- ]estimat(?:or|ion)")}
def extra_roles(methods, extra_hits):
    evidence=methods["named_package_census"]
    require(methods["frozen_papers"]==250, "Incomplete independent component census")
    emitted={}
    for tid,(name,_) in FOCAL.items():
        records=evidence[name]
        require({p:e["matching_paragraphs"] for p,e in records.items()}==extra_hits[tid], "Component name census differs: "+name)
        wanted = set(PHEWAS_ROLES) if tid=="phewas-r" else ({"P154"} if tid=="bgen-python" else {"P141"})
        valid = {p for p,e in records.items() if e.get("primary_anchor")}
        expected_loftee={"P023","P106","P141","P142","P159","P194","P204","P210","P220"}
        require(valid==(expected_loftee if tid=="loftee" else wanted), "Independent direct-use set differs: "+name)
        emitted[tid]={}
        for pid in sorted(wanted):
            a=records[pid]["primary_anchor"]
            anchor=dict(paragraph_index=a["paragraph"],paragraph_sha256=a["paragraph_sha256"],section=a["section"],matched_text=name)
            if tid=="phewas-r":
                edition,summary=PHEWAS_ROLES[pid]
                role="Phenotype code mapping and phenome-wide association analysis"
                scope="Paper-specific PheWAS R package operations remain pending."
            else:
                m,=[v for v in methods["paper_methods"][pid]["methods"] if v["name"]==("bgen" if tid=="bgen-python" else "LOFTEE")]
                edition,summary,role=m["edition"],m["use"],m["name"]+" use in rare-variant analysis"
                scope=("The Python bgen writer remains pending." if tid=="bgen-python" else
                       "The project has a LOFTEE workflow. The authors’ precise run and downstream phenotype-specific masks were not reconstructed.")
            emitted[tid][pid]=dict(review_disposition="direct", primary=anchor, named_paragraphs=[anchor], version_reported=edition,
                                   role=role,use_summary=summary,scope=scope,additional_source="docs/literature/deeprvat/STUDY-METHODS.json")
    source=methods["supplementary_sources"]["P154_reporting"]
    require(source["sha256"]=="42009abff326844c9d7e6653929d90ece08ce7e1e299c2f79aa8c6f9ad14e2e9" and source["pdf_page"]==1, "Wrong reporting summary")
    s3=methods["supplementary_sources"]["P154_table_S3"]
    require(all(s3["annotation_and_source_columns"][f"A{i}:C{i}"]==[f"DeepSEA PC{i-3}","kipoi-veff2"] for i in range(4,10)), "DeepSEA model/runner differs")
    require(extra_hits["kipoi"]=={"P065":[79,84]}, "Unexpected primary-body Kipoi candidate")
    for tid,token,name in (("samtools","samtools (1.9)","SAMtools"),("kipoi-veff2","Kipoi-veff2","kipoi-veff2")):
        m,=[v for v in methods["paper_methods"]["P154"]["methods"] if v["name"]==name]
        require(token in source["anchors"], "Supplemental attestation missing: "+tid)
        anchor=dict(paragraph_index=None,section="Nature Research Reporting Summary, Data analysis (PDF page 1)",
                    paragraph_sha256=hashlib.sha256(token.encode()).hexdigest(),matched_text=token)
        emitted[tid]={"P154":dict(primary=anchor,named_paragraphs=[anchor],version_reported=m["edition"],role=name+" in human exome analysis",
            use_summary=m["use"],scope=("The paper identifies preprocessing with SAMtools but gives no subcommand." if tid=="samtools"
                                        else "The paper ran the DeepSEA model with kipoi-veff2. The six principal-component annotations were supplied to DeepRVAT."),
            review_disposition="direct",body_context=m["paragraph_anchors"],supplement_locator=source["source"]+"#page=1",
            supplement_sha256=source["sha256"],anchor_digest_unit="literal attestation in the verified PDF",
            additional_source="docs/literature/deeprvat/STUDY-METHODS.json")}
    return emitted

def census(root,data,papers,cache):
    verify_fixed_cohort(root,root/data,papers)
    prior = json.loads((root/"docs/literature/deeprvat/SOURCE-ROLES.json").read_bytes())["roles"]["deeprvat"]
    outputs={k:{} for k in NAMES}
    extra_hits={k:{} for k in [*FOCAL,"kipoi"]}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"],"Changed frozen article "+pid)
        xml=ET.fromstring(raw)
        body=list(paragraphs(xml))
        for key,pattern in [(k,v[1]) for k,v in FOCAL.items()]+[("kipoi",r"\bkipoi(?:[-_ ]?veff2)?\b")]:
            indices=[r["paragraph_index"] for r in body if re.search(pattern,r["match_text"],re.I)]
            if indices: extra_hits[key][pid]=indices
        for tid in NAMES:
            anchors=[]
            for row in body:
                hit=re.search(PATTERNS[tid],row["match_text"],re.I)
                in_section=False
                if not hit and tid=="deepripe":
                    hit=re.search(PATTERNS[tid],row["section"],re.I)
                    in_section=bool(hit)
                if hit:
                    item=dict(paragraph_index=row["paragraph_index"],section=row["section"],matched_text=hit[0],
                              paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
                    if in_section: item["matched_in"]="section heading"
                    anchors.append(item)
            if tid=="deeprvat":
                source=prior.get(pid,{})
                require(anchors==source.get("named_paragraphs",[]),"DeepRVAT source census changed: "+pid)
                if source: outputs[tid][pid]=source
                continue
            spec=ROLES[tid].get(pid,{})
            require([a["paragraph_index"] for a in anchors]==spec.get("named",[]),"Unexpected body/heading mention of "+tid+" in "+pid)
            if not anchors: continue
            primary,=[a for a in anchors if a["paragraph_index"]==spec["primary_index"]]
            record=dict(doi=paper["doi"],pmcid=paper["pmcid"],xml_sha256=paper["xml_sha256"],named_paragraphs=anchors,
                        review_disposition="direct",primary=primary,**{k:v for k,v in spec.items() if k not in ("named","primary_index")})
            if tid=="rareeffect":
                source,=[p for p in xml.iter("p") if "The version of RareEffect used in this study" in "".join(p.itertext())]
                text="".join(source.itertext())
                require("SAIGE v1.5.2" in text and "10.5281/zenodo.20933696" in text,"RareEffect parent implementation identity changed")
                record["version_evidence"]=dict(section="Code availability",text_sha256=hashlib.sha256(text.encode()).hexdigest(),archive=spec["archive"])
            if tid=="seak":
                text=next(r["text"] for r in body if r["paragraph_index"]==60)
                require("SEAK (v0.4.3)" in text,"Missing SEAK source edition")
            outputs[tid][pid]=record
    require(set(outputs["deeprvat"])=={"P141","P154","P204"} and all(outputs[k].keys()==r.keys() for k,r in ROLES.items()),
            "Wrong paper membership")
    methods=json.loads((root/"docs/literature/deeprvat/STUDY-METHODS.json").read_bytes())
    outputs.update(extra_roles(methods,extra_hits))
    return dict(checked_papers=len(papers), search_patterns=PATTERNS, component_census="docs/literature/deeprvat/STUDY-METHODS.json", roles=outputs,
                scope="All named body contexts, plus section headings for DeepRiPe. P204's proposed future use is excluded. "
                      "P154 paragraphs 52–54 describe transformations of source DeepSEA, SpliceAI and AbSplice scores. "
                      "The Reporting Summary identifies kipoi-veff2 as the runner of the DeepSEA model. AbSplice used precomputed scores. The two sources attribute SpliceAI differently.")
