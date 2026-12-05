"""Publish verified methods for four recurring pipelines identified through article repository links."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import cellect_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from genetics_tool_roles import evidence
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "42bb23f1db0478e8cdd0e566df6aed9b3b58c2d3"
DIR = "docs/literature/recurring-pipeline-roles/"
REGISTRY, SOURCE, GUIDE = DIR + "REGISTRY.json", DIR + "SOURCE-ROLES.json", "literature/recurring-pipeline-roles/README.md"
NOTICE = "recurring-genomics-pipelines-notice"
FAMILIES = {
    "hdp-r": ("hdp", r"(?-i:\bHDP\b)|nicolaroberts/hdp", "Hierarchical Dirichlet process mutational signature extraction",
              {"P036": [67,68], "P146": [45,49,63]}),
    "ampliconseq-crukci": ("Ampliconseq", r"\bampliconseq\b", "Variant calling from high-depth amplicon reads",
                            {"P056": [46], "P165": [63]}),
    "vardict": ("VarDict", r"\bVarDict(?:Java)?\b", "Variant calling from sequencing reads",
                {"P036": [56,58], "P056": [46], "P165": [63]}),
    "gtex-pipeline": ("GTEx pipeline", r"\bGTEx[- ]pipeline\b|broadinstitute/gtex-pipeline",
                      "GTEx expression and QTL workflow or released component", {"P157": [42,44,71,79], "P182": [12]}),
}
# Reviewed primary paragraph, version, scope of the study use.
USES = {
    ("P036","hdp-r"): (67, None, "The authors used the hdp software to extract mutational signatures from normal tissues of patients exposed to cancer therapies. They organized samples by patient and tissue and ran 100 independent chains."),
    ("P146","hdp-r"): (49, "0.1.5", "The hdp R package extracted mutational signatures and estimated their exposures along the patient phylogenies. The separate custom model for clustering variant allele fractions is described elsewhere in the article."),
    ("P056","ampliconseq-crukci"): (46, None, "Ampliconseq used VarDict to call mutations in targeted mouse sequencing. The authors applied pipeline noise filters and required supporting reads in overlapping amplicons."),
    ("P165","ampliconseq-crukci"): (63, None, "The authors used Ampliconseq as an independent check on replicate-based mutation calls. The pipeline used VarDict and modeled background substitution noise by amplicon position."),
    ("P036","vardict"): (56, None, "VarDict called variants in sufficiently covered sequencing-panel regions and provided an indel microsatellite-instability annotation used during filtering."),
    ("P056","vardict"): (46, None, "VarDict served as the mutation caller inside Ampliconseq for the mouse targeted sequencing data. The authors subsequently filtered candidate calls by read and overlapping-amplicon support."),
    ("P165","vardict"): (63, None, "VarDict called variants from GRCm39-aligned amplicon reads in the independent Ampliconseq validation of mutation calls."),
    ("P157","gtex-pipeline"): (42, None, "The authors adapted the GTEx RNA-seq and QTL workflow for expression filtering, normalization and association. Their study changed a sample QC threshold and several splicing filters."),
    ("P182","gtex-pipeline"): (12, None, "The osteoarthritis study used the GTEx aggregate_rsem_results.py approach to combine RSEM gene quantifications across samples within its own Snakemake workflow."),
}
HASHES = {("P036",67):"19b8c395b82a74c9515deba99e4b50f6ded4d02398d84442ae4b92a550d03760",
          ("P146",49):"400f076ec3905e735138249fd87a15f186f4bc7363bcd46e59f2f4dd63bfdeca",
          ("P056",46):"1ce0d87c76d168220e2d9908b186cef3e57db1a769852bf0c4caccf720ef47b1",
          ("P165",63):"721b91dd14ecd32a6b7270104cfcb6087fe04ce557adc95b157cebc34ebebdae",
          ("P036",56):"ee5d4d5f24a05940b03471fa8a74c52bd4241320f540a82c247ee83608c94969",
          ("P157",42):"5cd9c52cbad4baf3f7ac75388ac1abd1a11c790344535fa013cfc60bb555d0d6",
          ("P182",12):"519f224c8489e92e951812f943dfe4087329c8e8fff25bdb3bc55c6660c2f382"}
SCOPE = "The published workflow or component requires source-equivalent implementation and validation."


def totals():
    c = prior.totals()
    return dict(c, named_labels=c["named_labels"]+len(FAMILIES), provider_definitions=c["provider_definitions"]+len(FAMILIES),
                observations=c["observations"]+len(USES), reviewed_uses=c["reviewed_uses"]+len(USES),
                missing_labels=c["missing_labels"]+len(FAMILIES))


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META, SUMS, prior.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    hits = {k:{} for k in FAMILIES}
    roles = {k:{} for k in FAMILIES}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"], "Full-text identity changed for "+pid)
        body=list(paragraphs(ET.fromstring(raw)))
        for key,(name,pattern,role,expected) in FAMILIES.items():
            anchors=[]
            for row in body:
                match=re.search(pattern,row["match_text"],re.I)
                if match:
                    anchors.append(dict(evidence(row),matched_text=match.group()))
            if anchors:
                hits[key][pid]=anchors
            require([a["paragraph_index"] for a in anchors]==expected.get(pid,[]), "Review changed contexts for "+pid+"/"+key)
            if (pid,key) not in USES:
                continue
            index,version,description=USES[pid,key]
            primary,=[a for a in anchors if a["paragraph_index"]==index]
            require(primary["paragraph_sha256"]==HASHES[pid,index] and not any(o["tool_id"]==key for o in paper["tools"]),
                    "Paper anchor differs or existing use was duplicated")
            roles[key][pid]=dict(primary=primary,use_summary=description,version_reported=version,doi=paper["doi"],pmcid=paper["pmcid"])
            fields=dict(analysis_role=role,use_summary=description,implementation_scope_note=SCOPE,matched_text=primary["matched_text"],
                        evidence_paragraph_index=index,evidence_paragraph_sha256=primary["paragraph_sha256"],evidence_section=primary["section"],
                        evidence_locator=f"{paper['fulltext_url']} (section: {primary['section']})",
                        source_role_qualification=dict(record=SOURCE,attribution="individually reviewed primary study"))
            paper["tools"].append(dict(tool_id=key,tool=name,usage_context="analysis-method-description",evidence_source_kind="primary-jats",
                evidence_selection="individually-reviewed-paragraph",version_reported_near_name=version,
                review_status="usage-summary-reviewed; paper-wide-completeness-review-open",**fields))
            ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,version_reported=version,**fields))
    groups=[]
    for key,(name,pattern,role,members) in FAMILIES.items():
        require(key not in {t["id"] for t in registry} and roles[key].keys()==members.keys(), "Unexpected provider membership "+key)
        d=dict(id=key,name=name,pattern=pattern,role=role,current_coverage="missing",existing_source=None,coverage_note=SCOPE)
        item=dict(d,papers=list(members),paper_count=len(members),implementation_status="missing",implementation_source=None,
                  implementation_scope=SCOPE,validation_note=SCOPE,source_role_qualification=SOURCE)
        registry.append(d)
        inventory.append(item)
        groups.append((item,roles[key]))
    c=totals()
    summary.update(distinct_named_tools=len(inventory),current_effective_registry=REGISTRY,paper_tool_observations=c["observations"],
                   reviewed_tool_uses=len(ledger["reviews"]),implementation_status_counts=dict(Counter(t["implementation_status"] for t in inventory)),
                   recurring_pipeline_roles=SOURCE)
    require(validate(papers,inventory,summary,ledger,registry)==c, "Final inventory differs")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(dict(papers_checked=len(papers),roles=roles,all_named_paragraphs=hits,
                              context_only={"P146/45":"A separate custom model clusters allele fractions. The package identity is supported by paragraph 49."}))
    lines=["# Recurring pipelines in somatic mutation and human QTL studies","",
           "Repository links led to four software families in six studies. Each role below was checked against the primary methods. "
           "All 250 full texts were searched for the approved names. [Paragraph evidence](SOURCE-ROLES.json)","",
           "| Study | Software | Reported version | How the authors used it |","|---|---|---|---|"]
    for item,records in groups:
        for pid,r in records.items():
            lines.append(f"| [{pid}](https://doi.org/{r['doi']}) | {item['name']} | {r['version_reported'] or 'Unreported'} | {r['use_summary']} |")
    lines+=["","The GTEx uses cover an adapted expression/QTL workflow and a gene-level aggregation component. "
            "The P146 paper distinguishes its custom clone clustering from use of the hdp package for signature extraction. "
            "These four families await source-qualified integrations. [Implementation inventory](../omics-2023-2026/implementation-plan.md)",""]
    after[DIR+"README.md"]="\n".join(lines).encode()
    census=(f"250 papers · {c['named_labels']} named tools · {c['scoped_families']} validated families ({c['native']} native, "
            f"{c['upstream']} upstream) · {c['reviewed_uses']:,} of {c['observations']:,} uses reviewed · {c['missing_labels']} missing labels")
    notice=("Recurring mutation and QTL workflows",census,"Nine individually sourced paper–tool observations were added.",
            "Check whether the study used an entire pipeline, a modified workflow or one released component.",GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice,guide_label="Paper methods and versions"))
    title,header,rest=before[HANDOVER].decode().split("\n\n",2)
    old=prior.totals()
    for a,b in ((f"All {old['observations']:,} cataloged",f"All {c['observations']:,} cataloged"),
                (f"{old['named_labels']} named tools",f"{c['named_labels']} named tools"),
                (f"{old['missing_labels']} missing labels",f"{c['missing_labels']} missing labels"),
                (prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))):
        require(header.count(a)==1,"Unexpected handover text")
        header=header.replace(a,b)
    after[HANDOVER]=(title+"\n\n"+header+"\n\nNine additional uses cover hdp, Ampliconseq, VarDict and GTEx workflows. "
        "[Study methods](recurring-pipeline-roles/README.md)\n\n"+rest).encode()
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--apply",action="store_true")
    args=ap.parse_args()
    before,after=transition(args.xml_cache)
    if args.apply:
        (ROOT/DIR).mkdir(parents=True,exist_ok=True)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
