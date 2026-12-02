"""Verify and publish the Picard paper audit and the historical VCF liftover workflow."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import harmony_embeddings_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views, require, update_outputs
from picard_liftover.source_roles import NAME,collect

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="73f1db7d52f8e633a49bbcdcb68ca12971a72d50"
FOLDER="docs/literature/picard-liftover"
SOURCE,QUAL,REGISTRY=(FOLDER+"/"+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY="src/main/java/org/jlinalg/cli/AlignmentToolsCli.java"
NOTE="Picard 3.5.0 sorts alignments, marks or removes duplicates, validates SAM/BAM, and collects alignment summary metrics. Picard 3.1.1 converts VCFs with a source-to-target chain and target FASTA. Optional filters select variants with an unchanged chromosome name or an existing rsID."
ACTION="Inspect rejected.vcf, study-excluded.vcf when requested, and WARNINGS.md before using converted variants. Confirm the chain direction and allele annotations. Obtain the pinned 3.1.1 JAR where installation is permitted, or skip liftover."
NOTICE="250 papers · 214 validated tool families (41 native, 173 upstream) · 2,351 reviewed uses · 410 pending uses · 226 missing labels"
read,encode=prior.read,prior.encode


def totals():
    return dict(prior.totals(),observations=2761,reviewed_uses=2351,pending_uses=410)


def transition():
    s=read(ROOT/SOURCE)
    q=read(ROOT/QUAL)
    roles=s["papers"]
    assert (s["checked_papers"],len(roles),s["named_paragraphs"])==(250,35,45)
    assert set(s["command_only_in_other_papers"])=={"P157"} and len(s["command_only_in_other_papers"]["P157"])==3
    assert len(q["cases"])==10 and all(v["direct_headers_and_records_equal"] for v in q["cases"].values())
    assert sum(v["published_expected_pair"] is not None for v in q["cases"].values())==3
    assert q["cases"]["all-rejected"]["rejected"]==4 and q["study_filters"]["combined"]["accepted_identifiers"]==["custom;rs1"]
    assert len(q["negative_controls"])==6 and q["reference_files_verified"]==21
    assert set(q["public_chr22"])=={"hg19ToHg38","hg38ToHg19"}
    for direction in q["public_chr22"].values():
        assert direction["dbsnp_matches"]==direction["direct_matches"]==3 and direction["rejections"]==0
    assert q["alignment_regression"]["tests"]>0 and not any(q["alignment_regression"][k] for k in ("errors","skipped","failures"))
    for n,digest in q["source_sha256_lf"].items():assert hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,n
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Preceding catalog differs")
    t=next(t for t in tools if t["id"]=="picard")
    provider=next(x for x in registry if x["id"]=="picard")
    assert set(roles)-set(t["papers"])=={"P203"} and set(t["papers"])<=set(roles)
    provider.update(pattern=NAME,role="Alignment processing, QC and variant coordinate conversion",current_coverage=t["implementation_status"],
                    existing_source=ENTRY,coverage_note=NOTE)
    t.update(provider,papers=sorted(roles),paper_count=len(roles),implementation_scope=NOTE,implementation_source=ENTRY,
             source_role_qualification=SOURCE,workflow_qualification=QUAL,paper_role_coverage={pid:r["scope"] for pid,r in roles.items()},
             validation_note="Three release-published pairs of accepted and rejected VCFs and ten direct Picard comparisons checked. Standalone Picard and GATK-hosted commands are distinguished in the paper audit.")
    existing={r["pmcid"]:r for r in ledger["reviews"] if r["tool_id"]=="picard"}
    assert len(existing)==3
    for p in papers:
        pid=p["paper_id"]
        if pid not in roles:continue
        r=roles[pid]; a=r["primary"]
        assert (p["doi"],p["pmcid"],p["xml_sha256"])==(r["doi"],r["pmcid"],r["xml_sha256"])
        u=next((v for v in p["tools"] if v["tool_id"]=="picard"),None)
        if u is None:
            assert pid=="P203"
            u=dict(tool_id="picard",tool="Picard",evidence_section=a["section"],evidence_paragraph_index=a["paragraph_index"],
                   matched_text=a["matched_text"],extraction_score=None,usage_context="analysis-method-description",version_reported_near_name="1.1",
                   evidence_paragraph_sha256=a["paragraph_sha256"],evidence_locator=p["fulltext_url"]+" (section: "+a["section"]+")")
            index=next((i for i,v in enumerate(p["tools"]) if v["tool"].casefold()>"picard"),len(p["tools"]))
            p["tools"].insert(index,u)
        assert (u["evidence_paragraph_index"],u["evidence_paragraph_sha256"])==(a["paragraph_index"],a["paragraph_sha256"])
        supporting=[v for v in r["paragraphs"] if v!=a]
        u.update(analysis_role=t["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=supporting,
                 source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution={"P216":"GATK-hosted","P218":"file description"}.get(pid,"methods")),
                 review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",evidence_selection="individually-reviewed-complete-named-context-census")
        entry=dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="picard",evidence_paragraph_sha256=a["paragraph_sha256"],
                   use_summary=r["use_summary"],implementation_scope_note=r["scope"],supporting_evidence=supporting)
        if p["pmcid"] in existing:existing[p["pmcid"]].update(entry)
        else:ledger["reviews"].append(entry)
    summary.update(current_effective_registry=REGISTRY,picard_liftover_qualification=QUAL,paper_tool_observations=sum(len(p["tools"]) for p in papers),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=totals()["pending_uses"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Picard variant liftover and alignment workflows",NOTICE,NOTE,ACTION,"picard-liftover.md","picard-liftover-notice","harmony-embedding-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(t,roles)],"Picard",notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path);parser.add_argument("--apply",action="store_true")
    a=parser.parse_args()
    if a.xml_cache:require(collect(a.xml_cache)==read(ROOT/SOURCE),"Frozen paper evidence differs")
    require(not a.apply or a.xml_cache,"--apply requires verified frozen articles")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
