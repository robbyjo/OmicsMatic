"""Publish MetaBAT2 under its existing family ID after the two paper roles and software outputs qualify."""
import argparse
from collections import Counter
import json
from pathlib import Path

import drep_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from metabat2.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER = prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha=prior.raw_git,prior.sha
BASE="4552e7c2f64844cb43ced935e66dec47de2a34b8"
SCIENCE="4295bec9ef0afe5acb9b5aa9bf6efaa904f79a36"
DIR="docs/literature/metabat2/"
SOURCE,SCOPE,REGISTRY=[DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY="src/main/java/org/jlinalg/cli/MetaBatCli.java"
NOTICE,GUIDE="metabat2-notice","literature/metabat2/README.md"
NATIVE=["metabat2 depth","metabat2 bin-depths"]
UPSTREAM=["metabat2 depth-original","metabat2 bin-original"]
COMMANDS=NATIVE+UPSTREAM
METHODS={"P037":"Binned contigs with MetaBAT2 2.12.1 and MaxBin2, then merged and dereplicated the per-participant binning results with DAS Tool.",
         "P054":"Computed contig depth with jgi_summarize_bam_contig_depths and binned with MetaBAT2 2.12.1. The Danish atlas used a 1,500 bp minimum contig size and 100,000 bp minimum bin size."}
NOTES={"P037":"Among 1,000 final MAGs, 254 carry an explicit MetaBAT tag and contain 22,591 contigs. The 407 generic bin or cluster tags do not identify a binner. This comparison used published table values.",
       "P054":"In a pooled test of ten deposited Danish soil MAGs, composition-only binning placed 1,600 of 1,715 contigs into one bin. All 11 direct and packaged runs agreed. The paper used multisample depth, which was unavailable for these contigs."}
DETAIL=("MetaBAT2 groups contigs by sequence composition and optional abundance. Native Java computes depth from alignments and summarizes contig depth within bins. "
        "The original 2.12.1 adapter runs the JGI depth program and MetaBAT2 binning.")
ACTION=("Match contig identifiers and lengths across the assembly, alignments and depth table. Omission of depth changes the analysis. "
        "A successful run can produce zero bins. SKIP3 identifies missing prerequisites and FAIL2 reports invalid input or failed analysis.")
PRIORITY=("**Next multi-paper opportunity is MEGAHIT.** P037 reports version 1.1.4, and P054 reports 1.2.9. The Danish author workflow specifies its k-mer series and minimum contig length. "
          "The two public freshwater isolate read sets provide a route to an independent nonclinical assembly check. Rebuilding the original Danish metagenomes requires their full mixed read sets. "
          "MaxQuant (six papers), Guppy (five), DRAGEN (four), BCLConvert, Revvity Harmony and MSFragger (three each) need their corresponding releases and execution environments. "
          "[Original MEGAHIT releases](https://github.com/voutcn/megahit/releases) · [Danish author workflow](https://github.com/cmc-aau/mfd_sr_mags/blob/957591d4104462ec6e52ab58d85a69798057e582/scripts/mag_recovery.md)")
EVIDENCE=["BUILD.json","NATIVE-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","ORIGINAL-RUNTIME.json",
          "ORIGINAL-REFERENCES.json","SOURCE-ROLES.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for old,new in [("**338 tool families**","**339 tool families**"),("103 native Java","104 native Java"),
                    ("220 missing labels","219 missing labels"),("drep/REGISTRY.json","metabat2/REGISTRY.json")]:
        require(intro.count(old)==1,"Previous handover census differs")
        intro=intro.replace(old,new)
    last,=[s for s in sections if s.startswith("**Next multi-paper opportunity is MetaBAT2.")]
    previous_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 220 named tools.")]
    eta=previous_eta.replace("220","219").replace("about 3.8 weeks","about 3.7 weeks")
    notes="\n".join("- **"+k+"** "+v for k,v in NOTES.items())
    detail=DETAIL+" [Commands](metabat2/README.md) · [Study checks](metabat2/PAPERS.md)"
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,eta,*[s for s in sections if s not in (last,previous_eta)]]).encode()


def qualify():
    data={}
    evidence={}
    for name in EVIDENCE:
        content=raw_git(SCIENCE,DIR+name)
        data[name]=json.loads(content)
        require(data[name]==json.loads((ROOT/DIR/name).read_bytes()),"Published proof differs: "+name)
        evidence[name]=sha(content)
    build=data["BUILD.json"]
    require(build["status"]=="PASS" and build["total_tests"]==13 and not build["hosted_actions_used"] and set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS},"Package commands differ")
    for name,digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==digest,"Code differs: "+name)
    native,adapter,orig,study=[data[n] for n in ("NATIVE-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json")]
    require(all(d["status"]=="PASS" and d.get("jar_sha256",d.get("producer_sha256"))==build["jar_sha256"] for d in (native,adapter,orig,study)),"Scientific producer differs")
    require(native["checked_depth_fields_per_platform"]==541 and native["bin_summary_rows"]==4 and len(native["depth_panels"])==10 and len(native["platforms"])==2,"Native depth comparison incomplete")
    require(adapter["count"]==len(adapter["cases"])==11 and all(r["actual_exit"]==r["expected_exit"] for r in adapter["cases"]),"Original diagnostics differ")
    dep,bins=orig["direct_versus_packaged_depth"],orig["direct_versus_packaged_binning"]
    require(set(dep)=={"default","edge","identity"} and all(t["all_bytes_exact"] and t["rows"]==338 for t in dep.values()) and
            {name:t["bins"] for name,t in bins.items()}=={"observed":2,"four_tnf":5,"controlled_depth":12} and
            all(t["all_FASTA_bytes_equal"] and t["all_saved_classes_equal"] for t in bins.values()) and
            orig["native_depth"]["exact_numeric_fields"]==orig["native_depth"]["numeric_depth_fields"]==1690 and
            orig["native_bin_depths"]["all_bytes_equal"],"Original depth, emitted bin, or independent Perl comparison differs")
    source_refs=data["ORIGINAL-REFERENCES.json"]
    for group,count in [("files",8),("reused_original_freshwater_FASTAs",4)]:
        ref=source_refs[group]
        require(len(ref)==count and all(v["full_generation_readback_verified"] and v["generation"] for v in ref.values()),"Incomplete original source references")
    p,q=study["P037"],study["P054"]
    require(p["published_final_mags"]==1000 and p["clinical_sequences_read"]==0 and p["tags"]["explicit_metabat"]["final_mags"]==254 and p["tags"]["explicit_metabat"]["contigs"]==22591 and p["unspecified"]==407,"Clinical numerical paper record differs")
    g=q["pooled"]
    require(q["input_contigs"]==1715 and q["input_bases"]==16292273 and q["independent_gtdb_assembly_fields_equal"]==30 and
            q["reconstructed_depth_inputs"]==0 and not q["full_study_reproduction"] and g["emitted_bins"]==1 and g["binned"]==1600 and
            g["binned_bp"]==16037022 and g["pair_counts_assigned"]["different_source_same_bin"]==1135080 and
            len(q["isolated"])==10 and all(k["all_source_sequence_bytes_exact"] and k["direct_vs_packaged_files_byte_identical"]==3 for k in [g,*q["isolated"]]),
            "Danish membership or historical scope differs")
    refs=data["STUDY-REFERENCES.json"]
    require(refs["reused"]==15 and refs["added"]==4 and refs["bytes"]==sum(r["bytes"] for r in refs["objects"])==45775496 and
            all(r["full_generation_readback_verified"] and r["generation"] for r in refs["objects"]),"Study sources differ")
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def paper_uses(papers,ledger,record):
    for p in papers:
        pid=p["paper_id"]
        if pid not in METHODS:continue
        src=record["applied"][pid]
        require(p["pmcid"]==src["pmcid"] and p["xml_sha256"]==src["xml_sha256"],"Paper identity differs")
        rows=[r for r in p["tools"] if r["tool_id"]=="metabat2"]
        reviews=[r for r in ledger["reviews"] if r["pmcid"]==p["pmcid"] and r["tool_id"]=="metabat2"]
        require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==src["evidence"][0]["paragraph_sha256"] for r in rows+reviews),"Original method locator differs")
        for r in rows+reviews:
            r.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE,role="applied",reported_version="2.12.1"))


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==json.loads((ROOT/SOURCE).read_bytes()) and set(record["applied"])==set(METHODS),"Study sources differ")
    scope=qualify()
    item,=[r for r in tools if r["id"]=="metabat2"]
    provider,=[r for r in registry if r["id"]=="metabat2"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Prior family status differs")
    paper_uses(papers,ledger,record)
    status="native-subset-validated"
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,public_CLI_available=True,global_CLI_dispatch_available=True,
                current_qualification=SCOPE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();statuses=Counter(r["implementation_status"] for r in tools)
    require(sum(r["implementation_status"]=="missing" and len(r["papers"])==1 for r in tools)==206,"Singleton backlog changed")
    summary.update(current_effective_registry=REGISTRY,metabat2_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(tools,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for items,key,name in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[name])
        if name==META[7]:old=old["reviews"]
        require([r for r in old if r[key]!="metabat2"]==[r for r in items if r[key]!="metabat2"],"Unrelated record changed: "+name)
    def unrelated(pp):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="metabat2"]) for p in pp]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=list(METHODS),new_observations=0,
                 quantitatively_checked_papers=list(METHODS),implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("MetaBAT2 contig depth and binning",counts,DETAIL+" "+" ".join(k+" "+v for k,v in NOTES.items()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"MetaBAT2",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
