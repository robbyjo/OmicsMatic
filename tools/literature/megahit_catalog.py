"""Publish MEGAHIT under its existing family ID after the two paper roles and software outputs qualify."""
import argparse
from collections import Counter
import json
from pathlib import Path

import metabat2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from megahit.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER = prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha=prior.raw_git,prior.sha
BASE="bbaf6831ba9c40ad8fa1989b2835196e181a655c"
SCIENCE="35ecde398bf66cbfb81b29c6171845f1198f515f"
DIR="docs/literature/megahit/"
SOURCE,SCOPE,REGISTRY=[DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY="src/main/java/org/jlinalg/cli/MegaHitCli.java"
NOTICE,GUIDE="megahit-notice","literature/megahit/README.md"
NATIVE=["megahit read-stat","megahit filter-contigs","megahit finalize"]
UPSTREAM=["megahit assemble-original"]
COMMANDS=NATIVE+UPSTREAM
METHODS={"P037":"Coassembled seven or eight samples per participant using reported MEGAHIT 1.1.4, producing 118 assemblies before contig quantification and binning.",
         "P054":"Assembled trimmed shallow metagenomes with MEGAHIT 1.2.9 using k values 27, 43, 71, 99 and 127. Contigs of at least 1,000 bp were retained, and 10,042 assemblies of at least 1 Mb advanced to genome recovery."}
NOTES={"P037":"Published quality tables independently identify 118 participants and 707 sequenced/pseudoaligned count pairs. The archived 1.1.4 release reports 1.1.3. The paper supplied no executable checksum.",
       "P054":"All 1,715 released contigs from ten Danish soil archaeal MAGs passed the reported length cutoff. All 20 original and native filter outputs matched byte for byte. The published 10,042 whole assemblies remain a separate historical result."}
DETAIL=("MEGAHIT assembles short reads into contigs. Native Java reads FASTA/FASTQ, filters contigs by length, and finalizes existing intermediate contigs. "
        "The original adapter assembles reads with the archived 1.1.4 and 1.2.9 distributions.")
ACTION=("Select the historical release explicitly and supply the original read-layer or contig-layer inputs for the command. Contig filtering verifies an existing assembly. "
        "SKIP3 identifies missing software or files and FAIL2 reports invalid input, a failed run or incomplete outputs.")
PRIORITY=("**Next priority is Meta-SAIGE.** P106 is the method paper. Its authors released the software, analysis scripts and UK Biobank/All of Us summary results, allowing a human rare-variant meta-analysis check without individual genotypes. "
          "The current SAIGE and SAIGE-GENE integrations cover different operations. [Method](https://doi.org/10.1038/s41588-025-02403-y) · [Software](https://doi.org/10.5281/zenodo.17292443) · [Analysis code](https://doi.org/10.5281/zenodo.17292474) · [Summary results](https://doi.org/10.5281/zenodo.17292561)\n\n"
          "**Other candidates.** P134 uses aREA, VIPER and metaVIPER from the same Bioconductor package, under Columbia’s nonprofit internal-use license. ARACNe is a separate network reconstruction tool. "
          "HyPhy has two independent paper uses (P017 and P066) and published statistics for comparison. [P134](https://doi.org/10.1038/s41588-026-02714-8) · [viper terms](https://www.bioconductor.org/packages/3.23/bioc/licenses/viper/LICENSE) · [P017 results](https://doi.org/10.5281/zenodo.10219528) · [P066 deposit](https://doi.org/10.5061/dryad.02v6wwqfh)\n\n"
          "**Higher-use vendor tools.** MSFragger (three papers) requires an authorized distribution. The BCL Convert 3.9.3 installer matches P158, but the standalone terms require licensee-owned and operated sequencer data on the licensee’s facility or internal network. "
          "MaxQuant (six papers), Guppy (five), DRAGEN (four) and Revvity Harmony (three) also need the corresponding runtime. FragPipe’s two papers already have PeptideProphet coverage, and P133 also has ProteinProphet coverage. "
          "[MSFragger terms](https://msfragger-upgrader.nesvilab.org/upgrader/LICENSE-ACADEMIC.pdf) · [BCL Convert terms](https://support.illumina.com/content/dam/illumina-support/documents/downloads/software/BCLConvert/release-notes/200056934_00_BCLConvert_Standalone_EULA.pdf)")
EVIDENCE=["BUILD.json","NATIVE-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","ORIGINAL-RUNTIME.json",
          "ORIGINAL-REFERENCES.json","SOURCE-ROLES.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for old,new in [("**339 tool families**","**340 tool families**"),("104 native Java","105 native Java"),
                    ("219 missing labels","218 missing labels"),("metabat2/REGISTRY.json","megahit/REGISTRY.json")]:
        require(intro.count(old)==1,"Previous handover census differs")
        intro=intro.replace(old,new)
    last,=[s for s in sections if s.startswith("**Next multi-paper opportunity is MEGAHIT.")]
    previous_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 219 named tools.")]
    eta=previous_eta.replace("219","218")
    notes="\n".join("- **"+k+"** "+v for k,v in NOTES.items())
    detail=(DETAIL+" On 419,627 public freshwater read pairs the two releases produced 432 and 550 contigs, respectively. "
            "Using the Danish study’s k values and 1,000 bp cutoff yielded 125 contigs. The direct and packaged assembly files matched in all three runs. "
            "[Commands](megahit/README.md) · [Original comparison](megahit/ORIGINAL.md) · [Study checks](megahit/PAPERS.md)")
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,eta,*[s for s in sections if s not in (last,previous_eta)]]).encode()


def original_gate(original):
    cases=original["cases"]
    require(set(cases)=={"1.1.4","1.2.9"},"Version-specific original comparisons differ")
    sensitivity=original["p054_option_sensitivity"]
    require(original["pairs"]==419627 and original["bases"]==159367085 and
            sensitivity["k_values"]==[27,43,71,99,127] and sensitivity["minimum_contig_length"]==1000,
            "Freshwater data or Danish option sensitivity differs")
    for c in [*cases.values(),sensitivity]:
        paired=c["direct_vs_packaged"]
        require(paired["identical_fasta_bytes"] and paired["all_strand_independent_contigs_exact"] and
                paired["source_stats"]==paired["packaged_stats"] and paired["source_stats"]["contigs"]>0,"Original assembly differs")
        rec=c["original_vs_native_finalize"]
        require(all(rec[k]["fasta_byte_exact"] and rec[k]["stats_byte_exact"] for k in ("direct","packaged")) and
                c["read_stat"]["byte_identical"],"Original intermediate or read statistics differ")
        genomes=c["reference_alignment"]["references"]
        require(set(genomes)=={"PCC7942","PCC6803"} and all(g["reference_bp"]>=g["aligned_reference_bp"]>0 for g in genomes.values()),
                "Original independent alignment comparison differs")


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
    require(native["panels"]==native["tsv_summary_rows_checked"]==len(native["exact_source_outputs"])==36 and
            native["source_outputs_checked"]==sum(len(x) for x in native["exact_source_outputs"].values())==56 and len(native["platforms"])==2,
            "Native source output comparison differs")
    require(adapter["count"]==len(adapter["cases"])==12 and all(r["expected_exit"]==r["actual_exit"] for r in adapter["cases"]),
            "Original diagnostics differ")
    dist=data["ORIGINAL-RUNTIME.json"]["releases"]
    require({k:v["commit"] for k,v in dist.items()}==build["original_source_commits"] and
            dist["1.1.4"]["original_version_output"]=="MEGAHIT v1.1.3" and "1.2.9" in dist["1.2.9"]["original_version_output"],
            "Original release identities differ")
    original_gate(orig)
    source_refs=data["ORIGINAL-REFERENCES.json"]
    for mapping,count in [(source_refs["files"],4),(source_refs["metadata"]["reused_complete_generation_inputs"],8)]:
        require(len(mapping)==count and all(v["full_generation_readback_verified"] and v["generation"] for v in mapping.values()),"Original inputs differ")
    p,q=study["P037"],study["P054"]
    require(p["published_QC_participants"]==p["reported_coassemblies"]==118 and p["published_QC_visits"]==707 and
            p["clinical_sequences_read"]==0 and p["published_final_MAGs"]==1000 and p["downstream_contigs"]==129017,"Published P037 worksheet differs")
    require(q["distinct_genbank_contigs"]==1715 and q["distinct_k127_labels_across_samples"]==1712 and q["bases"]==16292273 and
            q["source_stat_fields"]==30 and q["direct_vs_native_runs"]==20 and not q["historical_unbinned_assembly_recreated"] and
            q["published_roster"]["source_workbook_to_publisher_accession_and_filename_pairs_equal"]==10875 and
            q["published_roster"]["published_CSV_rows_with_differing_QC_fields"]==7,"Deposited Danish study inputs differ")
    cases=[(r,c) for r in q["postbinning_genomes"] for c in r["checks"]]
    require(len(cases)==20 and all(c["reference_and_native_fasta_bytes_identical"] and c["source_text_statistics_exact"] and
            c["reference_statistics_compared"]==6 for r,c in cases) and sum(c["retained"] for r,c in cases if c["mode"]=="sensitivity_ncbi_N50")==362,
            "Published assembly filter checks differ")
    refs=data["STUDY-REFERENCES.json"]
    require(refs["reused"]==15 and refs["added"]==11 and refs["bytes"]==sum(r["bytes"] for r in refs["objects"])==49898102 and
            all(r["full_generation_readback_verified"] and r["generation"] for r in refs["objects"]),"Study source integrity differs")
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def paper_uses(papers,ledger,record):
    for p in papers:
        pid=p["paper_id"]
        if pid not in METHODS:continue
        src=record["applied"][pid]
        require(p["pmcid"]==src["pmcid"] and p["xml_sha256"]==src["xml_sha256"],"Paper identity differs")
        rows=[r for r in p["tools"] if r["tool_id"]=="megahit"]
        reviews=[r for r in ledger["reviews"] if r["pmcid"]==p["pmcid"] and r["tool_id"]=="megahit"]
        require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==src["evidence"][0]["paragraph_sha256"] for r in rows+reviews),"Original method locator differs")
        for r in rows+reviews:
            r.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE,role="applied",reported_version=src["reported_version"]))


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==json.loads((ROOT/SOURCE).read_bytes()) and set(record["applied"])==set(METHODS),"Study sources differ")
    scope=qualify()
    item,=[r for r in tools if r["id"]=="megahit"]
    provider,=[r for r in registry if r["id"]=="megahit"]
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
    summary.update(current_effective_registry=REGISTRY,megahit_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(tools,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for items,key,name in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[name])
        if name==META[7]:old=old["reviews"]
        require([r for r in old if r[key]!="megahit"]==[r for r in items if r[key]!="megahit"],"Unrelated record changed: "+name)
    def unrelated(pp):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="megahit"]) for p in pp]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=list(METHODS),new_observations=0,
                 quantitatively_checked_papers=list(METHODS),implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("MEGAHIT read assembly and contig filtering",counts,DETAIL+" "+" ".join(k+" "+v for k,v in NOTES.items()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"MEGAHIT",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
