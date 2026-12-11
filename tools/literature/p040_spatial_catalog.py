"""Publish the paper-specific imcRtools and cytomapper qualifications for the fixed literature cohort."""
import argparse
from collections import Counter
import json
import hashlib
import re

import destruct_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "86b258f62cbf8ff1e9cfaddfd1e2ec6284bfc5fb"
DIR = "docs/literature/p040-spatial/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
GUIDE = "literature/p040-spatial/README.md"
NOTICE = "p040-spatial-notice"
STATUS = "upstream-adapter-validated"
COMMANDS = {
    "imcrtools": ("ImcRtoolsCli", ["distances","dyads","neighbors"], ["graph","interactions","neighborhoods"]),
    "cytomapper": ("CytomapperCli", ["marker-review"], ["plot-pixels","plot-cells","brush-gate"]),
}
ACTION = ("The authors report imcRtools 0.1.8. The historical installation and manual phenotype gate thresholds "
          "are unavailable. Supply a caller-defined gate table to replay an explicit selection. The deposited cell object, "
          "masks and images contain 352 ROIs. The article describes 372. Preserve full-cohort annotations and cell order "
          "for the authors’ distance colors and outlines. For SKIP3 restore the named input or install "
          "the R packages in the selected environment. For FAIL2 inspect WARNINGS.md and the original process log, "
          "correct the identifiers or settings and choose a new output directory.")
HEADLINE = ("250 papers · 615 distinct tool names · 439 validated families (184 native, 255 upstream) · "
            "3,078 article-text uses plus 14 linked released-code uses · 3,092 documented observations · "
            "140 missing article-text labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+2, upstream=old["upstream"]+2,
                missing_labels=old["missing_labels"]-2)


def handover(original, description):
    blocks = original.decode().split("\n\n")
    for old, new in (("**437 tool families**","**439 tool families**"),("253 upstream integrations","255 upstream integrations"),
                     ("142 missing labels","140 missing labels"),("destruct/REGISTRY.json","p040-spatial/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Previous catalog headline changed")
        blocks[1]=blocks[1].replace(old,new)
    old = ("imcRtools and cytomapper each appear in P040. The deposited human melanoma spatial cell object, masks "
           "and images permit independent checks of cell neighborhoods and marker gating. ")
    require(sum(b.count(old) for b in blocks)==1,"Old P040 priority changed")
    blocks=[b.replace(old,"") for b in blocks]
    blocks=[b.replace("the public GWAS release excluding 23andMe", "the public GWAS release GCST90572791, which excludes 23andMe")
            .replace("NS-Forest (P096) has deposited adult and pediatric marker tables with F-beta values.",
                     "NS-Forest (P096) can be checked against the authors’ reported 202 pediatric and 196 adult minimal marker genes and their F-beta scores in Supplementary Data 5.")
            .replace(" [P040 imaging objects](https://doi.org/10.5281/zenodo.20038486)", " [MendelVar reference input and output](https://mendelvar.mrcieu.ac.uk/submit/)")
            if b.startswith("**Remaining software priorities.**") else b for b in blocks]
    priority = next(i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    blocks[priority+1:priority+1] = [
        "**MendelVar inputs.** P120 Supplementary Table 7 lists 319 hypothyroidism and 31 TSH index variants on GRCh38. Table 17 uses GRCh37 and "
        "retains genes supported by at least two mapping methods. Column K flags 107 Mendelian genes at 84 index variants. "
        "The article reports 278 Mendelian genes at 168 loci before this selection. Across all five methods combined, "
        "the article reports 259 genes at 205 loci and Table 17 contains 256 genes at 202 loci. "
        "Check the build and selection before comparing results. Building the OMIM annotation requires the user’s OMIM access. "
        "[Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12695664/) · "
        "[Supplement](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12695664/supplementaryFiles) · "
        "[Original setup](https://github.com/MRCIEU/mendelvar_standalone/blob/3b06b9f957d319f6cf4cfdc8de13a505951e0de2/mendelvar_initial_setup.md)",
        "**NS-Forest inputs.** P096 analysis scripts 14 and 15 are already in the project’s copy of the authors’ release. "
        "Supplementary Data 5 contains 202 pediatric and 196 adult cell-type–gene pairs, covering 157 and 153 distinct symbols. "
        "Sixty-eight pairs are shared. Supplementary Data 7 sums to 28,026 nuclei per age group. "
        "Compare marker pairs, distinct symbols and subtype-level F-beta scores separately. The paper reports v2.0. "
        "The five function bodies in Script 15 match upstream v3.9, with a study-specific cluster column and 30,000 trees "
        "as the default. The archive contains the functions without their final invocation. "
        "[Matching upstream code](https://github.com/NLM-DIR/NSForest/blob/f0b7bb8cdde3b1f6c5822ba594a7c78e0a4d5c76/nsforest/nsforest.py) · "
        "[Author archive](gsea-catalog-sources/P096-author-code.zip) · "
        "[Marker sheets](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM7_ESM.xlsx) · "
        "[Cell counts](https://pmc-oa-opendata.s3.amazonaws.com/PMC11631765.1/41588_2024_1990_MOESM9_ESM.xlsx)",
    ]
    blocks[1]=blocks[1].replace("The inventory lists 602 named tools, including 140 missing labels.",
        "The article-text inventory lists 602 named tools, including 140 missing labels. Fourteen additional uses in "
        "released study code bring the combined catalog to 615 distinct names and 3,092 documented observations.")
    require(sum(b.count(previous.CODE_NOTE) for b in blocks)==1,"Predecessor source-code summary changed")
    blocks=[b.replace(" "+previous.CODE_NOTE, "") for b in blocks]
    blocks[2:2] = [description+" [Spatial study evidence](p040-spatial/PAPERS.md) · [Released-code tools](p040-spatial/COMPANION-TOOLS.md)",
                   ACTION+" [Commands and recovery](p040-spatial/README.md)"]
    return "\n\n".join(blocks).encode()


def attach_code_evidence(study, paper, papers, summary):
    path=DIR+"COMPANION-TOOLS.json"
    data=raw_git(study,path)
    companion=json.loads(data)
    direct=companion["direct_tools"]
    names={t["name"].casefold() for t in direct}
    require(len(direct)==8 and names=={"scuttle","mclust","dittoseq","enhancedvolcano","complexheatmap","pheatmap","biocparallel","s4vectors"},
            "Expected directly used P040 source methods")
    require(all(t["scientific_role"] for t in direct) and not names.intersection(t["tool"].casefold() for t in paper["tools"]),
            "Duplicate article-text use or missing method")
    url="https://github.com/robbyjo/OmicsMatic/blob/"+study+"/"
    paper["released_code_tools"]=direct
    linked=dict(path=path,sha256=hashlib.sha256(data).hexdigest(),commit=study,url=url+path,table_url=url+DIR+"COMPANION-TOOLS.md")
    paper["released_code_source"]=linked
    previous_scope=summary["released_code_extension"]
    require(previous_scope["combined_documented_observations"]==3084 and previous_scope["study_papers"]==["P011"],
            "Unexpected predecessor source-code scope")
    article_names={t["tool"].casefold() for p in papers for t in p["tools"]}
    require(not names.intersection(article_names),"Release-only label already present in articles")
    more_names=sorted(set(previous_scope["released_code_only_names"])|names)
    observed=sum(len(p.get("released_code_tools",[])) for p in papers)
    sources={p["paper_id"]:p["released_code_source"] for p in papers if p.get("released_code_tools")}
    previous_scope.update(study_papers=sorted(sources),sources=sources,released_code_only_names=more_names,
                          added_named_tools=len(more_names),combined_distinct_tools=602+len(more_names),released_code_uses=observed,
                          combined_documented_observations=3078+observed)
    require(len(more_names)==13 and observed==14,"Unexpected additional use counts")
    return linked


def transition(study):
    from p040_spatial_evidence import verify_evidence
    before = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in (*META[:3],META[7],previous.REGISTRY)]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    evidence = verify_evidence(study)
    source = json.loads(raw_git(study,DIR+"STUDY-SOURCES.json"))
    paper, = (p for p in papers if p["paper_id"]=="P040")
    require((paper["pmcid"],paper["doi"],paper["xml_sha256"])==(source["pmcid"],source["doi"],source["paper_editions"]["catalog"]["sha256"]),
            "P040 article identity changed")
    linked=attach_code_evidence(study,paper,papers,summary)
    groups=[]
    for label,(entry,native,upstream) in COMMANDS.items():
        use, = (u for u in paper["tools"] if u["tool_id"]==label)
        review, = (u for u in ledger["reviews"] if u["tool_id"]==label and u["pmcid"]==paper["pmcid"])
        anchor, = (a for a in source["paper_editions"]["catalog"]["methods"] if a["index"]==use["evidence_paragraph_index"])
        require(use["evidence_section"]==anchor["section"] and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==anchor["text_sha256"] and
                use["use_summary"]==review["use_summary"] and
                use["version_reported_near_name"]==review["version_reported_near_name"]==("0.1.8" if label=="imcrtools" else None),
                "Original reported role or edition differs for "+label)
        detail=evidence["qualified_scopes"][label]
        for row in (use,review):
            row["superseded_implementation_scope_note"]=row["implementation_scope_note"]
            row["implementation_scope_note"]=detail
            row["p040_spatial_qualification"]=SCOPE
        tool, = (t for t in tools if t["id"]==label)
        provider, = (t for t in registry if t["id"]==label)
        require(tool["papers"]==["P040"] and tool["implementation_status"]==provider["current_coverage"]=="missing",
                "Unexpected prior provider")
        for row in (tool,provider):
            row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        java="src/main/java/org/jlinalg/cli/"+entry+".java"
        n=[label+" "+s for s in native]
        u=[label+" "+s for s in upstream]
        provider.update(current_coverage=STATUS,existing_source=java,coverage_note=detail)
        tool.update(provider,implementation_status=STATUS,implementation_scope=detail,implementation_source=java,native_commands=n,
                    upstream_commands=u,public_commands=n+u,current_qualification=SCOPE,current_documentation="docs/"+GUIDE,
                    paper_role_coverage={"P040":use["use_summary"]},source_roles_reviewed=1,public_CLI_available=True,
                    global_CLI_dispatch_available=True,project_adapter_available=True,native_workflow_available=True,
                    validation_note=ACTION,study_validation_note=detail,new_scoped_integration_credit=1,
                    new_native_family_credit=0,new_upstream_family_credit=1,full_study_workflows_reproduced=False)
        groups.append((tool,{"P040":{"use_summary":use["use_summary"],"primary":{"section":anchor["section"],"sha256":anchor["text_sha256"]}}}))
    counts=Counter(t["implementation_status"] for t in tools); census=totals()
    summary.update(current_effective_registry=REGISTRY,p040_spatial_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"],upstream=census["upstream"],scoped=census["scoped_families"],
        including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==census,
            "Catalog invariant failed")
    require(summary["released_code_extension"]["combined_documented_observations"]==3092,"Additional released-code observations missing")
    scope=dict(evidence,previous_catalog=BASE,counts=census,applied_papers=["P040"],applied_labels=list(COMMANDS),
               required_actions=ACTION,released_code_extension=summary["released_code_extension"],new_released_code_observations=8,new_observations=0,new_native_family_credit=0,new_upstream_family_credit=2)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=handover(before[HANDOVER],evidence["summary"])
    notice=("Human melanoma spatial imaging in P040",HEADLINE,evidence["summary"],ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    # Keep the companion evidence beside this paper's original Markdown method table.
    pattern=r"(?m)(^## P040:[^\r\n]*(?:\r?\n))"
    markdown=after[META[5]].decode()
    markdown,n=re.subn(pattern,lambda m:m.group(1)+"\n[Eight additional methods in the authors’ released code]("+linked["table_url"]+")\n",markdown)
    require(n==1,"P040 catalog heading changed")
    after[META[5]]=markdown.encode()
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",required=True)
    modes=parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan","apply","check"):
        modes.add_argument("--"+mode,action="store_true")
    parser.add_argument("--previous-study", help="Previously published P040 science commit when updating a scoped qualification")
    args=parser.parse_args()
    before,after=transition(args.study)
    if args.previous_study:
        if not args.apply:
            parser.error("--previous-study applies only when advancing an existing P040 qualification")
        _,prior=transition(args.previous_study)
        require(set(prior)==set(after), "The previous and new publications cover different paths")
        before=prior
    if not args.plan: update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(dict(study=args.study,counts=totals(),paths=sorted(after))))
