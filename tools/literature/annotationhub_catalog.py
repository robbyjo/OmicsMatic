"""Qualify three P227 Bioconductor packages against their distinct source roles and tested commands."""
import argparse
from collections import Counter
import json

import kernelshap_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "ef8d81d0d26f72b46f08c97ece267890be50b86d"
DIR = "docs/literature/annotationhub/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/annotationhub/PAPERS.md", "annotationhub-notice"
PAPER, PMCID, DOI = "P227", "PMC11339615", "10.1016/j.ajhg.2024.06.017"
XML = "13a02fb8730969fc33caee388001ecaad9df350a92c96439ca7db88ca49636f8"
PARAGRAPH = "5edcfe8eec5fcb38e5224333f829665c7103e341c89da28087211eba73de5ef8"
SECTION = "Subjects and methods / Salmon transcript quantification"
SOURCE = "04760d1318da98db22bd5c0717ed61da56d08d1c"
VERSIONS = {"annotationhub":"2.18.0","biocfilecache":"1.10.2","biocgenerics":"0.32.0"}
NATIVE = {"annotationhub":["annotationhub query","annotationhub tx2gene"],
          "biocfilecache":["biocfilecache list","biocfilecache resolve"],"biocgenerics":[]}
UPSTREAM = {"annotationhub":["annotationhub query-original","annotationhub fetch-original"],
            "biocfilecache":[],"biocgenerics":["biocgenerics sort-original","biocgenerics organism-original"]}
ENTRIES = {"annotationhub":"src/main/java/org/jlinalg/cli/AnnotationHubCli.java",
           "biocfilecache":"src/main/java/org/jlinalg/cli/BiocFileCacheCli.java","biocgenerics":"src/main/java/org/jlinalg/cli/BiocGenericsCli.java"}
ROLE = {
    "annotationhub": "The authors queried AnnotationHub for human Ensembl 99 EnsDb and selected the first match. AnnotationHub 2.18.0 selected AH78783. The pipeline took columns 9 and 7 of the transcript DataFrame for tximport: the versioned transcript ID and the gene ID.",
    "biocfilecache": "The paper named BiocFileCache 1.10.2 in the count-matrix workflow. AnnotationHub used it to manage local copies of annotation resources. The public script accessed the resources through AnnotationHub.",
    "biocgenerics": "The paper named BiocGenerics 0.32.0 as supporting S4 method dispatch. The public pipeline called AnnotationHub and tximport. Tracing the original AnnotationHub initialization found BiocGenerics sort calls while ordering resource identifiers."
}
DETAIL = {
    "annotationhub":"Query snapshot-specific AnnotationHub metadata, retrieve resources with the original R package and export ordered transcript-to-gene mappings from human EnsDb.",
    "biocfilecache":"Read an existing BiocFileCache index, list core resource fields and resolve local payload paths by exact resource ID. Check local availability and preserve database order.",
    "biocgenerics":"Dispatch original BiocGenerics sort on supplied vectors and organism on EnsDb resources, preserving R types and missing-value behavior."
}
QUAL = ("Running the P227 query with AnnotationHub 2.18.0 selected AH78783. The Ensembl 99 database yielded 250,641 versioned transcript mappings "
        "across 67,998 genes. The authors used tximport for count matrices and read isoform TPMs directly from Salmon files for their ROPN1B figure. "
        "On three public K562 libraries, the original versioned mapping and a stable-ID sensitivity gave matching row sets and "
        "4,329,657 checked matrix entries across five Java versus R comparisons. The original INTERVAL carrier quantifications require controlled access.")
ACTION = ("Use the versioned transcript IDs when matching the authors' mapping. Check unmatched IDs before changing ID policy. "
          "A zero sum of isoform TPMs leaves proportions undefined. For missing cached paths, restore the resource before analysis. "
          "For SKIP3, restore the indicated database or R package. For FAIL2, correct the input described in WARNINGS.md.")
HEADLINE = ("250 papers · 601 named tools · 421 validated families (170 native, 251 upstream) · "
            "3,077 reviewed observations · 0 pending · 157 missing labels")


def totals():
    base = previous.totals()
    return dict(base,scoped_families=base["scoped_families"]+3,native=base["native"]+2,upstream=base["upstream"]+1,missing_labels=base["missing_labels"]-3)


def load_base():
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor census changed")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    return before,papers,tools,summary,ledger,registry


def update_records(before,papers,tools,summary,ledger,registry):
    paper, = (p for p in papers if p["paper_id"]==PAPER)
    require((paper["pmcid"],paper["doi"],paper["xml_sha256"])==(PMCID,DOI,XML),"P227 record changed")
    groups=[]
    for key,version in VERSIONS.items():
        use, = (u for u in paper["tools"] if u["tool_id"]==key)
        review, = (u for u in ledger["reviews"] if u["tool_id"]==key)
        tool, = (t for t in tools if t["id"]==key)
        provider, = (r for r in registry if r["id"]==key)
        require((use["evidence_section"],use["evidence_paragraph_index"],use["version_reported_near_name"])==(SECTION,35,version)
                and use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PARAGRAPH
                and review["pmcid"]==PMCID and review["doi"]==DOI, "Unexpected source locator for "+key)
        require(tool["papers"]==[PAPER] and tool["implementation_status"]==provider["current_coverage"]=="missing","Unexpected predecessor "+key)
        require(use["use_summary"]==review["use_summary"] and use["implementation_scope_note"]==review["implementation_scope_note"],"Paper and ledger differ "+key)
        native=bool(NATIVE[key])
        status="native-subset-validated" if native else "upstream-adapter-validated"
        current=dict(paper_id=PAPER,reported_version=version,author_code_commit=SOURCE,study_guide="docs/"+GUIDE,
                     direct_invocation_in_released_script=key=="annotationhub",native_commands=NATIVE[key],
                     upstream_commands=UPSTREAM[key],historical_interval_carriers_rerun=False)
        for row in (use,review):
            fields=("use_summary","implementation_scope_note","source_role_qualification")
            row["superseded_paper_role"]={f:row[f] for f in fields if f in row}
            row.update(use_summary=ROLE[key],implementation_scope_note=DETAIL[key],source_role_qualification=current)
        for row in (provider,tool):
            row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        provider.update(current_coverage=status,existing_source=ENTRIES[key],coverage_note=DETAIL[key])
        tool.update(provider,implementation_status=status,implementation_source=ENTRIES[key],implementation_scope=DETAIL[key],
                    paper_role_coverage={PAPER:ROLE[key]},source_roles_reviewed=1,source_role_qualification=current,
                    native_commands=NATIVE[key],upstream_commands=UPSTREAM[key],public_commands=NATIVE[key]+UPSTREAM[key],
                    public_CLI_available=True,global_CLI_dispatch_available=True,project_adapter_available=bool(UPSTREAM[key]),
                    current_qualification=SCOPE,current_documentation="docs/"+GUIDE,validation_note=ACTION,study_validation_note=QUAL,
                    new_scoped_integration_credit=1,new_native_family_credit=int(native),new_upstream_family_credit=int(not native))
        groups.append((tool,{PAPER:{"use_summary":use["use_summary"],"primary":{"section":SECTION,"sha256":PARAGRAPH}}}))
    def restore(row):
        if row["tool_id"] not in VERSIONS:
            return row
        old=row.copy()
        saved=old.pop("superseded_paper_role")
        for field in ("use_summary","implementation_scope_note","source_role_qualification"):
            old.pop(field)
        old.update(saved)
        return old
    require([dict(p,tools=[restore(u) for u in p["tools"]]) for p in papers]==json.loads(before[META[0]]),"Other paper fields changed")
    require(dict(ledger,reviews=[restore(u) for u in ledger["reviews"]])==json.loads(before[META[7]]),"Other review fields changed")
    for path,rows in [(META[1],tools),(previous.REGISTRY,registry)]:
        require([r for r in rows if r["id"] not in VERSIONS]==[r for r in json.loads(before[path]) if r["id"] not in VERSIONS],"Other tool changed")
    stats=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,annotationhub_scope=SCOPE,implementation_status_counts=dict(stats))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+stats["existing-adapter"])
    changes=reconcile_named_coverage(tools,registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Catalog postconditions failed")
    return groups

def handover(raw):
    blocks=raw.decode().split("\n\n")
    for old,new in (("**418 tool families**","**421 tool families**"),("168 native","170 native"),("250 upstream","251 upstream"),
                    ("160 missing labels","157 missing labels"),("kernelshap/REGISTRY.json","annotationhub/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Predecessor handover changed at "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    i, = (i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    require("P227 used AnnotationHub" in blocks[i],"Predecessor priorities changed")
    blocks[i]=("**Remaining software priorities.** Review Ballgown's role in the P223 study of RNA variants and qualify the transcript-level comparisons supported by its public records. "
               "MSFragger remains pending for three proteomics papers until a licensed executable is available. [MSFragger study records](msfragger/README.md)")
    entry=QUAL+" "+ROLE["biocgenerics"]+" [Study workflow and results](annotationhub/PAPERS.md)"
    active=("**Study follow-up.** P023 has published Jurkat peaks and both RPE1 duplicate-filter comparisons. "
            "The two RPE1 HMM analyses still need full direct-versus-packaged peak and state validation, followed by the SNP-overlap comparison. "
            "Keep their shared aligned inputs until both finish. [P023 results and remaining analyses](macs3-hmmratac/PAPERS.md)")
    return "\n\n".join(blocks[:2]+[entry,ACTION+" [Local cache guide](annotationhub/BIOCFILECACHE.md)",active]+blocks[2:]).encode()


def transition(study=None,preflight=False):
    before,papers,tools,summary,ledger,registry=load_base()
    groups=update_records(before,papers,tools,summary,ledger,registry)
    hand=handover(before[HANDOVER])
    credits=dict(qualified_family_credit=3,new_native_family_credit=2,new_upstream_family_credit=1)
    if preflight:
        return dict(previous_catalog=BASE,counts=totals(),status="PREFLIGHT_ONLY",**credits,
                    scientific_evidence_admitted=False,unrelated_records_unchanged=True,writes=0)
    from annotationhub_evidence import verify_evidence
    scope=verify_evidence(study)
    scope.update(status="PASS",previous_catalog=BASE,counts=totals(),applied_papers=[PAPER],applied_labels=list(VERSIONS),
                 native_commands=NATIVE,upstream_commands=UPSTREAM,previous_status="missing",new_observations=0,
                 required_actions=ACTION,missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"),**credits)
    after={p:encode(x) for p,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=hand
    notice=("P227 human transcript annotation and cache verification",HEADLINE,QUAL+" "+ROLE["biocgenerics"],ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",help="Immutable source and results commit")
    modes=parser.add_mutually_exclusive_group(required=True)
    for name in ("preflight","plan","apply","check"):
        modes.add_argument("--"+name,action="store_true")
    args=parser.parse_args()
    if args.preflight:
        result=transition(preflight=True)
    else:
        before,after=transition(args.study)
        if not args.plan:
            update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        result=dict(counts=totals(),evidence=args.study,paths=sorted(after),applied=args.apply)
    print(json.dumps(result,sort_keys=True))
