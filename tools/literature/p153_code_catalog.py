"""Register ten software families identified in P153 Code availability and verify their other frozen-cohort uses."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import sce2g_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "c51e0c423b243a3954ed759c4f0bd5ec34644683"
DIR = "docs/literature/p153-code-availability/"
REGISTRY, SOURCE, GUIDE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json", "literature/p153-code-availability/README.md"
NOTICE = "p153-code-availability-methods-notice"
INDEX = "docs/literature/sce2g/P153-CODE-AVAILABILITY.json"
CENSUS = "docs/literature/sce2g/P153-ADDITIONAL-TOOL-CENSUS.json"
INDEX_SHA = "f5a2c78fc85552a9147457528594936cedc4b5d3a8436397cde11f3844d008e0"
CENSUS_SHA = "9ee91b1c2b2962289d4dfa3dde595972e85380f73e0068f3ac43051f9270bc34"
P153, MEMBERS = "P153", {"snapatac":{"P043"}, "gviz":{"P175","P227"}}
# Display name, source-compatible search pattern, functional role, index paragraph.
TOOLS = {
    "demultiplex2":("deMULTIplex2",r"\bdeMULTIplex2\b","Single-cell sample demultiplexing",44),
    "direct-net":("DIRECT-NET",r"\bDIRECT[- ]?NET\b","Accessibility–expression association",11),
    "figr":("FigR",r"\bFigR\b","Accessibility–expression rank correlations",11),
    "scent":("SCENT",r"(?-i:\bSCENT\b)","Cell-type-specific accessibility–expression association",11),
    "snapatac":("SnapATAC",r"\bSnapATAC\b(?![\s-]*2\b)","Single-cell accessibility visualization and association",11),
    "stare":("STARE",r"(?-i:\bSTARE\b)","Activity-by-Contact-based enhancer–gene prediction",11),
    "ggdist":("ggdist",r"\bggdist\b","Statistical distribution visualization in R",70),
    "gviz":("Gviz",r"\bGviz\b","Genomic track visualization in R",71),
    "genomicinteractions":("GenomicInteractions",r"\bGenomicInteractions\b","Genomic interaction visualization in R",71),
    "eqtlenrichment":("eQTLEnrichment",r"\beQTLEnrichment\b","Evaluation against fine-mapped eQTL variants and genes",61),
}
PENDING = "The named package or workflow awaits a source-compatible implementation and direct comparison."


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    old=prior.totals()
    uses=len(TOOLS)+sum(len(v) for v in MEMBERS.values())
    return dict(old,named_labels=old["named_labels"]+len(TOOLS),provider_definitions=old["provider_definitions"]+len(TOOLS),
                missing_labels=old["missing_labels"]+len(TOOLS),observations=old["observations"]+uses,
                reviewed_uses=old["reviewed_uses"]+uses)


def verified_index(paper,doc,body,review,roles):
    require(review["pmcid"]==paper["pmcid"] and review["primary_sources"]["xml_sha256"]==paper["xml_sha256"],
            "Original paper identity changed")
    code=review["primary_sources"]["code_availability"]
    node,=doc.findall(code["jats_locator"])
    code_text=words(node)
    require(digest(code_text.encode())==code["normalized_text_sha256"],"Code availability differs")
    entries={r["name"]:r for r in review["additional_named_tools"]}
    require(entries.keys()=={t[0] for t in TOOLS.values()},"Source audit families changed")
    for key,(name,pattern,_,index) in TOOLS.items():
        entry=entries[name]
        require(name.lower() in code_text.lower() and entry["inventory_id_at_baseline"] is None,"Unverified source: "+name)
        if entry["reported_version"]:
            require(re.search(re.escape(name)+r"\s*(?:R package\s*)?\(v?"+re.escape(entry["reported_version"])+r"\)",
                              code_text,re.I),"Reported edition disappeared: "+name)
        primary=body[index]
        match=re.search(pattern,primary["match_text"],re.I)
        if key=="eqtlenrichment":
            match=re.search("eQTL benchmarking pipeline",primary["match_text"],re.I)
            require("EngreitzLab/eQTLEnrichment/tree/integrated" in code_text,"Missing workflow identity")
        require(match is not None,"Missing primary evidence for "+name)
        anchors=[]
        for n in entry["body_paragraphs"]:
            row=body[n]
            h=digest(row["text"].encode())
            ref=review["body_anchors"][str(n)]
            require(h==ref["sha256"] and row["section"]==ref["section"],"Article anchor changed")
            anchors.append(dict(paragraph_index=n,section=row["section"],paragraph_sha256=h))
        primary_anchor,=[a for a in anchors if a["paragraph_index"]==index]
        roles[key][P153]=dict(primary=dict(primary_anchor,matched_text=match.group()),supporting=anchors,
            use_summary=entry["role"],version_reported=entry["reported_version"],version_source=code,
            doi=paper["doi"],pmcid=paper["pmcid"],source_integrity=INDEX,
            additional_sources={k:v for k,v in entry.items() if k in
            ("source_branch","source_url","analysis_notebook","uniform_analysis_notebook","supplementary_method","cited_reference")})


def check_other(paper,doc,body,records,roles):
    for r in records:
        key=r["tool_id"]
        require((r["pmcid"],r["doi"],r["xml_sha256"])==(paper["pmcid"],paper["doi"],paper["xml_sha256"]),
                "Cross-paper source identity changed")
        require(paper["paper_id"] in MEMBERS.get(key,set()),"Unreviewed additional direct-use record")
        anchors=[]
        for a in r["anchors"]:
            location=a["xpath"]
            parts=location.split("/",2)
            require(len(parts)==3 and parts[1].split("[")[0]=="article","Unexpected XML root in source census")
            node,=doc.findall(parts[2])
            h=digest(words(node).encode())
            require(h==a["sha256"],"Full-JATS source changed: "+location)
            index=a["paragraph_index"]
            if index is not None:
                require(index in body and digest(body[index]["text"].encode())==h,"Canonical paragraph disagrees")
            anchors.append(dict(paragraph_index=index,section=a["section"],paragraph_sha256=h,xpath=location))
        primary=next(a for a in anchors if a["paragraph_index"] is not None)
        match=re.search(TOOLS[key][1],body[primary["paragraph_index"]]["match_text"],re.I)
        require(match is not None,"Additional method name missing from verified text")
        roles[key][paper["paper_id"]]=dict(primary=dict(primary,matched_text=match.group()),supporting=anchors,
            use_summary=r["role"],version_reported=r["reported_version"],doi=paper["doi"],pmcid=paper["pmcid"],
            source_integrity=CENSUS)


def source_review(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    original=baseline(INDEX)
    require(digest(original)==INDEX_SHA,"Published index study evidence differs")
    review=json.loads(original)
    data=(ROOT/CENSUS).read_bytes()
    require(digest(data)==CENSUS_SHA,"Frozen cohort census changed: review any new or removed observations")
    all_census=json.loads(data)
    confirmed=all_census["observed_uses"]
    require({(r["tool_id"],r["paper_id"]) for r in confirmed}=={(k,p) for k,ps in MEMBERS.items() for p in ps}
            and len(confirmed)==sum(len(ps) for ps in MEMBERS.values()),"Full-corpus additional attributions changed")
    roles={k:{} for k in TOOLS}
    for paper in papers:
        pid=paper["paper_id"]
        data=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(data)==paper["xml_sha256"],"Frozen article changed: "+pid)
        records=[r for r in confirmed if r["paper_id"]==pid]
        if pid!=P153 and not records:
            continue
        doc=ET.fromstring(data)
        body={r["paragraph_index"]:r for r in paragraphs(doc)}
        if pid==P153:
            verified_index(paper,doc,body,review,roles)
        else:
            check_other(paper,doc,body,records,roles)
    require(all(set(r)==({P153}|MEMBERS.get(k,set())) for k,r in roles.items()),"Incomplete paper roles")
    return roles


def handover(data,counts):
    title,header,rest=data.decode().split("\n\n",2)
    old=prior.totals()
    for previous,current in ((f"All {old['observations']:,} cataloged",f"All {counts['observations']:,} cataloged"),
                              (f"{old['named_labels']} named tools",f"{counts['named_labels']} named tools"),
                              (f"{old['missing_labels']} missing labels",f"{counts['missing_labels']} missing labels"),
                              (prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))):
        require(header.count(previous)==1,"Unexpected handover census header")
        header=header.replace(previous,current)
    prior_note="P153 also identifies additional cell-annotation, linking and visualization programs in Code availability."
    require(rest.count(prior_note)==1,"Missing previous source-leads note")
    rest=rest.replace(prior_note,"P153’s ten additional named packages and workflows now have canonical study records.")
    paragraph=("Gviz has documented visualization uses in P153, P175 and P227. It is the most frequent of the ten newly "
               "cataloged families and provides a cross-study comparison target. The legacy SnapATAC also has two distinct "
               "study roles. P043 used 5-kb features for a global view before its separate SnapATAC2 clustering. "
               "[All ten families and primary evidence](p153-code-availability/README.md)")
    priority=("VarDict is a next implementation priority across three reviewed studies. Test VarDictJava v1.8.3 on its indexed "
              "Colo829 tumor/normal fixtures through final VCF filtering. P036 patient reads require EGA access and its VarDict "
              "edition is unreported. P056 and P165 used mouse Ampliconseq. "
              "[Study methods](recurring-pipeline-roles/README.md) · [Selected upstream release]"
              "(https://github.com/AstraZeneca-NGS/VarDictJava/releases/tag/v1.8.3)")
    return "\n\n".join((title,header,paragraph,priority,rest)).encode()


def transition(cache):
    before={n:baseline(n) for n in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    keys=[*META[:3],META[7]]
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*keys,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Invalid source catalog")
    roles=source_review(cache,papers)
    require(not (TOOLS.keys() & {t["id"] for t in registry}),"Registry already contains an added provider")
    groups=[]
    lines=["# Additional software named by P153","",
        "The authors’ Code availability statement identifies ten packages or workflows with study-specific analyses. "
        "The frozen 250-paper corpus supplies additional uses of Gviz and the original SnapATAC. All ten families "
        "currently lack project-qualified implementations. [P153 source and versions](../sce2g/P153-CODE-AVAILABILITY.json) · "
        "[Cross-paper census and exclusions](../sce2g/P153-ADDITIONAL-TOOL-CENSUS.json)","",
        "| Study | Software | Reported version | Study use |","| --- | --- | --- | --- |"]
    for key,(name,pattern,role,_) in TOOLS.items():
        by_paper=roles[key]
        definition=dict(id=key,name=name,pattern=pattern,role=role,current_coverage="missing",existing_source=None,coverage_note=PENDING)
        item=dict(definition,papers=sorted(by_paper),paper_count=len(by_paper),implementation_status="missing",
                  implementation_source=None,implementation_scope=PENDING,validation_note=PENDING,source_role_qualification=SOURCE)
        registry.append(definition)
        inventory.append(item)
        groups.append((item,by_paper))
        for paper in papers:
            pid=paper["paper_id"]
            if pid not in by_paper:continue
            r=by_paper[pid]
            a=r["primary"]
            require(key not in {x["tool_id"] for x in paper["tools"]},"Duplicate observation")
            fields=dict(analysis_role=role,use_summary=r["use_summary"],implementation_scope_note=PENDING,
                        matched_text=a["matched_text"],evidence_paragraph_index=a["paragraph_index"],
                        evidence_paragraph_sha256=a["paragraph_sha256"],evidence_section=a["section"],
                        evidence_locator=f"{paper['fulltext_url']} (section: {a['section']})",
                        source_role_qualification=dict(record=SOURCE,attribution="reviewed frozen primary source"))
            edition=r["version_reported"]
            loc="Code availability" if pid==P153 else a["section"]
            paper["tools"].append(dict(tool_id=key,tool=name,usage_context="analysis-method-description",
                evidence_source_kind="primary-jats",evidence_selection="individually-reviewed-paragraph",
                version_reported_near_name=edition,reported_version_locator=loc if edition else None,
                review_status="usage-summary-reviewed; paper-wide-completeness-review-open",**fields))
            ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,version_reported=edition,**fields))
            lines.append(f"| [{pid}](https://doi.org/{paper['doi']}) | {name} | {edition or 'Unreported'} | {r['use_summary']} |")
    counts=totals()
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(Counter(t["implementation_status"] for t in inventory)),
        paper_tool_observations=counts["observations"],reviewed_tool_uses=counts["reviewed_uses"],distinct_named_tools=len(inventory),
        p153_code_availability_roles=SOURCE)
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Final census or implementation credit differs")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(dict(frozen_full_texts=len(papers),index_source=INDEX,index_source_sha256=INDEX_SHA,
         corpus_census=CENSUS,corpus_census_sha256=digest((ROOT/CENSUS).read_bytes()),roles=roles))
    lines+=["","The P153 eQTLEnrichment code reference identifies the integrated branch and a Zenodo archive. "
            "The authors do not give a numerical edition. P153’s fitted scE2G scoring command and the GWAS "
            "benchmark have separate records. [scE2G scoring](../sce2g/WORKFLOW.md) · "
            "[GWAS benchmark](../sce2g/GWAS-BENCHMARK.md)",""]
    after[DIR+"README.md"]="\n".join(lines).encode()
    status=(f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice=("Software reported in P153 Code availability",status,
            "Ten additional software families have study-specific source records. Gviz and legacy SnapATAC also appear in other studies.",
            "Use the named editions where available. P043 specifies legacy SnapATAC for the global 5-kb view and SnapATAC2 for iterative clustering.",
            GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice,guide_label="Study methods and versions"))
    after[HANDOVER]=handover(before[HANDOVER],counts)
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
