"""Qualify original Gviz/GenomicInteractions plotting and catalog three directly observed companion tools."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import mosdepth_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "ce6c8f2fc8283cacc7f2af4a7f6a20124d0bf670"
DIR = "docs/literature/gviz/"
REGISTRY, SOURCE, GUIDE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json", "literature/gviz/STUDIES.md"
NOTICE = "gviz-genomicinteractions-human-locus-tracks-notice"
ENTRY = {"gviz":"src/main/java/org/jlinalg/cli/GvizCli.java",
         "genomicinteractions":"src/main/resources/org/jlinalg/omics/gviz/render.R"}
STATUS = "upstream-adapter-validated"
COVER = {
    "gviz":"Render ordered supplied genomic tracks in original Gviz 1.38.4 or 1.46.1, including gene models, annotations, signals, heatmaps, intervals and supported alignment profiles.",
    "genomicinteractions":"Construct and render scored cis interaction tracks with GenomicInteractions 1.36.0 using P153's score ordering, strand-aware anchors, FDR-field width transform and original colors."}
ACTION = ("Supply assembly-matched one-based coordinates and a matching original R library. P153's complete historical signals, "
          "P175's historical plotting script and P227 Figure 5D's participant FusionInspector files are separate prerequisites. P175 Tables S7 and S8 disagree at the focal chromosome 2 coordinate.")
PENDING = "Implementation and direct comparison with the original software remain pending."
NEW = {"ldheatmap":("LDheatmap","Pairwise linkage disequilibrium heatmaps in R"),
       "star-fusion":("STAR-Fusion","RNA-seq fusion transcript discovery"),
       "fusioninspector":("FusionInspector","Fusion transcript validation and characterization")}
NAMES = {"gviz":r"\bGviz\b", "genomicinteractions":r"\bGenomicInteractions\b", "ldheatmap":r"\bLDheatmap\b",
         "star-fusion":r"\bSTAR[-‐‑– ]?Fusion\b","fusioninspector":r"\bFusion[- ]?Inspector\b"}
ROLES = {
    "gviz":{
        "P153":((71,25),"1.46.1","P153/one_gene.R","Gviz drew the gene models, normalized accessibility signals, locus heatmaps and other genomic tracks in the scE2G locus plots. The study reports 1.46.1."),
        "P175":((14,),None,"P175/S7.xlsx","Gviz drew genomic maps alongside WGS linkage disequilibrium, CADD scores and variant consequences in 800-kb candidate-variant windows. The historical plotting edition is unspecified."),
        "P227":((37,34,55,56,64),"1.38.4","P227/figures.Rmd","Gviz 1.38.4 visualized whole-blood transcript, structural variant, coverage and sashimi tracks, including FusionInspector output. Figure 5F uses a genomic inversion and public gene models.")},
    "genomicinteractions":{
        "P153":((71,25),"1.36.0","P153/one_gene.R","GenomicInteractions 1.36.0 supplied scored enhancer-to-TSS arcs to Gviz. The authors sorted qualifying scores, set arc width through the fdr display field and scaled three color vectors.")},
    "ldheatmap":{
        "P175":((14,),None,"P175/BRCA1_LD","The study used the LDheatmap R package for matrices of pairwise r-squared among selected variants. Released matrices accompany the regional analyses.")},
    "star-fusion":{
        "P227":((34,54,56),"1.10.1","P227/max_sensitivity.sh","STAR-Fusion 1.10.1 screened for fusion transcripts under maximum sensitivity with a 50-kb maximum mate distance, then reran selected events with stricter validation and coding-effect examination.")},
    "fusioninspector":{
        "P227":((34,37,55,56),None,"P227/stringent.sh","FusionInspector validated the selected RNA fusion transcripts in the second STAR-Fusion run. The authors classified validated transcripts as high evidence and plotted individual coverage and junctions in Gviz.")}}
digest = prior.digest


def baseline(name):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT)


def totals():
    old = prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+len(COVER),upstream=old["upstream"]+len(COVER),
                named_labels=old["named_labels"]+len(NEW),provider_definitions=old["provider_definitions"]+len(NEW),
                observations=old["observations"]+len(NEW),reviewed_uses=old["reviewed_uses"]+len(NEW),
                missing_labels=old["missing_labels"]+len(NEW)-len(COVER))


def read(stem):
    return json.loads((ROOT/DIR/(stem+".json")).read_bytes())


def source_review(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    evidence=read("STUDY-SOURCES")
    sources=evidence["sources"]
    require(len(evidence["P153"]["fig1d_sources"])==6 and len(evidence["P175"]["source_scripts"])==3 and
            len(evidence["P227"]["missing_from_repository"])==4,"Incomplete source provenance")
    patterns={k:re.compile(v,re.I) for k,v in NAMES.items()}
    hits={k:[] for k in ROLES}
    roles={k:{} for k in ROLES}
    for paper in papers:
        pid=paper["paper_id"]
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(raw)==paper["xml_sha256"],"Frozen article differs: "+pid)
        doc=ET.fromstring(raw)
        full=words(doc)
        for k,pat in patterns.items():
            if pat.search(full):
                hits[k].append(pid)
        if pid not in ROLES["gviz"]:
            continue
        rows={r["paragraph_index"]:r for r in paragraphs(doc)}
        for key,owners in ROLES.items():
            if pid not in owners:
                continue
            indices,edition,source,summary=owners[pid]
            anchors=[dict(paragraph_index=i,section=rows[i]["section"],paragraph_sha256=digest(rows[i]["text"].encode()))
                     for i in indices]
            match=patterns[key].search(rows[indices[0]]["match_text"])
            require(match is not None,"Source primary match missing "+pid+"/"+key)
            roles[key][pid]=dict(primary=dict(anchors[0],matched_text=match.group()),supporting=anchors[1:],
                use_summary=summary,version_reported=edition,source=dict(file=source,**sources[source]),
                doi=paper["doi"],pmcid=paper["pmcid"])
    require(all(set(hits[k])==set(v) for k,v in ROLES.items()),"Additional or missing full-document match: "+str(hits))
    return dict(exact_frozen_xmls_verified=len(papers),full_document_patterns=NAMES,matching_documents=hits,roles=roles,
                source_manifest_sha256=digest((ROOT/DIR/"STUDY-SOURCES.json").read_bytes()))


def qualify():
    b,o,s,p=[read(k) for k in ("BUILD","ORIGINAL-COMPARISON","STUDY-PANELS","P175-COMPARISON")]
    jar=b["jar_sha256"]
    require(jar=="23b1df790431d09ebf6b8805b78431bb04a1dc62953fa4e068a349e65a9b5b53" and
            b["passing_tests"]=={"org.jlinalg.cli.GvizCliTest":7} and b["failures"]==b["skipped"]==0 and len(b["controls"])==10,
            "Final packaged checks or unit controls differ")
    for path,expected in b["sha256_sources"].items():
        require(digest((ROOT/path).read_bytes())==expected,"Qualified source differs: "+path)
    require(all(x["jar_sha256"]==jar for x in (o,s,p)) and re.fullmatch(r"[0-9a-f]{64}",jar),"Package identities differ")
    require(o["render_count"]==10 and o["renders_with_pixel_differences"]==0 and
            {v["Gviz"] for v in o["cases"]}=={"1.38.4","1.46.1"},"Original two-edition render calibration differs")
    for x in o["cases"]:
        require(x["expected_rows_exact"] and x["plot"]["differing_pixels"]==0 and x["plot"]["source_nonbackground_pixels"]>0,
                "Original track comparison incomplete")
    require(p["all_rasters_exact"] and set(p["panels"])=={"rs34401996","rs2072114"} and
            all(v["drawn_gene_boxes"]>0 for v in p["panels"].values()),"Released P175 panel comparison differs")
    require(s["P153"]["all_gene_features_equal"] and s["P227"]["all_gene_features_equal"] and
            s["P227"]["typed_missing_exon_identifiers_preserved"]==s["P227"]["original_missing_exon_ids"]==23 and
            all(s[name]["visible_reference_gene_marks"] for name in ("P153","P227")),"Study gene marks differ")
    require(s["P153"]["all_anchors_strands_scores_counts_fdr_and_colors_equal"] and s["P153"]["nonempty_scored_tracks"]==4
            and s["P153"]["scored_arc_paths_verified"] and s["P227"]["all_annotation_and_highlight_ranges_equal"],
            "Physical drawing or study-specific original objects differ")
    arcs=[case for case in o["cases"] if case["case"]=="arcs"]
    require(len(arcs)==2,"Original scored-arc control missing")
    for case in arcs:
        track=case["track_objects"]["interactions"]["P153 links"]
        require(case["Gviz"]=="1.46.1" and track["ordered_anchor_pairs"]==4 and track["strands_match"] and
                len(track["scores"])==len(track["fdr"])==len(track["line_width"])==len(track["all_three_color_vectors"])==4,
                "Scored original arc calibration differs")
    typed=o["typed_metadata_controls"]
    require({c["Gviz"] for c in typed}=={"1.38.4","1.46.1"} and len(typed)==2 and
            all(c["exon_and_symbol_missing_vs_literal_NA_exact"] and c["gene_rows_checked"]==4 and
                c["plot"]["differing_pixels"]==0 for c in typed),"Typed metadata validation differs")
    for name,expected in s["reproduction_source_sha256"].items():
        require(digest((ROOT/"tools/literature/gviz"/name).read_bytes())==expected,"Study replay code differs: "+name)
    ref=read("STUDY-REFERENCES-GCS")
    require(len(ref["files"])==9 and all(v["full_generation_readback_verified"] and str(v["generation"]).isdecimal()
            for v in ref["files"].values()),"Original reference readback incomplete")
    for name in ("STUDIES.md","WORKFLOW.md","P175.md","ORIGINAL.md"):
        require((ROOT/DIR/name).is_file(),"Missing guide "+name)
    return jar


def handover(data):
    title,header,body=data.decode().split("\n\n",2)
    old,new=prior.totals(),totals()
    for fmt,k in (("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),
                  ("All {:,} cataloged","observations"),("{} named tools","named_labels"),("{} missing labels","missing_labels")):
        term=fmt.format(old[k]);require(header.count(term)==1,"Prior handover count differs")
        header=header.replace(term,fmt.format(new[k]))
    header=header.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    blocks=body.split("\n\n")
    i,=[i for i,block in enumerate(blocks) if block.startswith("Gviz has documented visualization uses")]
    blocks[i]=("Gviz 1.38.4 and 1.46.1 now render supplied genomic tracks. GenomicInteractions 1.36.0 renders P153’s "
        "score-scaled enhancer–TSS arcs. Comparisons cover P153’s SPTA1 reference-gene and arc layers, two P175 public "
        "regional reconstructions and the P227 Figure 5F inversion and transcript tracks. The legacy SnapATAC still has two source-reviewed studies. Historical P175 settings and "
        "P227 Figure 5D’s participant alignments remain unavailable. P175 Tables S7 and S8 disagree at the focal chromosome 2 coordinate. LDheatmap, STAR-Fusion and FusionInspector are "
        "separately cataloged as pending. [Rendering](gviz/WORKFLOW.md) · [Study inputs and limits](gviz/STUDIES.md)")
    return "\n\n".join((title,header,*blocks)).encode()


def transition(cache):
    before={k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    keys=[*META[:3],META[7]]
    papers,inventory,summary,ledger,registry=[json.loads(before[k]) for k in [*keys,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Invalid predecessor")
    jar=qualify()
    census=source_review(cache,papers)
    census["qualified_jar_sha256"]=jar
    groups=[]
    for key,by_paper in census["roles"].items():
        if key in NEW:
            name,role=NEW[key]
            require(key not in {r["id"] for r in registry} and not any(r["name"].casefold()==name.casefold() for r in registry),
                    "Previous alias/provider found: "+key)
            definition=dict(id=key,name=name,pattern=NAMES[key],role=role,current_coverage="missing",existing_source=None,
                            coverage_note=PENDING)
            item=dict(definition,implementation_status="missing",implementation_source=None,implementation_scope=PENDING,
                      validation_note=PENDING,source_role_qualification=SOURCE,papers=[],paper_count=0)
            registry.append(definition)
            inventory.append(item)
        else:
            item,=[r for r in inventory if r["id"]==key]
            definition,=[r for r in registry if r["id"]==key]
            name,role=definition["name"],definition["role"]
        if key in COVER:
            require(item["implementation_status"]==definition["current_coverage"]=="missing" and set(item["papers"])==set(by_paper),
                    "Previous coverage attribution changed")
            definition.update(current_coverage=STATUS,existing_source=ENTRY[key],coverage_note=COVER[key])
            item.update(definition,implementation_status=STATUS,implementation_source=ENTRY[key],
                        implementation_scope=COVER[key],validation_note=ACTION,source_role_qualification=SOURCE,
                        current_documentation=DIR+"WORKFLOW.md",current_qualification=DIR+"ORIGINAL-COMPARISON.json",
                        public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                        new_native_family_credit=0,new_upstream_family_credit=1)
        for pid,r in by_paper.items():
            paper,=[p for p in papers if p["paper_id"]==pid]
            a=r["primary"]
            edition=r["version_reported"]
            fields=dict(analysis_role=role,use_summary=r["use_summary"],matched_text=a["matched_text"],
                        evidence_paragraph_index=a["paragraph_index"],evidence_paragraph_sha256=a["paragraph_sha256"],
                        evidence_section=a["section"],evidence_locator=paper["fulltext_url"]+" ("+a["section"]+")",
                        source_role_qualification=dict(record=SOURCE,attribution="primary article and verified software or study release"),
                        reported_version_locator=paper["fulltext_url"] if edition else None)
            if key in COVER:
                obs,=[t for t in paper["tools"] if t["tool_id"]==key]
                record,=[t for t in ledger["reviews"] if t["tool_id"]==key and t["pmcid"]==paper["pmcid"]]
                require(obs["evidence_paragraph_sha256"]==record["evidence_paragraph_sha256"]==a["paragraph_sha256"],
                        "Original paper anchor changed")
                fields.update(implementation_scope_note=COVER[key]+" "+ACTION,current_implementation_qualification=DIR+"BUILD.json")
                obs.update(fields)
                record.update(fields,version_reported=edition)
            else:
                require(not any(t["tool_id"]==key for t in paper["tools"]) and pid not in item["papers"],"Duplicate study use")
                fields["implementation_scope_note"]=PENDING
                paper["tools"].append(dict(tool_id=key,tool=name,usage_context="analysis-method-description",
                    evidence_source_kind="primary-jats-and-released-code",evidence_selection="individually-reviewed-paragraph",
                    version_reported_near_name=edition,review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                    **fields))
                ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,version_reported=edition,**fields))
                item["papers"]=sorted([*item["papers"],pid])
                item["paper_count"]=len(item["papers"])
        groups.append((item,by_paper))
    counts=totals()
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(statuses),gviz_source_roles=SOURCE,
                   gviz_qualification=DIR+"BUILD.json",paper_tool_observations=counts["observations"],
                   reviewed_tool_uses=counts["reviewed_uses"],distinct_named_tools=len(inventory))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],upstream=counts["upstream"],
                   including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Final counts differ")
    after={k:encode(v) for k,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(census)
    desc=(f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
          f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
          f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice=("Original Gviz and GenomicInteractions locus plotting",desc,COVER["gviz"]+" "+COVER["genomicinteractions"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    after[HANDOVER]=handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--apply",action="store_true")
    a=ap.parse_args()
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
