"""Reconcile ggtree with the frozen catalog, including the verified supplemental P041 use."""
import argparse
from collections import Counter
from copy import deepcopy
import json
from pathlib import Path

import treeannotator_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from ggtree.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "418bd786097d29faa33f240f2f2aff76a04241a6"
DIR = "docs/literature/ggtree/"
SOURCE, SCOPE, REGISTRY = [DIR + f for f in ("PAPERS-SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
NOTICE, GUIDE = "ggtree-notice", "literature/ggtree/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/GgtreeCli.java"
COMMANDS = ["ggtree layout", "ggtree render-original"]
METHODS = {
    "P037": "Visualized the marker-gene phylogeny of bacterial assemblies and cultured isolates using ggtree 3.2.1.",
    "P041": "Visualized the human mitochondrial maximum-clade-credibility tree using ggtree, as reported in Supplementary Note 7.",
    "P235": "Used ggtree 3.2.1 to plot phylogenetic trees for the human MUC5AC and MUC5B study.",
}
NOTES = {
    "P037": "The methods name ggtree 3.2.1 for the visualization. Underlying tree inference and distance calculations are attributed separately.",
    "P041": "Supplementary Note 7 names ggtree and gives no package version. Two public renditions agree on four Figure 10 age markers within 13.2 years. The historical tree and per-tip plotting data remain unavailable.",
    "P235": "The authors report ggtree 3.2.1 for tree visualization. Figure 5D shows 18 haplogroup–allele associations; the supplement independently supports three for rs28729516. Both plotting commands also matched direct ggtree on 88 independent MUC5B haplotypes from 44 study donors. The historical IQ-TREE trees and per-tip plotting key remain unavailable.",
}
DETAIL = ("ggtree draws rooted phylogenetic trees and aligns tip annotations with the displayed rows. "
          "The Java layout writes a rectangular SVG, branch coordinates and tip-aligned heatmap tiles. The original R command also renders circular, fan and slanted trees with ggtree 3.2.1.")
ACTION = ("Use unique tree labels for metadata. Record the layout, ordering and branch-length units when comparing figures. "
          "For SKIP3 restore the named input or R package. For FAIL2 check the reported label, file or argument and retry in a new directory.")
PRIORITY = ("**Next multi-paper opportunity is human expression deconvolution with CIBERSORTx.** P046 and P148 used it with different reference signatures. "
            "An original run requires authorized CIBERSORTx access and a Docker token. Check which study signatures and mixture matrices are available. "
            "Supplementary Note 7 of P041 also names Tracer 1.7 for chain diagnostics, HaploGrep2 for haplogroup assignment and PhyloTree as a lineage reference. "
            "Audit these names across the cohort and reconcile them with existing implementations. "
            "MaxQuant (six papers) remains pending a licensed archive. MSFragger (three) needs a licensed runtime, and P133 also needs the correct search FASTA. "
            "Guppy and DRAGEN require the original basecaller or compatible platform. At roughly 21 families per active day, 223 remaining labels represent "
            "about 11 further active days if access and difficulty stay comparable. [CIBERSORTx access](https://cibersortx.stanford.edu/download.php) · "
            "[P041 source, page 25](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf#page=25) · "
            "[MSFragger study inputs](msfragger/README.md)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json","NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-CATEGORICAL.json","STUDY-COMPARISON.json",
            "PAPERS-SOURCE-ROLES.json","STUDY-REFERENCES.json","NATIVE-REFERENCES.json","ORIGINAL-REFERENCES.json","ORIGINAL-RUNTIME.json"]


def read(filename):
    return json.loads((ROOT/DIR/filename).read_bytes())


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1, missing_labels=old["missing_labels"]-1,
                observations=old["observations"]+1, reviewed_uses=old["reviewed_uses"]+1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for fmt, key in [("**{} tool families**","scoped_families"), ("{} native Java","native"), ("{} missing labels","missing_labels"),
                     ("{:,} cataloged paper–tool observations","observations")]:
        old = fmt.format(prior.totals()[key])
        require(intro.count(old)==1, "Prior handover count changed")
        intro = intro.replace(old,fmt.format(totals()[key]))
    prev = prior.REGISTRY.removeprefix("docs/literature/")
    require(prev in intro and sections.count(prior.PRIORITY)==1,"Historical handover changed")
    intro = intro.replace(prev,REGISTRY.removeprefix("docs/literature/"))
    detail = DETAIL+" [Commands](ggtree/README.md) · [Paper comparisons](ggtree/PAPERS.md)"
    notes = "\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers, ledger, record):
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in METHODS:
            continue
        source = record["applied_papers"][pid]
        rows = [r for r in paper["tools"] if r["tool_id"]=="ggtree"]
        reviews = [r for r in ledger["reviews"] if r["tool_id"]=="ggtree" and r["pmcid"]==paper["pmcid"]]
        require(source["pmcid"]==paper["pmcid"] and source["xml_sha256"]==paper["xml_sha256"],"Source identity changed")
        if pid == "P041":
            require(not rows and not reviews, "Supplementary source already counted")
            pdf = source["evidence_pdf"]
            row = dict(tool_id="ggtree", analysis_role="Visualization of a published human mitochondrial phylogeny",
                       use_summary=METHODS[pid], evidence_source_kind="supplementary-pdf", evidence_pdf=deepcopy(pdf),
                       evidence_source_url=pdf["source_url"], evidence_section=source["section"], evidence_locator=pdf["source_url"]+"#page=25",
                       evidence_selection="individually-reviewed-supplementary-PDF-page", usage_context="analysis-method-description",
                       version_reported_near_name=None)
            rows = [dict(row, tool="ggtree", review_status="usage-summary-reviewed; paper-wide-completeness-review-open")]
            reviews = [dict(row, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=None)]
            paper["tools"].append(rows[0])
            paper["tools"].sort(key=lambda r:r["tool_id"])
            ledger["reviews"].append(reviews[0])
        else:
            require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==source["paragraph_sha256"] for r in rows+reviews),
                    "Reviewed paragraph changed in "+pid)
        for r in rows+reviews:
            previous = r.get("source_role_qualification")
            r.update(use_summary=METHODS[pid], implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE, role="applied", previous_source_review=previous))


def qualify():
    build = read("BUILD.json")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and
            set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS}, "Incomplete packaged command verification")
    for name, checksum in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==checksum,"Immutable source differs: "+name)
    native, original, study = [read(f) for f in ["NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json"]]
    require(native["status"]==original["status"]==study["status"]=="PASS","Original or study comparison did not pass")
    require(native["jar_sha256"]==original["jar_sha256"]==build["jar_sha256"],"Packaged scientific producer differs")
    controls = native["controls"]
    require({"muc5ac","muc5b","muc5ac-right","muc5b-cladogram","edge","source-types","numeric-logical"} == {r["name"] for r in controls},
            "Native controls changed")
    for r in controls:
        require(r["all_legend_values_and_original_rgb_match"] and r["all_source_fills_equal"] and r["all_svg_endpoints_and_tile_bounds_match_source_affine_projection"] and
                r["all_svg_text_anchors_inside_canvas"] and r["source_segment_rows"] == 2*r["nodes"],
                "Native geometry or colour differs in "+r["name"])
    empty = native["all_missing_logical_heatmap"]
    require(empty["original_exit"] != 0 and empty["native_exit"] == 0 and empty["explicit_native_warning"] and
            empty["native_transparent_tiles"] == 2, "Empty hue-palette behavior changed")
    for name in ["NATIVE-REFERENCES.json","ORIGINAL-REFERENCES.json"]:
        require(all(obj["full_generation_readback_verified"] for obj in read(name)["objects"]),
                "Reference copy was not fully verified for "+name)
    cases = original["cases"]
    require(original["upstream"] == "3.2.1" and len(cases) == 7, "Incomplete original-release comparison")
    for name, result in cases.items():
        require(result["packaged_exit"] == result["direct_exit"] == 0 and
                all(t["all_fields_byte_identical"] for t in result["tables"].values()), "Original table mismatch in "+name)
        matched = (result["all_pdf_bytes_except_creation_and_modification_dates_identical"] if result["figure_format"] == "pdf"
                   else result["file_byte_identical"])
        require(matched, "Original figure mismatch in "+name)
    require(len(original["diagnostics"]) == 6 and all(d["actionable_warning"] and not d["figure_published"]
            for d in original["diagnostics"].values()), "Failed original commands did not give safe diagnostics")
    categories = read("ORIGINAL-CATEGORICAL.json")
    require(categories["jar_sha256"] == build["jar_sha256"] and categories["categorical_tiles"] == 32 and
            categories["distinct_original_fills"] == 20 and categories["all_original_built_tile_fields_identical"] and
            categories["complete_png_byte_identical"], "Original categorical heatmap did not match upstream")
    runtime = read("ORIGINAL-RUNTIME.json")
    require(runtime["independent_offline_install_versions_match"] and runtime["independent_offline_install_layout_smoke_passed"],
            "Original R library restoration was not verified")
    refs = read("STUDY-REFERENCES.json")
    require(refs["status"] == "PASS" and refs["all_full_generations_verified"] and refs["original_object_count"] == 11,
            "Study source generation verification incomplete")
    muc = study["P235"]
    plots = muc["render_comparisons"]
    require(study["jar_sha256"] == build["jar_sha256"] and len(plots) == 3 and
            sorted(x["tips"] for x in plots.values()) == [3,88,206] and
            sorted(x["heatmap_cells"] for x in plots.values()) == [18,176,1236] and
            all(x["status"] == "PASS" and x["all_node_and_tip_identities_equal"] and
                x["all_tile_labels_values_coordinates_and_native_fills_equal"] for x in plots.values()),
            "Published human study or donor-overlap plot mismatch")
    require(len(muc["inspected_original_worksheets"]) == 21 and not muc["historical_newick_released_in_supplements"] and
            muc["figure5d"]["table_S4_matching_after_original_precision"] == 3 and
            muc["visual_grid_sensitivity"]["matching_printed_r_squared_after_rounding"] == 3 and
            not study["P037"]["study_tree_analyzed"] and study["P041"]["historical_tree_replay"] == "SKIP" and
            len(study["P041"]["published_clade_markers"]) == 4, "Paper evidence or original-input access scope changed")
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE},public_commands=COMMANDS,
                native_commands=COMMANDS[:1],upstream_commands=COMMANDS[1:])


def transition(cache, supplement):
    base = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(base[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record = audit(cache,supplement)
    require(record==read("PAPERS-SOURCE-ROLES.json") and set(record["applied_papers"])==set(METHODS),"Source evidence differs")
    scope = qualify()
    item, = [r for r in inventory if r["id"]=="ggtree"]
    provider, = [r for r in registry if r["id"]=="ggtree"]
    require(item["papers"]==["P037","P235"] and item["implementation_status"]==provider["current_coverage"]=="missing","Prior ggtree coverage differs")
    paper_uses(papers,ledger,record)
    status="native-subset-validated"
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                papers=list(METHODS),paper_count=len(METHODS),public_commands=COMMANDS,native_commands=COMMANDS[:1],upstream_commands=COMMANDS[1:],
                public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
                paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    statuses=Counter(r["implementation_status"] for r in inventory)
    pdf_uses=sum(r.get("evidence_source_kind")=="supplementary-pdf" for p in papers for r in p["tools"])
    require(pdf_uses==summary["supplementary_pdf_observations"]+1,"Supplement source was not added exactly once")
    summary.update(current_effective_registry=REGISTRY,ggtree_scope=SCOPE,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"],supplementary_pdf_observations=pdf_uses)
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],
                                               including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,"New census differs")
    for current, name, key in [(inventory,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")]:
        old=json.loads(base[name])
        if name==META[7]:
            old=old["reviews"]
        require([r for r in old if r[key]!="ggtree"]==[r for r in current if r[key]!="ggtree"],"Unrelated record changed: "+name)
    def unrelated(items):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="ggtree"]) for p in items]
    require(unrelated(papers)==unrelated(json.loads(base[META[0]])),"An unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=list(METHODS),new_observations=1,
                 quantitatively_checked_papers=["P041","P235"], source_attribution_only=["P037"],
                 added_supplementary_uses=["P041"],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(base[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("ggtree phylogenetic visualization",counts,DETAIL+" "+" ".join(NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(base,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(base,after)
    return base,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--p041-supplement",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    missing=[f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing:
        parser.exit(3,"SKIP3. Finish qualification for "+", ".join(missing)+"\n")
    before,after=transition(args.xml_cache,args.p041_supplement)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
