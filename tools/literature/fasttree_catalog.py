"""Promote one source-tested upstream FastTree family across the frozen 250-paper catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import biostrings_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "466d09d912ed33dad588122d908781b4baee3129"
DIR = "docs/literature/fasttree/"
SOURCE, REGISTRY = DIR + "SOURCE-ROLES.json", DIR + "REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/FastTreeCli.java"
NOTICE = "fasttree-original-phylogeny-notice"
STATUS = "upstream-adapter-validated"
PATTERN = re.compile(r"(?<![A-Za-z])fast[\s-]?tree(?:mp)?(?![A-Za-z])", re.I)
SCOPES = {
    "P017": "The paper describes default protein and back-translated codon trees. The released README specifies default FastTree on protein alignments and ETE back-translation without a tree builder in the displayed ETE workflow. The exact historical patch and codon-tree invocation remain unspecified.",
    "P026": "The paper reports FastTree 2.1.11 with the LG protein model. The packaged LG model was checked with an independent mammalian alignment. The paper's alignment and tree were not replayed.",
    "P037": "The paper reports FastTree 2.1.10, JTT and CAT followed by Gamma20 rescaling. Seven public assemblies supplied 43 marker alignments for the six cultured isolates and the outgroup. All four comparable cultured-isolate clades and all 15 distance ranks agreed with Figure 4a. Branch distances differed, and the 11 study MAGs were unavailable for this input replay."
}
P017_SUMMARY = ("The article reports default FastTree2 on aligned proteins and describes trees from back-translated codon alignments. "
                "The authors' release explicitly calls default FastTree on proteins and ETE for back-translation. Its displayed ETE command selects no tree builder.")
P017_README = "https://github.com/AlvaroRodriguezDelRio/nov-fams-pipeline/blob/60cb02006eeb67998ff37bed911ce6a0c80a3d39/README.md#L75-L77"
P017_SHA = "af33dc5c910c235e3fc517ea6aebc5c6c518821d6fa2c91e9fad6fcd3ea24a9b"
SCOPE = ("Serial original FastTree 2.1.10 and 2.1.11 infer trees from supplied aligned nucleotide or protein FASTA. "
         "The Java entry checks alignment widths, names, complete tree tips, branch lengths and reported local supports.")
ACTION = ("Choose the paper's edition and model when reported. Preserve source warnings, distinguish unrooted estimation from "
          "subsequent rooting and inspect which original taxa and alignments were available for study comparisons.")


def baseline(name):
    return subprocess.check_output(["git", "cat-file", "blob", BASE+":"+name], cwd=ROOT)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1, missing_labels=old["missing_labels"]-1)


def audit(cache, papers):
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    found, roles = {}, {}
    prior_file = "docs/literature/omics-study-roles/SOURCE-ROLES.json"
    existing = json.loads(baseline(prior_file))["roles"]["fasttree"]
    required = {"P017": [43, 47], "P026": [21], "P037": [64]}
    require(set(existing) == set(required), "Existing source role membership changed")
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(raw) == paper["xml_sha256"], "Frozen article changed: "+pid)
        xml = ET.fromstring(raw)
        if not PATTERN.search(words(xml)):
            continue
        hits = [p for p in paragraphs(xml) if PATTERN.search(p["text"])]
        found[pid] = [p["paragraph_index"] for p in hits]
        if pid not in required:
            continue
        obs, = [r for r in paper["tools"] if r["tool_id"] == "fasttree"]
        anchors = [dict(paragraph_index=p["paragraph_index"], section=p["section"],
                        paragraph_sha256=digest(p["text"].encode())) for p in hits]
        role = existing[pid]
        require(anchors[0]["paragraph_sha256"] == obs["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"]
                and role["version_reported"] == obs["version_reported_near_name"] and obs["use_summary"] == role["use_summary"],
                "Original reviewed observation differs: "+pid)
        roles[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                          primary=anchors[0], supporting=anchors[1:], historical_version=role["version_reported"],
                          use_summary=P017_SUMMARY if pid == "P017" else role["use_summary"],
                          paper_specific_coverage=SCOPES[pid], prior_source=prior_file)
    require(found == required, "Unexpected full-document or Methods FastTree matches: "+str(found))
    roles["P017"]["release_code"] = dict(url=P017_README, bytes=12703, sha256=P017_SHA, lines=[75, 77],
        protein_command="Default FastTree on gene-family protein alignments",
        ETE_workflow="clustalo_default-none-none-none", historical_codon_tree_command_resolved=False)
    return dict(verified_frozen_articles=len(papers), search_pattern=PATTERN.pattern,
                literal_full_document_and_body_matches=found, roles={"fasttree":roles})


def qualify():
    names = ("BUILD", "RUNTIMES", "REFERENCE-GCS", "ORIGINAL-COMPARISON", "P037-COMPARISON", "P037-FIGURE", "P037-REFERENCE-GCS")
    raw = {n:(ROOT/DIR/(n+".json")).read_bytes() for n in names}
    evidence = {n:json.loads(v) for n,v in raw.items()}
    b = evidence["BUILD"]
    jar = b["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and b["failures"] == b["skipped"] == 0
            and b["passing_tests"] == {"org.jlinalg.cli.FastTreeCliTest":4,"org.jlinalg.cli.FastTreeDataTest":5} and len(b["controls"]) == 11, "Packaged normal CLI controls incomplete")
    require(all(digest((ROOT/k).read_bytes()) == v for k,v in b["sha256_sources"].items()), "Tested source differs")
    runtimes = evidence["RUNTIMES"]["runtimes"]
    require({r["version"] for r in runtimes} == {"2.1.10","2.1.11"} and all(r["serial"] and not r["source_modified"] and
            re.fullmatch("[0-9a-f]{64}",r["executable_sha256"]) for r in runtimes), "Original executable identities incomplete")
    original = evidence["ORIGINAL-COMPARISON"]
    require(original["jar_sha256"] == jar and original["complete_tree_matches"] == 20 and
            original["tip_identities_checked"] == 140 and original["branch_lengths_checked"] == 220 and
            original["support_values_checked"] == 80 and len(original["runs"]) == 20 and
            all(r["complete_tree_identical"] for r in original["runs"].values()), "Original tree comparisons incomplete")
    modes = {(r["version"], r["type"], r["model"], r["gamma20"]) for r in original["runs"].values()}
    expected_modes = {(version, kind, model, gamma) for version in ("2.1.10","2.1.11") for kind, models in
                      (("protein",("jtt","lg","wag")),("nucleotide",("jc","gtr"))) for model in models for gamma in (False,True)}
    require(modes == expected_modes and original["aligned_sites"] == {"nucleotide":9993,"protein":3331}
            and len(set(original["primate_taxa"])) == 7, "Missing original model or rate-mode comparison")
    require(len(original["wrong_version"]) == 2 and all(r["exit_code"] == 3 and not r["tree_published"]
            for r in original["wrong_version"]), "Wrong-edition skip checks missing")
    compressed = original["gzip_seed_control"]
    require(compressed["version"] == "2.1.11" and compressed["seed"] == 41 and compressed["default_model"] == "jtt"
            and compressed["complete_tree_identical"] and compressed["both_hashes_match_package"]
            and compressed["input_gzip_sha256"] != compressed["decompressed_alignment_sha256"],
            "Gzip replay, explicit seed or preserved input digest differs")
    warnings = original["ignored_character_controls"]
    require(len(warnings) == 2 and {r["version"] for r in warnings} == {"2.1.10","2.1.11"} and
            all(r["prominent_warning_matched"] and r["complete_tree_identical"] and
                r["upstream_warning"] == "Ignored unknown character ? (seen 1 times)" for r in warnings),
            "Original ignored-character warning is not visible in the normal CLI")
    boundaries = original["boundary_cases"]
    require({(r["version"],r["case"]) for r in boundaries} ==
            {(v,c) for v in ("2.1.10","2.1.11") for c in ("one","same","distinct","duplicate")}
            and all((r["upstream_exit"],r["packaged_exit"],r["tree_published"]) ==
                    ((1,2,False) if r["case"] == "duplicate" else (0,0,True)) for r in boundaries),
            "Source name and degenerate-tree controls incomplete")
    figure = evidence["P037-FIGURE"]
    require(figure["panel"] == "Figure 4a" and figure["displayed_tips"] == 17 and figure["drawn_branches"] == 32
            and len(set(figure["tip_order"])) == 17 and len(figure["distances"]) == 136
            and figure["cultured_isolate_projection"] and len(figure["scale_ticks_pdf_points"]) == 3,
            "Published P037 figure geometry comparison incomplete")
    refs = evidence["REFERENCE-GCS"]["public_reference_files"]
    require(len(refs) == 5 and all(r["full_generation_readback_verified"] and str(r["generation"]).isdigit() and
            r["restore"] for r in refs.values()), "Public calibration references unavailable")
    inputs = evidence["P037-REFERENCE-GCS"]["source_files"]
    require(len(inputs) == 16 and sum(r["bytes"] for r in inputs.values()) == 35998152 and
            all(r["full_generation_readback_verified"] and str(r["generation"]).isdigit()
                and r["restore"] and re.fullmatch("[0-9a-f]{64}", r["sha256"]) for r in inputs.values()),
            "P037 source reference recovery incomplete")
    study = evidence["P037-COMPARISON"]
    require(study["jar_sha256"] == jar and study["original_version"] == "2.1.10" and
            study["reconstructed_input"] and study["native_original_newick_byte_exact"] and study["marker_count"] == 43,
            "Independent P037 study-input and original-software check incomplete")
    match = study["figure_comparison"]
    require(study["taxa"] == {"study_isolates":6,"outgroup":1,"historical_total":18,"historical_MAGs":11}
            and study["alignment_columns"] == 6988 and study["complete_study_isolates"] == 6 and study["outgroup_markers"] == 42
            and study["original_executable_sha256"] == next(r["executable_sha256"] for r in runtimes if r["version"] == "2.1.10"),
            "P037 comparison cohort or original executable changed")
    require(match["source_figure_sha256"] == digest(raw["P037-FIGURE"]) and match["rooted_projection_matches"] and
            match["nontrivial_rooted_clades_matched"] == match["nontrivial_rooted_clades_tested"] == 4 and
            match["all_pairwise_distances_compared"] == 15 and match["distance_ranks_agree"] and
            not match["all_distance_values_agree_at_display_precision"] and
            not match["historical_alignment_recovered"] and not match["historical_machine_newick_recovered"],
            "P037 figure comparison or historical availability differs")
    return jar,{k:digest(v) for k,v in raw.items()}


def handover(raw):
    title, summary, text = raw.decode().split("\n\n", 2)
    old, new = prior.totals(), totals()
    for template, key in (("**{} tool families**","scoped_families"), ("{} upstream integrations","upstream"), ("{} missing labels","missing_labels")):
        current = template.format(old[key])
        require(summary.count(current) == 1, "Missing handover count: "+current)
        summary = summary.replace(current, template.format(new[key]))
    summary = summary.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    note = ("FastTree 2.1.10 and 2.1.11 now have a tested tree-inference command. P017's protein command is documented, its historical "
            "codon-tree invocation remains unresolved, and the P026 paper tree was not replayed. P037’s reconstruction recovered four cultured-isolate clades and 15 distance ranks. Absolute branch distances differed and the 11 study MAGs were absent. "
            "[Commands](fasttree/WORKFLOW.md) · [Study scope and source evidence](fasttree/SOURCE-ROLES.json) · [P037 reconstruction](fasttree/P037.md)")
    next_step = ("The native Linux Conda backend for nf-core/hic 2.1.0 ran all 77 tasks of the complete Arima control. Both samples "
                 "had 59,091 valid pairs and the Java audit checked 161,924 raw pixels. The saved per-sample and per-resolution "
                 "measurements matched the previous Apptainer run. Use the tested package lock when installing. P228’s full human "
                 "FASTQ replay remains pending. Its 473.9 million read pairs require a scalable exact check of read identifiers and "
                 "contact pixels. The GRCh38 FASTA and its FASTA index are archived in GCS. [Hi-C setup](../nfcore-hic210.md) · [Arima "
                 "control](nfcore-hic210-conda/QUALIFICATION.json) · [Human benchmark and resource needs](nfcore-hic210-conda/P228.md)")
    return "\n\n".join((title,summary,note,next_step,text)).encode()


def transition(cache):
    before = {k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    fields = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*fields,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry) == prior.totals(), "Frozen predecessor counts differ")
    source = audit(cache, papers)
    jar, evidence = qualify()
    source.update(qualified_jar_sha256=jar, technical_receipts_sha256=evidence)
    roles = source["roles"]["fasttree"]
    definition, = [r for r in registry if r["id"] == "fasttree"]
    item, = [r for r in inventory if r["id"] == "fasttree"]
    require(item["implementation_status"] == definition["current_coverage"] == "missing" and set(item["papers"]) == set(roles),
            "Historical FastTree membership or status differs")
    definition.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=SCOPE,
                validation_note=ACTION, source_role_qualification=SOURCE, current_documentation=DIR+"WORKFLOW.md",
                current_qualification=DIR+"ORIGINAL-COMPARISON.json", public_CLI_available=True,
                global_CLI_dispatch_available=True, new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1)
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        obs, = [r for r in paper["tools"] if r["tool_id"] == "fasttree"]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == "fasttree" and r["doi"] == paper["doi"]]
        require(obs["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"], "Ledger anchor differs")
        for r in [obs,review]:
            r.update(use_summary=roles[pid]["use_summary"], implementation_scope_note=SCOPES[pid],
                     source_role_qualification=dict(record=SOURCE, attribution="individually reviewed primary study"),
                     current_implementation_qualification=DIR+("P037-COMPARISON.json" if pid == "P037" else "ORIGINAL-COMPARISON.json"))
    counts = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(implementation_status_counts=dict(statuses), current_effective_registry=REGISTRY,
                   fasttree_source_roles=SOURCE, fasttree_qualification=DIR+"ORIGINAL-COMPARISON.json")
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], upstream=counts["upstream"],
        including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry) == counts, "Current catalog census differs")
    after = {k:encode(v) for k,v in zip([*fields,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE] = encode(source)
    desc = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("Original FastTree phylogenetic inference",desc,SCOPE,ACTION,"literature/fasttree/WORKFLOW.md",NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,roles)],None,notice))
    after[HANDOVER] = handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    previous, current = transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,previous,current,args.apply)
    print(json.dumps(totals(),sort_keys=True))
