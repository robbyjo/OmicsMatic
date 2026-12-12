"""Admit the source-anchored P062 SysVI implementation into the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline
from illumina_study_catalog import update_checksums
from numpy_p204_catalog import replace_once
from paper_role_publication import publish_review_views, require, update_outputs


BASE = "0cb0f13871f0de4f01d52516e78ae2ed469bbb79"
DIR = "docs/literature/sysvi/"
SCOPE, REGISTRY = DIR+"CATALOG-SCOPE.json", DIR+"REGISTRY.json"
GUIDE = "literature/sysvi/ORIGINAL.md"
SOURCE = "src/main/java/org/jlinalg/cli/SysviCli.java"
STATUS = "upstream-adapter-validated"
XML = "bcbebc68b9d568732820eb94dd23b42e575f6d5d037d28d9eabf64e4ad83d61f"
NLM_XML = "3952660bec03ca8d005b321b2aa5f394a2f4d2e1be74f5852fa0ad2129b84a55"
ANCHOR = "fdf34b81ceb66604bbc42478f2d06eb90c29805d1215bf9ec6862d0afe7f7af9"
DOI = "10.1038/s41586-026-10964-z"
ROLE = ("The authors used SysVI to integrate nuclei on Pearson-normalized highly variable genes. "
        "They trained for 100–200 epochs across clusters and 5–30 epochs within individual cell types.")
METHOD = ("The adapter trains the original scvi-tools SysVI model, saves its checkpoint and computes "
          "posterior-mean embeddings for reference and query cells. The native Java encoder applies "
          "exported weights and the training batch and covariate mappings to normalized H5AD inputs.")
ACTION = ("Supply normalized expression for every training gene and the registered batch and covariate "
          "columns. Use a matching upstream Python environment for fit or embed, and a fitted encoder "
          "for Java inference. For SKIP3 supply the missing file, runtime or device. For FAIL2 correct "
          "the reported identifiers, category, model configuration or numerical inputs, then retry in a fresh directory.")
OLD_PRIORITY = ("P062 used SysVI on Pearson-normalized highly variable genes in an Alzheimer’s disease "
                "single-cell study. The authors report 100–200 training epochs for the combined clusters "
                "and 5–30 for individual cell types. Check public inputs and training configuration for "
                "this integration model. [P062 methods](https://doi.org/10.1038/s41586-026-10964-z)")


def evidence(commit):
    require(re.fullmatch(r"[a-f0-9]{40}", commit), "Supply an immutable science commit")
    names = ("PACKAGED-VALIDATION.json","NATIVE-CONTROLS.json","TUTORIAL-RESULTS.json","TUTORIAL-REFERENCE.json",
             "P062-RESULTS.json","P062-PREPARATION.json","P062-REFERENCES.json","ORIGINAL-VALIDATION.json","P062-ARCHIVE.json")
    blobs = {name: raw_git(commit, DIR+name) for name in names}
    data = {name: json.loads(blob) for name,blob in blobs.items()}
    package, native, tutorial, reference, paper, prepared, study_reference, original_run, archive = (data[name] for name in names)
    original_bytes = raw_git(commit,"docs/literature/pywgcna/P062-REFERENCES.json")
    original = json.loads(original_bytes)
    require(original["study"] == "P062" and original["series"] == "GSE292137" and len(original["files"]) == 18,
            "Original 18 GSE292137 files are missing")
    require(study_reference["reference_manifest_sha256"] == hashlib.sha256(original_bytes).hexdigest()
            and study_reference["article_xml_sha256"] == NLM_XML and study_reference["article_xml_md5_verified_against_nlm_metadata"]
            and study_reference["methods_normalized_utf8_sha256"] == ANCHOR
            and study_reference["doi"] == DOI and study_reference["complete_generation_readback"]
            and study_reference["restored_files_verified_against_public_manifest"] == 18
            and len(study_reference["discovery_libraries"]) == 6,
            "Original article paragraph or generation readback differs")
    require(prepared["paper"] == "P062" and prepared["scanpy_version"] == "1.10.4"
            and prepared["raw_total"] == 81970 and len(prepared["libraries"]) == 6,
            "Unexpected discovery data or preprocessing release")
    require(package["targeted_junit_tests"].get("org.jlinalg.cli.SysviCliTest",0) >= 3
            and package["targeted_junit_tests"].get("org.jlinalg.cli.SysviEncodeTest",0) >= 3,
            "Missing targeted tests for fitting, embedding or Java encoding")
    for sub in ("fit","embed","encode"):
        require(package["packaged_controls"][sub+"_help"] == 0 and package["packaged_controls"][sub+"_missing_input"] == 3,
                "Packaged help or missing-input controls differ")
    for resource,sha in package["packaged_python_resource_sha256"].items():
        require(hashlib.sha256(raw_git(commit,"src/main/resources/org/jlinalg/omics/"+resource)).hexdigest() == sha,
                "Packaged and committed scientific code differ: "+resource)
    jar = package["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}",jar) and native["jar_sha256"] == tutorial["jar_sha256"] == paper["jar_sha256"] == jar,
            "Native, public and package qualifications must use the same JAR")
    require(archive["jar_sha256"] == jar and archive["full_member_readback"] and
            archive["members_read_back"] == len(archive["members"]) == 75 and archive["bytes"] > 0,
            "Study archive contents or package identity differ")
    require(original_run["jar_sha256"] == jar and original_run["provider"] == "1.3.0"
            and original_run["training_rows"] == 64 and original_run["query_rows"] == 14
            and all(0 <= err <= 1e-6 for err in original_run["max_abs_error"].values())
            and original_run["exported_encoder_verified"] and original_run["negative_controls"] ==
            {"missing-input":3,"bad-column":2,"bad-indices":2,"missing-checkpoint":3,"unseen-category":2,"missing-feature":2},
            "Original release, model inference or error controls differ")
    require(reference["verified_readback_sha256"] == reference["sha256"], "Unverified second-cohort public input")
    require(native["scvi_tools"] == "1.3.0" and set(native["comparisons"]) == {"onehot","embeddings"},
            "Missing fitted original architecture controls")
    for case in native["comparisons"].values():
        require(set(case["cases"]) == {"dense","csr","csc"}, "Missing native query layout")
        for run in case["cases"].values():
            require(run["coordinates"] == 96 and run["coordinates_exceeding_tolerance"] == 0
                    and run["identical_cell_ids_and_order"], "Independent fitted posterior means differ")
    tutorial_data = tutorial["direct"]
    require(tutorial_data["versions"]["scvi-tools"] == "1.3.0" and tutorial_data["source_sha256"] == reference["sha256"]
            and (tutorial_data["epochs"],tutorial_data["systems"],tutorial_data["rows"],tutorial_data["genes"]) == (200,2,10000,1768)
            and tutorial["train_cells"] == 9000 and tutorial["validation_cells"] == 1000, "Tutorial source or fit differs")
    require(len(tutorial["history_comparisons"]) == 14 and all(h["matched_within_tolerance"]
            and h["fields"] > 0 for h in tutorial["history_comparisons"].values()),
            "Tutorial training loss histories differ from the independent run")
    for key in ("independent_fit","restored_model","native_java_encoder"):
        test = tutorial["comparisons"][key]
        require(test["fields"] == tutorial_data["rows"] * tutorial_data["latent_dimensions"]
                and 0 <= test["maximum"] <= 2e-4, "Tutorial posterior comparison failed: "+key)
    require(tutorial["comparisons"]["native_java_encoder"]["maximum"] <= 4e-6, "Pancreas native precision differs")
    require(paper["paper"] == "P062" and paper["data_source"] == "GSE292137"
            and set(paper["cases"]) == {"all100","glut5","glut30"}, "Missing GSE292137 study comparisons")
    for name,epochs in (("all100",100),("glut5",5),("glut30",30)):
        fit = paper["cases"][name]
        m = fit["model"]
        require(fit["method"] == "scvi.external.SysVI" and m["epochs"] == epochs and m["genes"] > 0
                and m["versions"]["scvi-tools"] == "1.3.0" and m["heldout"] > 0
                and m["full_cohort"] == m["training_input"] + m["heldout"]
                and m["training_input"] == m["fitted_cells"] + m["validation_cells"],
                "Study train/validation/held-out counts differ: "+name)
        prep = prepared["all_types" if name == "all100" else "glutamatergic_enriched"]
        require(prep["training_cells"] == m["training_input"] and prep["cells"] == m["full_cohort"]
                and prep["held_out_cells"] == m["heldout"] and prep["residual_values_checked"] == m["full_cohort"]*m["genes"]
                and 0 <= prep["max_float32_residual_difference"] <= 1e-5,
                "Posterior cohort and independently checked Pearson residual inputs differ: "+name)
        for key,axis,tol in (("fit","training_input",1e-5),("saved_embed","full_cohort",1e-5),
                             ("native_all","full_cohort",1e-4),("native_training","training_input",1e-4),
                             ("native_heldout","heldout",1e-4)):
            result = fit[key]
            require(result["coordinates"] == 15*m[axis] and 0 <= result["max_abs"] <= tol,
                    "Incomplete or discordant study result: "+name+" "+key)
        require(fit["history"]["coordinates"] > 0 and 0 <= fit["history"]["max_abs"] <= 1e-5,
                "Study learning histories differ: "+name)
    total = paper["cases"]["all100"]["model"]
    neurons = paper["cases"]["glut5"]["model"]
    require(neurons["training_input"] == paper["cases"]["glut30"]["model"]["training_input"]
            and neurons["full_cohort"] == paper["cases"]["glut30"]["model"]["full_cohort"],
            "Neuronal epoch settings used different cell populations")
    coordinates = sum(case["native_all"]["coordinates"] for case in paper["cases"].values())
    max_difference = max(case["native_all"]["max_abs"] for case in paper["cases"].values())
    study = (f"Using GSE292137, the combined 100-epoch model used {total['training_input']:,} nuclei for training and validation "
             f"and embedded {total['full_cohort']:,} nuclei. The 5- and 30-epoch models each embedded "
             f"{neurons['full_cohort']:,} nuclei selected by a glutamatergic marker screen. Java and independent original-runtime fits "
             f"had a maximum absolute difference of approximately {max_difference:.7f} across {coordinates:,} full-cohort latent coordinates. "
             "The authors’ fitted checkpoint and latent coordinates were unavailable for direct comparison. "
             "In a separate mouse–human pancreas tutorial, the Java encoder agreed with the original model "
             "within 0.000004 across all 150,000 latent coordinates.")
    return dict(science_commit=commit, jar_sha256=jar, study=study,
                original_study_manifest_sha256=hashlib.sha256(original_bytes).hexdigest(),
                evidence_sha256={name: hashlib.sha256(blob).hexdigest() for name,blob in blobs.items()})


def transition(proof):
    before,papers,tools,summary,ledger,providers,registry,prior,notice = read_baseline(BASE)
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    require((prior["scoped_families"],prior["missing_labels"],registry) ==
            (451,133,"docs/literature/clumpp/REGISTRY.json"), "Unexpected predecessor catalog")
    paper, = (p for p in papers if p["paper_id"] == "P062")
    require((paper["xml_sha256"],paper["doi"],paper["pmcid"]) == (XML,DOI,"PMC13668712"), "P062 article source differs")
    use, = (u for u in paper["tools"] if u["tool_id"] == "sysvi")
    review, = (r for r in ledger["reviews"] if r["tool_id"] == "sysvi" and r["pmcid"] == paper["pmcid"])
    require(use["evidence_paragraph_index"] == 43 and review["doi"] == DOI, "P062 source locator differs")
    study = proof["study"]
    for row in (use,review):
        require(row["evidence_paragraph_sha256"] == ANCHOR, "P062 SysVI methods paragraph differs")
        row["superseded_use_summary"] = row["use_summary"]
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row.update(use_summary=ROLE, implementation_scope_note=METHOD+" "+study, sysvi_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "sysvi")
    provider, = (t for t in providers if t["id"] == "sysvi")
    require(tool["papers"] == ["P062"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous SysVI credit differs")
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=SOURCE, coverage_note=METHOD)
    tool.update(provider, implementation_status=STATUS, implementation_source=SOURCE, implementation_scope=METHOD,
                native_commands=["sysvi encode"], upstream_commands=["sysvi fit","sysvi embed"],
                public_commands=["sysvi fit","sysvi embed","sysvi encode"], current_qualification=SCOPE,
                current_documentation="docs/"+GUIDE, source_roles_reviewed=1, paper_role_coverage={"P062":ROLE},
                validation_note=ACTION, study_validation_note=study, project_adapter_available=True,
                public_CLI_available=True, global_CLI_dispatch_available=True, native_workflow_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1,
                full_study_workflows_reproduced=False)
    counts = Counter(t["implementation_status"] for t in tools)
    census = dict(prior,scoped_families=prior["scoped_families"]+1,upstream=prior["upstream"]+1,
                  missing_labels=prior["missing_labels"]-1)
    summary.update(current_effective_registry=REGISTRY,sysvi_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"],upstream=census["upstream"],
         scoped=census["scoped_families"],including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    repairs = reconcile_named_coverage(tools,providers)["provider_fields_corrected"]
    require(not any(repairs.values()) and validate(papers,tools,summary,ledger,providers) == census,
            "Updated provider fields or catalog totals differ")
    scope = dict(proof,previous_catalog=BASE,applied_papers=["P062"],applied_labels=["sysvi"],counts=census,
                 source_anchor=dict(pmcid=paper["pmcid"],doi=DOI,index=43,sha256=ANCHOR,
                                    frozen_europe_pmc_xml_sha256=XML,independent_nlm_xml_sha256=NLM_XML),
                 qualified_scope=METHOD,required_actions=ACTION,new_article_observations=0,
                 new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1,
                 full_study_workflows_reproduced=False)
    values = papers,tools,summary,ledger,providers,scope
    after = {path: encode(value) for path,value in zip([*META[:3],META[7],REGISTRY,SCOPE],values)}
    blocks = before[HANDOVER].decode().split("\n\n")
    for old,new in (("**451 tool families**","**452 tool families**"),("260 upstream integrations","261 upstream integrations"),
                    ("133 missing labels","132 missing labels"),("clumpp/REGISTRY.json","sysvi/REGISTRY.json")):
        blocks[1] = replace_once(blocks[1],old,new)
    index, = (i for i,block in enumerate(blocks) if block.startswith("**Next implementation priority.**"))
    blocks[index] = replace_once(blocks[index],OLD_PRIORITY+" ","")
    blocks[2:2] = [study+" [P062 analysis](sysvi/P062.md)",ACTION+" [SysVI commands](sysvi/ORIGINAL.md)"]
    after[HANDOVER] = "\n\n".join(blocks).encode()
    priority = "docs/literature/IMPLEMENTATION_PRIORITY.md"
    before[priority] = raw_git(BASE,priority)
    after[priority] = replace_once(before[priority].decode(),OLD_PRIORITY,study+" [P062 analysis](sysvi/P062.md)").encode()
    headline = ("250 papers · 620 distinct names · 452 validated families (191 native, 261 upstream) · "
                "3,152 documented observations · 132 missing article-text labels")
    roles = {"P062":{"use_summary":ROLE,"primary":{"section":use["evidence_section"],"sha256":ANCHOR}}}
    banner = ("SysVI single-cell integration",headline,study+" "+METHOD,ACTION,GUIDE,"sysvi-notice",notice)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,banner))
    marker = "(p.paper_id==='P180'&&t.tool_id==='clumpp')?'<p>'+esc(t.implementation_scope_note)"
    after[META[8]] = replace_once(after[META[8]].decode(),marker,
               marker.replace(")?'",")||(p.paper_id==='P062'&&t.tool_id==='sysvi')?'")).encode()
    update_checksums(before,after)
    return before,after,census


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--science",required=True)
    modes = parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan","apply","check"):
        modes.add_argument("--"+mode,action="store_true")
    args = parser.parse_args()
    before,after,census = transition(evidence(args.science))
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(dict(science_commit=args.science,counts=census,paths=sorted(after))))
