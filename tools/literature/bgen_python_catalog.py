"""Publish the source-qualified Python bgen family in the frozen 250-paper catalog."""
import argparse
import hashlib
import json
from collections import Counter

import peakachu_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "3fbe4ce44fe24c654353a2d0fc753d84aed4aa95"
PACKAGE = "e107219633e9691a5227116155d933d941ee59a4"
STUDY = "7118bee1032d02837f02b556b8032944e9d12b3d"
TOOL = "bgen-python"
DIR = "docs/literature/bgen-python/"
REGISTRY, SCOPE, ROLES = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/BgenWriterCli.java"
NATIVE = ["bgen-writer write","bgen-writer impairment"]
UPSTREAM = ["bgen-writer " + op for op in ("write-original","read-original","impairment-original","deeprvat-original")]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
GUIDE, NOTICE = "literature/bgen-python/NATIVE.md", "bgen-python-notice"
DETAIL = ("Java writes BGEN Layout 2 for unphased diploid biallelic probabilities and DeepRVAT impairment scores. "
          "The Python adapter reads and writes original BGEN files and runs the authenticated July and September DeepRVAT conversions. "
          "These operations count as one native family.")
QUALIFIED = ("P154 used Python bgen for per-gene pseudovariants. Three further papers describe BGEN input files. "
             "Checks include released numerical fixtures, measured human genotypes and an independent PLINK 2 and REGENIE 3.4.1 comparison.")
NOTES = {"P154":"The paper cites bgen 1.6.1. The tagged environment pins 1.6.3. The authors encode (score,0,1-score) for AA, AC and CC with 16-bit precision, and store the GTF interval length as the site position. The A dosage equals twice the score. In the authors' REGENIE --ref-first analysis, C is the effect allele. The original UK Biobank score matrix requires approved access."}
ACTION = ("Check the effect allele, sample IDs, GTF edition and repeat selection. Review WARNINGS.md before consuming output. "
          "Restore missing inputs or install the documented Python runtime for SKIP3. For FAIL2 correct invalid probability triples, source hashes or input layouts and rerun in a fresh directory. "
          "Use a reader verified for BGEN free metadata and check whether explicit imputation INFO filtering removes pseudovariants.")

def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def handover(raw):
    blocks = raw.decode().split("\n\n")
    for before, after in (("**406 tool families**", "**407 tool families**"), ("156 native", "157 native"),
                          ("173 missing labels", "172 missing labels"), ("peakachu/REGISTRY.json", "bgen-python/REGISTRY.json")):
        require(before in blocks[1], "Predecessor handover differs at " + before)
        blocks[1] = blocks[1].replace(before, after, 1)
    old = next(i for i, block in enumerate(blocks) if block.startswith("**Next feasible human GWAS priority is Python bgen"))
    queue = blocks[old]
    blocks[old] = ("**Next feasible chromatin tool is FitHiChIP (P013).** Compare the original coverage-bias regression and merged loops on 1-kb Micro-C maps and MACS2 broad peaks with the released source settings and calls. "
                   "[Study methods](https://doi.org/10.1038/s41586-024-08333-9). " + queue[queue.index("BCLConvert (three studies)"):])
    info = [DETAIL + " [Native BGEN operations](bgen-python/NATIVE.md) · [Original Python operations](bgen-python/ORIGINAL.md)",
            QUALIFIED + " " + NOTES["P154"] + " [Study controls](bgen-python/PAPERS.md) · [Original Zarr workflow](bgen-python/ZARR.md)",
            ACTION + " [Measured allele, regression and skip controls](bgen-python/ZARR-DOWNSTREAM.json)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()

def evidence(study):
    require(study is not None and len(study) == 40, "Supply the published study commit")
    b = raw_git(PACKAGE,DIR+"BUILD.json")
    build = json.loads(b)
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] >= 16 and
            len(build["packaged_entry_checks"]) >= 13, "Packaged BGEN tests changed")
    for file, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,file).replace(b"\r\n",b"\n")) == digest, "Packaged source digest changed for "+file)
    hashes = {}
    def report(name):
        blob = raw_git(study, DIR+name)
        hashes[name] = sha(blob)
        return json.loads(blob) if name.endswith(".json") else blob

    roles = report("SOURCE-ROLES.json")
    require((roles["fixed_papers"],roles["papers_with_body_mention"],roles["direct_uses"],roles["format_only_mentions"]) ==
            (250,4,1,3), "BGEN format/software attribution differs")
    direct = report("STUDY-DIRECT.json")
    checks = list(direct["cases"].values())
    for selection in ("beta25","unweighted","average"):
        selected=[r for k,r in direct["cases"].items() if k.endswith("/"+selection)]
        require(len(selected)==6 and len({r["integer_matrix_sha256"] for r in selected})==1,
                "Raw probability grid differs among source editions or Python versions for "+selection)
    require(direct["status"]=="PASS" and len(checks)==18 and sum(r["genotype_triplets"] for r in checks)==461088 and
            all(r["samples"]==3202 and r["genes"]==8 and r["max_abs_A_dosage_error"] <= 1/65535+1e-12 and
                r["identical_ids_alleles_positions_ploidy_order_bit_depth"] for r in checks), "Measured study controls differ")
    fixture=report("STUDY-FIXTURE.json")
    require(fixture["status"] == "PASS" and fixture["all_expected_scores_and_ids_match_concatenated_inputs"] and
            fixture["input_chunks_rows"] == [500,500] and fixture["fixture_shape"] == [1000,269,6] and fixture["regenie_step2_ref_first"] and
            not fixture["burden_zarr_or_npy_arrays_in_paper_archive"] and fixture["bgen_environment_pin"]=="1.6.3" and
            fixture["study_reported_bgen"]=="1.6.1" and len(fixture["rectangular_outputs"])==7, "Release fixture coverage differs")
    source=report("STUDY-INPUTS.json")
    supplement=report("STUDY-SUPPLEMENT.json")
    require(source["samples"]==3202 and source["genes"]==8 and source["no_uk_biobank_data"] and
            supplement["count_selected_rows"]==53 and supplement["all_reported_significant_pairs"]==1153, "Study source scope changed")
    ref=report("STUDY-REFERENCES.json")
    originals=report("ORIGINAL-REFERENCES.json")["objects"]
    require(ref["complete_generation_and_all_members_reread"] and len(originals)==9 and
            all(x["complete_generation_readback"] for x in originals),"Public reference restoration changed")
    prior_zarr=report("ZARR-DOWNSTREAM.json")
    zarr=report("ZARR-DOWNSTREAM-FINAL.json")
    require(prior_zarr["downstream"]==zarr["downstream"] and prior_zarr["jar_sha256"]==build["previous_package"]["jar_sha256"], "Prior/final downstream regression differs")
    require(zarr["status"]=="PASS" and zarr["jar_sha256"]==jar and len(zarr["packaged_source_controls"])==4 and
            zarr["source_binary_and_sample_bytes_matched"] and zarr["bgi_variant_tables_matched"] and
            zarr["invalid_source_exit"]==zarr["invalid_repeat_exit"]==2 and
            (zarr["implicit_minINFO_results"],zarr["explicit_zero_minINFO_results"])==(8,0), "Packaged source workflow differs")
    for route in ("source","native"):
        result=zarr["downstream"][route]
        require(result["max_complement_error"]==0 and len(result["plink_by_allele"])==2 and
                all(x["integer_grid_exact"] and x["dosages"]==25616 and x["sample_order_exact"] for x in result["plink_by_allele"]) and
                result["regenie"]["total_effect_estimates"]==16 and result["regenie"]["max_beta_sum_after_allele_flip"]==0,
                "Allele dosage or downstream regression differs")
    for name in ("NATIVE.md","ORIGINAL.md","ZARR.md","PAPERS.md"):
        report(name)
    baseline = report("STUDY-PACKAGE.json")
    study_final = report("STUDY-FINAL-PACKAGE.json")
    for packet,digest in ((baseline,"6eff870e4f19b374b69cdbc9b2455c2256b41fee5369ab9508a1bf9f2bfb1ea7"),(study_final,jar)):
        cases=list(packet["checks"].values())
        require(packet["status"]=="PASS" and packet["package_sha256"]==digest and len(cases)==15 and sum(x["genotype_triplets"] for x in cases)==384240 and
                all(x["encoded_integer_matrix_identical"] and x["identical_ids_alleles_positions_ploidy_order_bit_depth"] and x["sample_sidecar_byte_identical"] for x in cases), "Packaged study results differ")
    for suffix,digest in (("","6eff870e4f19b374b69cdbc9b2455c2256b41fee5369ab9508a1bf9f2bfb1ea7"),("-FINAL",jar)):
        layout=report("NATIVE-LAYOUT"+suffix+".json")
        repeat=report("NATIVE-REPEATS"+suffix+".json")
        require(layout["jar_sha256"]==repeat["jar_sha256"]==digest and layout["status"]==repeat["status"]=="PASS" and
                layout["profiles"]==96 and {(x["bits"],x["compression"]) for x in layout["cases"]} ==
                {(n,c) for n in range(1,33) for c in ("none","zlib","zstd")} and layout["sample_genotypes"]==14208 and
                sum(x["missing"] for x in layout["cases"])==960 and sum(x["genotype_triplets"] for x in repeat["cases"].values())==76848 and
                all(x["exact_float32_grid"] and x["matching_original_float64_cells"]==25616 for x in repeat["cases"].values()), "Native binary grid or repeated scores differ")
    for name in ("ORIGINAL-WINDOWS.json","ORIGINAL-LINUX.json"):
        original=report(name)
        require(original["status"]=="PASS" and original["jar_sha256"]==jar and set(original["releases"])=={"1.6.1","1.6.3","1.11.0"}, "Original platform coverage differs")
        for version,edition in original["releases"].items():
            oxford=edition["external_oxford_sample_and_variant_range"]
            require(oxford["id_1"]==oxford["exported_ids"]==["family1","family2"] and oxford["id_2"]==["person1","person2"] and
                    edition["study"]["direct_bgen_byte_equal"] and all(x["direct_bgen_byte_equal"] for x in edition["general"].values()), "Oxford sample identity or original writer changed for "+version)
        if name=="ORIGINAL-LINUX.json":
            require(original["measured_genotypes"]["variant_sample_rows"]==64384 and original["measured_genotypes"]["genotype_state_counts"]==[27135,25202,12047] and original["released_synthetic_example"]["variant_sample_rows"]==100000, "Observed genotypes or released example differ")
    return dict(evidence_commit=PACKAGE, evidence_sha256={"BUILD.json":sha(b)}, package_sha256=jar,
                study_evidence=dict(evidence_commit=study,evidence_sha256=hashes), public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM),roles

def transition(study):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Incorrect predecessor counts")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scope,roles=evidence(study)
    item, = [x for x in tools if x["id"]==TOOL]
    provider, = [x for x in registry if x["id"]==TOOL]
    observed={r["paper"]:r for r in roles["rows"] if r["source_disposition"]=="named_operation"}
    require(set(item["papers"])==set(observed) and set(observed)==set(NOTES) and item["implementation_status"]==
            provider["current_coverage"]=="missing","Predecessor bgen census changed")
    methods={}
    notes={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in observed:
            continue
        use, = [x for x in paper["tools"] if x["tool_id"]==TOOL]
        review, = [x for x in ledger["reviews"] if x["pmcid"]==paper["pmcid"] and x["tool_id"]==TOOL]
        row=observed[pid]
        require(row["catalog_evidence_sha256"]==review["evidence_paragraph_sha256"]==use["evidence_paragraph_sha256"],
                "Primary source mismatch for "+pid)
        note = NOTES[pid]
        notes[pid] = note
        for target in (use, review):
            target.update(implementation_scope_note=note)
            target["source_role_qualification"].update(method_review=ROLES, source_method=row["role"])
        methods[pid]={"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,study_validation_note=QUALIFIED,current_documentation="docs/"+GUIDE,public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,public_CLI_available=True,
                project_adapter_available=True,global_CLI_dispatch_available=True,source_role_qualification=ROLES,
                source_roles_reviewed=1,paper_role_coverage=notes,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,bgen_python_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction=reconcile_named_coverage(tools,registry)
    require(not any(correction["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Final census changed")
    original_papers=json.loads(before[META[0]])
    original_tools=json.loads(before[META[1]])
    original_reviews=json.loads(before[META[7]])["reviews"]
    original_registry=json.loads(before[previous.REGISTRY])
    for rows,old,key in [(tools,original_tools,"id"),(registry,original_registry,"id"),(ledger["reviews"],original_reviews,"tool_id")]:
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],"Unrelated tool or observation changed")
    def strip_bgen(rows):
        return [dict(r,tools=[u for u in r["tools"] if u["tool_id"]!=TOOL]) for r in rows]
    require(strip_bgen(papers)==strip_bgen(original_papers),"Unrelated paper content changed")
    require(next(r for r in papers if r["paper_id"]=="P181")==next(r for r in original_papers if r["paper_id"]=="P181"),
            "P181 must remain intact")
    excluded = [r["paper"] for r in roles["rows"] if r["source_disposition"] != "named_operation"]
    require(excluded == ["P106","P136","P191"], "Unverified format-only paper in BGEN census")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=sorted(observed),
                 new_observations=0, direct_uses=1, format_only_uncredited=excluded,
                 paper_notes=notes, implementation_scope=DETAIL, required_actions=ACTION, covered_families=[TOOL],
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    headline="250 papers · 600 named tools · 407 validated families (157 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 172 missing labels"
    notice=("Python bgen for genotype probabilities and DeepRVAT pseudovariants",headline,DETAIL+" "+QUALIFIED,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after



if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default=STUDY)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plan", action="store_true", help="Verify immutable evidence and calculate the entire catalog transition in memory")
    modes.add_argument("--apply", action="store_true", help="Write the reviewed metadata, ledger, inventory, views and checksums")
    arguments = parser.parse_args()
    before, after = transition(arguments.study)
    if not arguments.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, arguments.apply)
    print(json.dumps(totals(), sort_keys=True))
