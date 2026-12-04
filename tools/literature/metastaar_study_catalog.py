"""Replay the two MetaSTAAR benchmark reviews and software comparisons."""
import argparse
from collections import Counter
import json
import gzip
import hashlib
import xml.etree.ElementTree as ET
from pathlib import Path
import re
import subprocess

import polyfun_study_catalog as prior
from collect_omics_review import paragraphs
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "9c32f978c3da09a987f1c67e53f224fc0ce159ba"
DIR = "docs/literature/metastaar-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
GUIDE = "metastaar.md"
ENTRY = "src/main/java/org/jlinalg/cli/MetaStaarCli.java"
SCOPE = "MetaSTAAR 0.9.6.3 cohort null models, score statistics, sparse trait-weighted LD and annotation-weighted rare-variant meta-analysis."
ACTION = "Check identical allele coding, the case count, genotype QC, and the cohort and pooled MAF cutoffs. Published timing ratios disagree between the TTN source table and the article text."


def totals():
    return dict(prior.totals(), reviewed_uses=2604, pending_uses=190, scoped_families=254, upstream=205, missing_labels=199)


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE + ":" + n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Previous tool counts differ")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"metastaar":re.compile(r"\bmetastaar\b",re.I)})
    contexts = source["roles"]["metastaar"]
    require(contexts["P204"]["execution_use"] is False and contexts["P204"]["role"] == "Background citation",
            "COAST-SS background context differs")
    roles = {pid: r for pid, r in contexts.items() if r.get("execution_use",True)}
    q = read(ROOT/QUAL)
    runtime = q["runtime"]
    require(runtime["software"]["packages"]["MetaSTAAR"] == "0.9.6.3" and
            runtime["original_covariance_blocks"] == 21 and runtime["original_worker_scores"] == 1425 and
            runtime["max_independent_variance_difference"] < 1e-8, "Original cohort scores or covariances differ")
    require(sum(v["p_values"] for v in runtime["meta_analyses"].values()) == 162 and
            all(v["max_p_difference"] < 1e-10 for v in runtime["meta_analyses"].values()) and
            all(v > 0 for v in runtime["related_variance_components"]), "Gene set or relatedness comparison differs")
    genes = q["study_gene_checks"]
    require([genes[n]["pooled_rare_variants"] for n in ("TTN","MSH6")] == [2203,104] and
            all(genes[n]["max_p_difference"] < 1e-7 for n in ("TTN","MSH6")) and
            genes["GNAS"]["weighted_ld_cells"] == 4900, "Public gene comparison differs")
    require(q["controls"]["pass_covariance_rows"] == 7 and q["controls"]["all_covariance_rows"] == 8 and
            q["controls"]["strict_missing"] == q["controls"]["conflicting_reference"] == 2 and
            q["controls"]["missing_runtime_library"] == 3, "Failure or filter control differs")
    require(q["paper_benchmarks"]["identical_extended_data_3_and_7"] and
            roles["P127"]["benchmark_table"]["rows"][-1] == [200000,28.06,75.16,7.17,30.63,2.16,4.93],
            "Reported timing provenance differs")
    xml = ET.fromstring(gzip.decompress((cache / "PMC12695653.xml.gz").read_bytes()))
    table = next(t for t in xml.iter("table-wrap") if t.findtext("label") == "Table 1")
    rows = [[float("".join(td.itertext()).replace(",","")) for td in tr.findall("td")]
            for tr in table.findall(".//tbody/tr")]
    require(rows == roles["P127"]["benchmark_table"]["rows"], "REMETA Table 1 differs from the frozen paper")
    expected_ratios = [2.3184848484848484, 1.1539037166375654, 9.417848775292866]
    timing = q["paper_benchmarks"]["fig4_measured_times"][-1]
    require(timing["samples"] == 179176 and [timing["stages"][k]["ratio"] for k in ("scores","weighted_ld","meta")] == expected_ratios,
            "Meta-SAIGE deposited timing ratios differ")
    for extra in source["additional_named_tools_outside_existing_inventory"]:
        raw = gzip.decompress((cache / (extra["pmcid"]+".xml.gz")).read_bytes())
        root = ET.fromstring(raw)
        anchor = next(a for a in paragraphs(root) if a["paragraph_index"] == extra["paragraph_index"])
        require(hashlib.sha256(anchor["text"].encode()).hexdigest() == extra["paragraph_sha256"]
                and re.search(r"\bseqminer\b",anchor["match_text"],re.I), "Adjacent seqminer attribution differs")
        ref = next(r for r in root.iter("ref") if (r.findtext("label") or "").strip(" .") == str(extra["reference_number"]))
        require(extra["software_citation_doi"] in "".join(ref.itertext()), "Adjacent tool reference differs")
    provider = next(t for t in registry if t["id"] == "metastaar")
    tool = next(t for t in tools if t["id"] == "metastaar")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing" and roles.keys() == set(tool["papers"]),
            "Previous MetaSTAAR coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=SCOPE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/"+GUIDE,current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=len(roles),validation_note="Original cohort scores, weighted LD and set tests. Independent TTN, MSH6 and chromosome 20 calculations and both published benchmark series.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0)
    rendered=review_uses(papers,ledger,"metastaar",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,metastaar_study_qualification=QUAL,
                   implementation_status_counts=dict(statuses),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=254,native=49,upstream=205,including_existing_adapters=254+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == totals(),"Published tool counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("MetaSTAAR rare-variant meta-analysis",
            "250 papers · 254 validated tool families (49 native, 205 upstream) · 2,604 reviewed observations · 190 pending observations · 199 missing labels",
            SCOPE,ACTION,GUIDE,"metastaar-study-notice","polyfun-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
