"""Publish the two PLSRegression paper comparisons from immutable scientific evidence."""
import argparse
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
from sklearn_p003_catalog import DIR, NUMERICAL, ROLE_EVIDENCE, ROLE_GUIDE

BASE = "1dbdefbd4f77385bd71cc589922d9c967c439fd3"
SCOPE = "docs/literature/sklearn-pls/CATALOG-SCOPE.json"
REGISTRY = "docs/literature/sklearn-pls/REGISTRY.json"
GUIDE = "literature/scikit-learn/PLS.md"
PROOF = "PLS-QUALIFICATION.json"
COMMAND = "sklearn pls"
STUDIES = {
    "P014": {
        "doi":"10.1038/s41586-025-09843-w", "pmcid":"PMC12851940",
        "xml":"3113c865c0d28488d22c790f0a412262f0f14d1492d46e5c9a5bbf898eb64b76",
        "primary":76, "estimator":[76,81],
        "paragraphs":{
            76:"1ceaacbd1d860eab6f799b005cb828a4aaddc1eba4cc55bc7fe1ba0865027b03",
            78:"5d136346096147c1f707e2f68d02680194f1925d440e89d727b890ebf538025c",
            81:"28c3e8bb2ed920ec85042878bc163711a7fd390770034120807442671d198811"}},
    "P024": {
        "doi":"10.1038/s41586-025-09573-z", "pmcid":"PMC13600946",
        "xml":"95f294a27bf20b44f42ea8b780e347b1cd16849df0e48ee9745ac43600cd7c07",
        "primary":106, "estimator":[106],
        "paragraphs":{106:"2f092fb92f3c37b08fb088c1408649a02f1f396351971f1b20063ce325846c4d"}}}
OPERATION = ("Java and version-checked scikit-learn 1.3.0, 1.3.2 and 1.7.1 fit dense partial least "
             "squares regression for one or more numeric responses. The command returns scores, loadings, "
             "weights, rotations, variable importance in projection, release-specific coefficients and predictions.")
ACTIONS = ("For PLS-DA, record the numeric coding of each class. Use training observations to fit the scaling "
           "and components before evaluating held-out observations. In 1.3.0 and 1.3.2 the coefficients act on "
           "standardized predictors when scaling is enabled. In 1.7.1 the coefficients act on centered predictors. "
           "Inspect iteration-limit warnings and undefined VIPs for constant responses. For SKIP3 restore the named "
           "matrix or select an interpreter containing the requested scikit-learn release. For FAIL2 correct the "
           "reported sample, feature or component setting and rerun in a fresh output directory.")


def qualification(commit):
    require(re.fullmatch(r"[a-f0-9]{40}", commit), "Supply the immutable PLS science commit")
    document = raw_git(commit, DIR + PROOF)
    proof = json.loads(document)
    notes = proof.get("study_notes", {})
    require(proof.get("status") == "PASS" and re.fullmatch(r"[a-f0-9]{64}", proof.get("jar_sha256", ""))
            and isinstance(proof.get("headline"), str) and proof["headline"].strip()
            and set(notes) == set(STUDIES) and all(isinstance(v,str) and v.strip() for v in notes.values()),
            "Missing P014 or P024 PLS qualification")
    evidence = proof.get("evidence_sha256")
    require(isinstance(evidence,dict) and evidence, "Missing the PLS evidence inventory")
    for name, expected in evidence.items():
        require(name != PROOF and re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name)
                and re.fullmatch(r"[a-f0-9]{64}", expected), "Invalid PLS evidence member")
        payload = raw_git(commit, DIR + name)
        require(hashlib.sha256(payload).hexdigest() == expected, "Changed PLS evidence " + name)
        if name.endswith(".json"):
            row = json.loads(payload)
            if isinstance(row,dict) and "jar_sha256" in row:
                require(row["jar_sha256"] == proof["jar_sha256"], "Mismatched PLS JAR in " + name)
    return dict(proof, science_commit=commit, qualification_sha256=hashlib.sha256(document).hexdigest())


def paper_roles(base, papers, ledger, proof):
    entries = {r["pmcid"]:r for r in ledger["reviews"] if r["tool_id"] == "scikit-learn"}
    anchors = {r["paper_id"]:r for r in json.loads(raw_git(base, ROLE_EVIDENCE))["papers"]}
    views = {}
    for p in papers:
        pid = p["paper_id"]
        uses = [u for u in p["tools"] if u["tool_id"] == "scikit-learn"]
        if not uses:
            continue
        use, = uses
        review = entries[p["pmcid"]]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"]
                and use["use_summary"] == review["use_summary"], "Review disagreement at " + pid)
        views[pid] = dict(use_summary=use["use_summary"], primary=dict(section=use["evidence_section"]))
        if pid not in STUDIES:
            continue
        spec, anchor = STUDIES[pid], anchors[pid]
        require(p["doi"] == anchor["doi"] == spec["doi"] and p["pmcid"] == anchor["pmcid"] == spec["pmcid"]
                and p["xml_sha256"] == anchor["xml_sha256"] == spec["xml"]
                and {a["paragraph_index"]:a["paragraph_sha256"] for a in anchor["evidence"]} == spec["paragraphs"]
                and use["evidence_paragraph_index"] == spec["primary"]
                and use["evidence_paragraph_sha256"] == spec["paragraphs"][spec["primary"]],
                "PLS source attribution changed for " + pid)
        for row in (use,review):
            row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
            row["implementation_scope_note"] = proof["study_notes"][pid]
            row["superseded_estimator_qualification"] = row["estimator_qualification"]
            row["estimator_qualification"] = dict(record=SCOPE, status="tested-PLSRegression-operation",
                                                  tested_operation=COMMAND, method_paragraphs=spec["estimator"])
    return views


def refresh_handover(body, registry, proof):
    parts = body.decode().split("\n\n")
    parts[1] = replace_once(parts[1], registry.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))
    priority, = (i for i,b in enumerate(parts) if b.startswith("**Next implementation priority.**"))
    require("PLSRegression" in parts[priority] and "P024" in parts[priority], "Unexpected preceding priority")
    parts[priority] = ("**Next implementation priority.** Implement Spyrrow's cell-neighborhood communication "
                       "analysis from P167, the human diffuse large B-cell lymphoma study. The authors used "
                       "commu.cn.call in Spyrrow 0.1 to score interactions between neighboring cells. Their "
                       "4,028-pair human ligand–receptor reference combines CellChat, CellPhoneDB and iTALK. "
                       "Verify the pair sources and the resulting scores against the public study data. "
                       "[Paper](https://doi.org/10.1038/s41588-025-02353-5) · "
                       "[Study code](https://doi.org/10.5281/zenodo.15675991) · "
                       "[Public data](https://zenodo.org/records/18883133)")
    remaining, = (i for i,b in enumerate(parts) if b.startswith("**Remaining numerical software.**"))
    parts[remaining] = replace_once(parts[remaining], "24 scikit-learn", "22 scikit-learn")
    parts.insert(2, proof["headline"] + " [PLS commands, study comparisons and limitations](scikit-learn/PLS.md)")
    return "\n\n".join(parts).encode()


def transition(base, proof):
    before,papers,tools,summary,ledger,providers,registry,counts,old_notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(registry == "docs/literature/sklearn-p003/REGISTRY.json" and old_notice == "sklearn-p003-notice",
            "Unexpected preceding catalog")
    expected = dict(papers=250,named_labels=608,reviewed_uses=3138,pending_uses=0,
                    scoped_families=449,native=189,upstream=260,missing_labels=136)
    require(all(counts[k] == v for k,v in expected.items()), "Unexpected preceding catalog counts")
    extension = summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 620 and extension["combined_documented_observations"] == 3152,
            "Unexpected combined corpus")
    tool, = (r for r in tools if r["id"] == "scikit-learn")
    provider, = (r for r in providers if r["id"] == "scikit-learn")
    spyrrow, = (r for r in tools if r["id"] == "spyrrow")
    require(spyrrow["implementation_status"] == "missing" and spyrrow["papers"] == ["P167"],
            "Next priority differs from the current catalog")
    views = paper_roles(base, papers, ledger, proof)
    require({k:v["use_summary"] for k,v in views.items()} == tool["paper_role_coverage"]
            and tool["paper_count"] == 26 and tool["paper_roles_with_tested_operation"] == ["P003","P234"]
            and tool["implementation_status"] == provider["current_coverage"] == "native-subset-validated",
            "Unexpected existing scikit-learn paper roles or family credit")
    prior = dict(tool["qualification_by_command"])
    require(prior == {"sklearn pca":DIR+"CATALOG-SCOPE.json","sklearn tsne":"docs/literature/sklearn-p003/CATALOG-SCOPE.json"},
            "Preceding scikit-learn command coverage changed")
    for row in (tool,provider):
        previous = row["coverage_note"]
        row.setdefault("superseded_coverage_notes",[]).append(previous)
        row["coverage_note"] = previous + " " + OPERATION
    for field, value in [("native_commands",COMMAND),("public_commands",COMMAND),("upstream_commands",COMMAND+" --python EXE")]:
        require(value not in tool[field], "PLS is already registered in " + field)
        tool[field].append(value)
    tool["documentation_by_command"][COMMAND] = "docs/" + GUIDE
    tool["qualification_by_command"][COMMAND] = SCOPE
    tested = sorted(tool["paper_roles_with_tested_operation"] + list(STUDIES))
    tool.update(current_documentation="docs/"+GUIDE, current_qualification=SCOPE,
                implementation_scope=tool["coverage_note"], validation_note=tool["validation_note"]+" "+ACTIONS,
                study_validation_note=tool["study_validation_note"]+" "+" ".join(proof["study_notes"][p] for p in STUDIES),
                paper_roles_with_tested_operation=tested, unvalidated_paper_package_roles=sorted(views.keys()-set(tested)))
    summary.update(current_effective_registry=REGISTRY, sklearn_pls_scope=SCOPE)
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == counts, "Changed counts or family credits")
    record = dict(status="verified",previous_catalog=base,prior_counts=counts,counts=counts,
                  previous_qualifications_by_command=prior,evidence=proof,qualified_scope=OPERATION,
                  required_actions=ACTIONS,applied_papers=list(STUDIES),applied_labels=["scikit-learn"],
                  source_roles_preserved={"scikit-learn":len(views)},new_article_observations=0,
                  new_scoped_integration_credit=0,new_native_family_credit=0,new_upstream_family_credit=0)
    after = {name:encode(value) for name,value in zip([*META[:3],META[7],REGISTRY,SCOPE],
                                                      [papers,tools,summary,ledger,providers,record])}
    after[HANDOVER] = refresh_handover(before[HANDOVER], registry, proof)
    before[NUMERICAL] = raw_git(base,NUMERICAL)
    after[NUMERICAL] = replace_once(before[NUMERICAL].decode(),
        "Seven further NumPy attributions, 12 SciPy attributions and 24 scikit-learn attributions",
        "P014 and P024 now have paper-specific PLSRegression comparisons. [PLS results](../scikit-learn/PLS.md) "
        "Seven further NumPy attributions, 12 SciPy attributions and 22 scikit-learn attributions").encode()
    before[ROLE_GUIDE] = raw_git(base,ROLE_GUIDE)
    header = "| Paper | Role | Reported scikit-learn |"
    after[ROLE_GUIDE] = replace_once(before[ROLE_GUIDE].decode(),header,
        proof["headline"]+" [PLS results](../scikit-learn/PLS.md)\n\n"+header).encode()
    census = ("250 papers · 620 distinct names · 449 validated families "
              "(189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels")
    notice = ("Partial least squares regression",census,proof["headline"],ACTIONS,GUIDE,"sklearn-pls-notice",old_notice)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    selector = "(p.paper_id==='P003'&&['scikit-learn','tsne'].includes(t.tool_id))?'<p>'+esc(t.implementation_scope_note)"
    replacement = selector.replace(")?'",")||(t.tool_id==='scikit-learn'&&['P014','P024'].includes(p.paper_id))?'")
    after[META[8]] = replace_once(after[META[8]].decode(),selector,replacement).encode()
    update_checksums(before,after)
    return before,after,record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",default=BASE)
    parser.add_argument("--study",required=True,help="Immutable P014 and P024 science commit")
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("plan","apply","check"):
        mode.add_argument("--"+name,action="store_true")
    args = parser.parse_args()
    before,after,record = transition(args.base,qualification(args.study))
    if args.apply:
        (ROOT / REGISTRY).parent.mkdir(exist_ok=True)
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(dict(counts=record["counts"],files=sorted(after))))
