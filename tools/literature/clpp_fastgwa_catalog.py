"""Register the P181 posterior statistic and the existing GCTA binary fastGWA family alias."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import alphafold_variant_studies_catalog as previous
from catalog_count_invariants import validate
from fastgwa_alias_evidence import evidence as fastgwa_evidence
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "8b82caefb4dac9cb92a39c621efeb6643d7302c8"
REGISTRY = "docs/literature/gwas-study-roles/REGISTRY.json"
SOURCE = "docs/literature/gwas-study-roles/SOURCE-ROLES.json"
P181 = "docs/literature/credible-set-clpp/P181-RESULTS.json"
JAVA = "docs/literature/credible-set-clpp/JAVA-QUALIFICATION.json"
FASTGWA = "docs/literature/fastgwa/QUALIFICATION.json"
GCTA = "src/main/java/org/jlinalg/cli/GctaWorkflowCli.java"
COMPONENT = "src/main/java/org/jlinalg/coloc/CredibleSetClpp.java"
SCOPE = {
    "P181": "The native coloc-clpp command computes the reported sum of allele-matched SuSiE posterior products. Eighteen single-variant study pairs agreed within FinnGen display precision. Original per-variant GTEx inputs for the other pairs remain unavailable.",
    "P183": "The investigators used the multi-causal eCAVIAR software for RNA eQTL sensitivity analyses. The upstream eCAVIAR fit remains outstanding.",
    "P140": "MoBa used binary fastGWA-GLMM. The existing GCTA 1.94.1 FASTGWA_BINARY operation is qualified. The reported GCTA 1.91.7beta release predates fastGWA and fastGWA-GLMM; the exact study executable is unresolved.",
}


def totals():
    prior = previous.totals()
    return dict(prior, missing_labels=prior["missing_labels"] - 1)


def check_native():
    q = read(ROOT / JAVA)
    study = read(ROOT / P181)
    raw = (ROOT / P181).read_bytes().replace(b"\r\n", b"\n")
    require(hashlib.sha256(raw).hexdigest() == q["scientific_results_sha256"] and study["jar_sha256"] == q["jar_sha256"],
            "The numerical and package evidence differ")
    require(len(q["passed_tests"]) == 4 and study["whole_table_S3"]["gene_trait_pairs"] == 13489 and
            sum(len(v["qualified_rows"]) for v in study["study_comparisons"].values()) == 18 and
            study["original_source_controls"]["I9_ABAORTANEUR"]["members"] == 7, "P181 qualification differs")


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Preceding inventory differs")
    check_native()
    require(read(ROOT / FASTGWA) == fastgwa_evidence(), "Original fastGWA results differ")
    byid = {t["id"]:t for t in tools}
    definitions = {t["id"]:t for t in registry}
    ids = ("ecaviar", "fastgwa")
    roles = read(ROOT / SOURCE)
    subset = dict(checked_papers=roles["checked_papers"], roles={k:roles["roles"][k] for k in ids})
    verify_roles(papers, cache, subset, {k:re.compile(definitions[k]["pattern"], re.I) for k in ids})
    require(byid["gcta"]["implementation_status"] == "upstream-adapter-validated" and
            byid["cojo"]["family_alias_of"] == "gcta" and all(byid[k]["implementation_status"] == "missing" for k in ids),
            "Existing family credit changed")
    scope = "P181’s native coloc-clpp operation evaluates supplied xQTL and FinnGen credible-set probabilities. P183’s multi-causal eCAVIAR software remains pending."
    eco = byid["ecaviar"]
    definitions["ecaviar"].update(coverage_note=scope)
    eco.update(coverage_note=scope, implementation_scope=scope, native_component_command="coloc-clpp",
               native_component_source=COMPONENT, native_component_documentation="docs/credible-set-clpp.md",
               native_component_qualification=JAVA, native_component_papers=["P181"], native_component_family_credit=0,
               pending_original_software_papers=["P183"])
    definition = definitions["fastgwa"]
    alias_scope = "Binary fastGWA-GLMM through GCTA 1.94.1 gcta-tools / FASTGWA_BINARY. Direct and loaded association tests agreed for 4,096 variants per platform. P140’s exact historical executable is unresolved."
    definition.update(current_coverage="validated-family-alias", existing_source=GCTA, coverage_note=alias_scope)
    fg = byid["fastgwa"]
    fg.update(definition, implementation_status="validated-family-alias", implementation_source=GCTA,
              implementation_scope=alias_scope, implementation_family_id="gcta", family_alias_of="gcta",
              current_documentation="docs/vignettes/gcta-tools.md", workflow_qualification=FASTGWA,
              public_CLI_available=True, global_CLI_dispatch_available=True, qualified_component_entrypoints=["gcta-tools FASTGWA_BINARY"],
              new_scoped_integration_credit=0, upstream_family_credit_added=0, native_family_credit_added=0,
              validation_note="Previously admitted GCTA operation. P140’s reported historical executable remains unresolved.")
    byid["gcta"]["validated_family_aliases"] = sorted(t["id"] for t in tools if t.get("family_alias_of") == "gcta")
    lookup = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    groups = []
    for tid in ids:
        rendered = {}
        for p in papers:
            pid = p["paper_id"]
            if pid not in subset["roles"][tid]:
                continue
            role = subset["roles"][tid][pid]
            use = next(i for i in p["tools"] if i["tool_id"] == tid)
            prior = lookup[p["pmcid"],tid]
            anchor = next(a for a in role["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
            require(prior["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Reviewed evidence changed")
            for row in (use, prior):
                row["implementation_scope_note"] = SCOPE[pid]
                if pid == "P181":
                    row["native_component_command"] = "coloc-clpp"
                    row["additional_study_evidence"] = P181
                elif pid == "P140":
                    row["additional_study_evidence"] = FASTGWA
            rendered[pid] = dict(role, primary=anchor, scope=SCOPE[pid])
        require(set(rendered) == set(byid[tid]["papers"]), "Census changed")
        groups.append((byid[tid], rendered))
    counts = Counter(t["implementation_status"] for t in tools)
    expected = totals()
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(counts),
                   p181_posterior_statistic_qualification=JAVA, fastgwa_existing_family_qualification=FASTGWA)
    summary["integration_family_counts"]["validated_alias_labels_excluded_from_extra_credit"] = counts["validated-family-alias"]
    require(validate(papers,tools,summary,ledger,registry) == expected, "Component or alias changed a family count")
    after = {n:encode(v) for n,v in zip([*keys,REGISTRY],(papers,tools,summary,ledger,registry))}
    notice = ("Credible-set colocalization and binary mixed-model association",
              f"250 papers · {expected['scoped_families']} validated tool families ({expected['native']} native, "
              f"{expected['upstream']} upstream) · {expected['reviewed_uses']:,} reviewed observations · "
              f"{expected['pending_uses']} pending observations · {expected['missing_labels']} missing labels",
              "P181's native CLPP statistic is qualified. Binary fastGWA is a searchable alias of the validated GCTA family.",
              "P183 requires the original eCAVIAR model. P140 cites a GCTA edition released before fastGWA-GLMM.",
              "credible-set-clpp.md", "clpp-fastgwa-notice", "alphafold-variants-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
