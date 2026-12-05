"""Admit the two original Arriba caller releases once both cited studies have been compared."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import multiqc_deeprvat_rctd_catalog as previous
from arriba.qualify_studies import qualification
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "c0625c632b833ff01b592922ca700e1673e18571"
DIR = "docs/literature/arriba/"
REGISTRY, SOURCE, QUAL = (DIR + name + ".json" for name in ("REGISTRY", "SOURCE-ROLES", "QUALIFICATION"))
ENTRY = "src/main/java/org/jlinalg/cli/ArribaCli.java"
GUIDE = "docs/arriba-cli.md"
SCOPE = ("Original Arriba 1.2.0 with separate chimeric STAR records and 2.3.0 with chimeric BAM input, "
         "including both passing and discarded fusion predictions. A separate native 2.3.0-compatible operation "
         "exports passing calls to paired-breakend VCF.")


def totals():
    prior = previous.totals()
    return dict(prior, scoped_families=prior["scoped_families"] + 1, upstream=prior["upstream"] + 1,
                missing_labels=prior["missing_labels"] - 1)


def scopes(q):
    aml = q["P082"]
    lines = q["P089"]["results"]
    return {"P082": f"Arriba 1.2.0 and the packaged caller agreed on all reports from {aml['completed_pairs']:,} CK397 "
                    "read pairs. A passing RNA junction matches both published coordinates and the two printed "
                    "sequence arms in Supplementary Fig. 3c. STAR split 11 distinct templates across two equivalent "
                    "placements. The historical annotation release and complete caller settings were unreported.",
            "P089": f"Arriba 2.3.0 and the packaged caller agreed on all passing and discarded reports from "
                    f"{lines['SUDHL6']['completed_pairs']:,} SUDHL6 and {lines['RCK8']['completed_pairs']:,} RCK8 read pairs. "
                    "Three SUDHL6 calls match the PVT1 and ZCCHC7 exon edges. A CD274 3′ UTR junction in RCK8 lies "
                    "32,369 bases downstream of ZCCHC7 in the opposite orientation. The published panel supplies "
                    "transcript features without exact coordinates; primary-tumour reads require controlled access."}


def transition(cache):
    q = qualification()
    require(read(ROOT / QUAL) == q, "The summary must match the two original study comparisons")
    paths = [*META, SUMS, previous.REGISTRY]
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT) for p in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous catalog differs")
    definition = next(t for t in registry if t["id"] == "arriba")
    tool = next(t for t in tools if t["id"] == "arriba")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing", "Arriba already has a family credit")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source, {"arriba": re.compile(definition["pattern"], re.I)})
    roles = source["roles"]["arriba"]
    require(set(roles) == set(tool["papers"]) == {"P082", "P089"}, "Arriba paper membership changed")
    study_scopes = scopes(q)
    rendered = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        use = next(u for u in p["tools"] if u["tool_id"] == "arriba")
        review = next(u for u in ledger["reviews"] if u["tool_id"] == "arriba" and u["pmcid"] == p["pmcid"])
        anchor = next(a for a in role["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(review["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Existing paper citation changed")
        for row in (use, review):
            row.update(implementation_scope_note=study_scopes[pid], additional_study_evidence=QUAL)
        rendered[pid] = dict(role, primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, source_role_qualification=SOURCE, source_roles_reviewed=len(roles),
                current_qualification=QUAL, current_documentation=GUIDE, public_CLI_available=True,
                global_CLI_dispatch_available=True, new_native_family_credit=0, new_upstream_family_credit=1,
                new_scoped_integration_credit=1, ancillary_native_source="src/main/java/org/jlinalg/cli/ArribaVcfCli.java")
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, arriba_study_qualification=QUAL,
                   implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                              upstream=expected["upstream"], including_existing_adapters=
                                              expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Arriba catalog counts differ")
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Fusion calling in human leukemia and lymphoma",
              f"{expected['papers']} papers · {expected['scoped_families']} validated tool families "
              f"({expected['native']} native, {expected['upstream']} upstream) · "
              f"{expected['reviewed_uses']:,} reviewed observations · {expected['pending_uses']} pending observations · "
              f"{expected['missing_labels']} missing labels",
              SCOPE, "Match the genome build and the STAR chimeric format to the caller version. "
              "Inspect passing and discarded predictions before interpreting a reported fusion.",
              "arriba-cli.md", "arriba-studies-notice", "multiqc-deeprvat-rctd-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--apply", action="store_true")
    args = p.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
