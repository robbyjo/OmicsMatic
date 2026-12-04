"""Rebuild the catalog publication for trajectory-dependent expression in two developmental studies."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import sesame_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "6bfc4eca33713b5978de5d70f14173b7bff88d71"
DIR = "docs/literature/tradeseq-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
GUIDE = "tradeseq.md"
ENTRY = "src/main/java/org/jlinalg/cli/TradeSeqCli.java"
SCOPE = "Original tradeSeq 1.16.0 and 1.0.1 trajectory and receiver-signal association tests, original smoothers, and native Java filtering using the developmental atlas notebooks."
ACTION = "Supply gene-filtered counts and matching lineage weights or receiver scores. Check unavailable statistics and convergence. The released epididymis table yields 338 genes where the saved notebook reports 485."


def totals():
    return dict(prior.totals(), reviewed_uses=2600, pending_uses=194, scoped_families=252, upstream=203, missing_labels=201)


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE + ":" + n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Previous tool counts differ")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"tradeseq":re.compile(r"\btradeseq\b",re.I)})
    roles = source["roles"]["tradeseq"]
    q = read(ROOT/QUAL)
    require(set(q["model_comparisons"])=={"trajectory","axis","receiver"} and
            all(v["statistic_max_scaled_difference"]<1e-8 for v in q["model_comparisons"].values()),
            "Independent model comparisons missing")
    require(q["model_comparisons"]["axis"]["curve_values"]==3600 and
            q["model_comparisons"]["receiver"]["curve_values"]==5800 and
            q["model_comparisons"]["receiver"]["selected_genes"]==116,"Independent smoother comparisons differ")
    require(len(q["paper_tables"])==10 and all(v["ordered_matches"] for v in q["paper_tables"].values()) and
            q["paper_tables"]["8-2"]["deposited_table_after_each_filter"]==[2672,777,338] and
            q["paper_tables"]["8-2"]["saved_notebook_after_each_filter"]==[2672,1266,485],"Published table evidence differs")
    require(q["controls"]=={"missing-runtime":3,"wrong-edition":3,"missing-cell":2} and
            q["small_gene_case"]["withheld_scaled_smoothers"],"Dependency or small-gene case differs")
    require(q["receiver_directions"]=={"positive":54,"negative":62,"all_direct_endpoints_agreed":True}
            and q["small_gene_case"]["prominent_warning"],"Receiver direction or small-gene checks missing")
    provider = next(t for t in registry if t["id"] == "tradeseq")
    tool = next(t for t in tools if t["id"] == "tradeseq")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing" and roles.keys() == set(tool["papers"]),
            "Previous tradeSeq coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=SCOPE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/"+GUIDE,current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=len(roles),validation_note="Two original package editions, three full statistical comparisons and ten released developmental atlas sheets.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0)
    rendered=review_uses(papers,ledger,"tradeseq",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,tradeseq_study_qualification=QUAL,
                   implementation_status_counts=dict(statuses),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=252,native=49,upstream=203,including_existing_adapters=252+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == totals(),"Published tool counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("tradeSeq gene expression along developmental lineages and spatial axes",
            "250 papers · 252 validated tool families (49 native, 203 upstream) · 2,600 reviewed observations · 194 pending observations · 201 missing labels",
            SCOPE,ACTION,GUIDE,"tradeseq-study-notice","sesame-study-notice")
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
