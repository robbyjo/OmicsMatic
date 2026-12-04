"""Publish verified PeptideProphet and ProteinProphet operations for previously reviewed paper roles."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import metaboanalyst_proteomics_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import verify_roles, update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "5870065a05c33b1ba97ac1db21ebb6feec3b5935"
DIR = "docs/literature/prophet-studies/"
QUAL, REGISTRY = DIR+"QUALIFICATION.json", DIR+"REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/ProphetCli.java"
SCOPES = {"peptideprophet": "Original PeptideProphet fits and filters MSFragger pepXML using separate or pooled models.",
          "proteinprophet": "Original ProteinProphet infers protein groups from fitted peptide models and supports sequential and razor filtering."}
ACTION = ("Review shared-peptide protein assignments, ion expectation values and the achieved FDR before interpretation. "
          "Original MSFragger searches require a licensed distribution. FragPipe workflow execution remains pending.")


def totals():
    return dict(prior.totals(), scoped_families=259, upstream=208, missing_labels=200)


def verify_qualification(q):
    expected = {"interact-run1.pep.xml":42661, "interact-run2.pep.xml":43172, "proteins.prot.xml":6502}
    for label, model_sizes, sizes in [
        ("separate_protein", expected, dict(psm=83446, peptide=42439, ion=44366, protein=3866)),
        ("combined_peptide", {"interact.pep.xml":8614}, dict(psm=8484, peptide=7723, ion=7800))]:
        models = q[label]["models"]
        require(models.keys()==model_sizes.keys(), "Unexpected XML result set")
        for name, count in model_sizes.items():
            model=models[name]
            require(model["direct"]["records"]==count and model["direct"]==model["packaged"]
                    and model["direct_only"]==model["packaged_only"]==0, "XML identification differs")
        for key, count in sizes.items():
            r=q[label]["reports"][key]
            require(r["direct_rows"]==r["packaged_rows"]==count,"Filtered identification count differs")
            if key in ("peptide","psm","protein"):
                require(r["direct_only_keys"]==r["packaged_only_keys"]==0, "Filtered identifiers differ")
            require(not ({"Probability","Protein Probability","PeptideProphet Probability","Top Peptide Probability"}
                         & r["differing_shared_keys_by_column"].keys()), "Identification probability differs")
    require(q["controls"]=={"missing_philosopher":3,"previously_validated_input":2}, "Runtime controls differ")
    refs=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==8 and all(r["verified_full_readback"] and len(r["stored_sha256"])==64
                                 and r["generation"].isdigit() for r in refs.values()),"Reference recovery differs")


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Previous publication differs")
    source=read(ROOT/prior.SOURCE)
    patterns={tid:re.compile(r"\b"+tid+r"\b",re.I) for tid in ["metaboanalyst",*prior.NAMES]}
    verify_roles(papers, cache, source, patterns=patterns)
    verify_qualification(read(ROOT/QUAL))
    groups=[]
    for tid, scope in SCOPES.items():
        role=source["roles"][tid]
        tool=next(t for t in tools if t["id"]==tid)
        definition=next(t for t in registry if t["id"]==tid)
        require(set(tool["papers"])==role.keys() and definition["current_coverage"]==tool["implementation_status"]=="missing",
                "Paper roles or previous coverage differ for "+tid)
        definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=scope)
        tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                    implementation_scope=scope, current_documentation="docs/prophet.md", current_qualification=QUAL,
                    public_CLI_available=True, global_CLI_dispatch_available=True, new_scoped_integration_credit=1,
                    new_upstream_family_credit=1, validation_note="Direct Philosopher comparison on two observed human control searches.")
        groups.append((tool,{pid:dict(r,primary=r["named_paragraphs"][0]) for pid,r in role.items()}))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(prophet_proteomics_qualification=QUAL, current_effective_registry=REGISTRY, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=259,native=51,upstream=208,including_existing_adapters=259+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(), "Updated catalog accounting differs")
    after={n:encode(v) for n,v in zip([META[1],META[2],REGISTRY],[tools,summary,registry])}
    notice=("PeptideProphet and ProteinProphet identification workflows",
            "250 papers · 259 validated tool families (51 native, 208 upstream) · 2,616 reviewed observations · 188 pending observations · 200 missing labels",
            "The two control searches yielded 85,833 modeled spectrum matches and 6,502 inferred groups before final filtering.",
            ACTION,"prophet.md","prophet-identification-notice","metaboanalyst-proteomics-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
