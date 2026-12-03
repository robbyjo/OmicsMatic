"""Publish the qualified native demultiplexer against the frozen 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import archr_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from haploreg.source_roles import collect
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "28d9415a1f477865816b2e7a06ca4741a5209d1b"
DIR = "docs/literature/bcl-fastq/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "QUALIFICATION.json"
SOURCE = "docs/literature/haploreg/BCL2FASTQ-SOURCE-ROLES.json"
POLICY = DATA + "/bcl2fastq-runtime-policy.json"
ENTRY = "src/main/java/org/jlinalg/cli/BclFastqCli.java"
NOTE = ("Java converts classic per-tile BCL or four-bin CBCL v1 to untrimmed FASTQ, applies passing filters "
        "and demultiplexes one or two literal sample indexes. The twelve paper roles retain their published editions and settings.")
ACTION = ("Confirm the run layout, literal indexes and i5 orientation. Inspect undetermined counts. Adapter trimming, "
          "aggregated BCL and historical vendor runs require separate handling. Original bcl2fastq execution remains skipped.")


def totals():
    return dict(prior.totals(), native=44, scoped_families=233, missing_labels=216)


def transition(cache=None):
    q = read(ROOT / QUAL)
    require(q["java_tests"] == dict(tests=4, errors=0, failures=0, skipped=0), "Java controls failed")
    require(q["comparisons"]["miseq"]["complete_decompressed_fastq_md5"] == "0675fb6365322eaafb33c0f8e862b54b", "MiSeq differs")
    for case, clusters, undetermined in [("hiseq-exact",2136539,73176), ("hiseq-one",2136539,57038),
                                        ("nova-pairs",3405706,3359144), ("nova-sheet",3405706,3405706)]:
        r = q["comparisons"][case]
        require(r["clusters"] == clusters and r["sample_counts"]["Undetermined"] == undetermined and
                r["bases_qualities_observed_indexes_and_order_equal"] and r["unexplained_coordinate_differences"] == 0,
                "Incomplete conversion comparison: " + case)
    for name, digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest, "Changed source: "+name)
    refs = read(ROOT / DIR / "REFERENCE-GCS.json")
    require(len(refs)==7 and all(r["full_generation_readback"] and r["generation"] and r["crc32c"] for r in refs.values()), "Reference recovery incomplete")
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY,POLICY,SOURCE]}
    papers, inventory, summary, ledger, registry, policy, source = [
        json.loads(before[n]) for n in [*META[:3], META[7], prior.REGISTRY, POLICY, SOURCE]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(), "Prior catalog differs")
    if cache:
        require(collect(cache)["bcl2fastq"] == source, "Frozen paper roles differ")
    roles = source["papers"]
    tool = next(t for t in inventory if t["id"]=="bcl2fastq")
    provider = next(t for t in registry if t["id"]=="bcl2fastq")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys() and len(roles)==12, "Paper population changed")
    for p in papers:
        if p["paper_id"] in roles:
            role = roles[p["paper_id"]]
            use = next(t for t in p["tools"] if t["tool_id"]=="bcl2fastq")
            review = next(t for t in ledger["reviews"] if t["pmcid"]==p["pmcid"] and t["tool_id"]=="bcl2fastq")
            for row in [use,review]:
                require(row["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"], "Paper evidence differs")
                row["implementation_scope_note"] = role["scope"] + " Native untrimmed conversion was qualified on public instrument controls. The original paper run was not reproduced."
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                workflow_qualification=QUAL,source_role_qualification=SOURCE,
                validation_note="Complete MiSeq vendor digest and independent HiSeq and NovaSeq Picard comparisons on public instrument data.")
    require(policy["analysis_status"]=="SKIPPED" and not policy["software_executed"], "Unexpected vendor runtime status")
    policy.update(implementation_status=provider["current_coverage"],source_roles_reviewed=12,native_qualification=QUAL)
    counts = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY,bcl_fastq_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=44,scoped=233,including_existing_adapters=233+counts["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(), "Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,POLICY],[papers,inventory,summary,ledger,registry,policy])}
    notice = ("Native BCL-to-FASTQ conversion",
              "250 papers · 233 validated tool families (44 native, 189 upstream) · 2,414 reviewed uses · 374 pending uses · 216 missing labels",
              NOTE,ACTION,"bcl-fastq.md","bcl-fastq-notice","archr-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,[(tool,roles)],None,notice))
    sums = checksums(before[SUMS])
    for name,content in after.items():
        if name.startswith(DATA+"/"):
            sums[Path(name).name] = hashlib.sha256(content).hexdigest()
    newline = "\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS] = "".join(v+"  "+k+newline for k,v in sorted(sums.items())).encode()
    return before, after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache, "Publishing requires the frozen full texts")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
