"""Publish the three reviewed FINEMAP roles against the verified bin2cell catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import bin2cell_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
read, encode = prior.read, prior.encode
BASE = "425108c038ceb8be0728f2a182556a3cdb24c8d1"
DIR = "docs/literature/finemap/"
QUAL, REGISTRY, SOURCE = [DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES")]
ENTRY = "src/main/java/org/jlinalg/cli/FinemapCli.java"
NOTE = "FINEMAP 1.4 runs the BBJ two-cap and UKB ten-causal-variant searches. FINEMAP 1.3.1 fits supplied QTL statistics and adjusted LD. Java combines same-locus FINEMAP and SuSiE PIPs by variant."
ACTION = "Read WARNINGS.md. Install the required private academic edition for fitting. Confirm LD and allele alignment. Select the appropriate BBJ fit. For QTL consensus, supply both PIP tables for the same gene, assay and locus."
NOTICE = "250 papers · 222 validated tool families (42 native, 180 upstream) · 2,385 reviewed uses · 397 pending uses · 225 missing labels"
STUDIES = {
    "P136": ("Dosage-LD fine-mapping across BBJ and UKB",
             "Fine-mapped significant BBJ and corresponding UKB loci using FINEMAP 1.4. The released script uses the largest GWAS sample count at a locus, reads the dosage BCOR panel, allows the sample counts to differ and runs causal caps of both 10 and 20. The paper describes refitting loci that reach 10 inferred signals.",
             "Both original cap searches were compared on supplied BCOR with a different LD-panel sample size. Choosing the fit for downstream marginal PPI, generating the dosage panel and repeating conditional locus exclusions require additional study inputs."),
    "P157": ("Host QTL fitting and cross-method minimum PIP",
             "Fine-mapped human eQTLs, sQTLs and pQTLs using FINEMAP 1.3.1 defaults and in-sample covariate-adjusted LD. The companion SuSiE analysis uses five effects. The authors take the lower of the two marginal PIPs and call a putative causal variant above 0.9.",
             "The supplied-LD fit was compared with the original 1.3.1 executable. Java matched R on all 7,129 published ALDH2 and ABO eQTL and pQTL pairs. Original participant LD preparation, historical SuSiE model fitting and downstream CLPP remain separate operations."),
    "P220": ("Common-variant GWAS shotgun stochastic search",
             "Ran FINEMAP 1.4 shotgun stochastic search with a cap of 10 causal variants per common-variant locus. The UKB researchers used LDstore 2.0 to estimate LD in the participants for each trait. Their BMRC script selects a single master-file dataset per array task.",
             "The one-locus 1.4 fit was compared with a direct single-dataset BMRC-style invocation. Original UKB participant membership and cohort-wide statistics are required to reproduce the published loci. The separate cloud script names another edition.")
}

def totals():
    return dict(prior.totals(), scoped_families=222, upstream=180, missing_labels=225)

def transition():
    qualification = read(ROOT/QUAL)
    require(qualification["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0),"Java verification differs")
    require(qualification["exact"]["all_nonempty_models"]==62 and qualification["exact"]["max_pip_difference_from_enumeration"]<0.002,
            "Missing exhaustive posterior comparison")
    require(qualification["skipped_runtime_exit"]==3 and qualification["mismatched_panel_exit"]==2,"Missing failure checks")
    require(sum(r["paired_variants"] for gene in qualification["public_consensus"].values() for r in gene.values())==7129,
            "Missing study PIPs")
    for p,caps in {"bbj":{"cap-10","cap-20"},"ukb":{"cap-10"},"qtl":{"default"}}.items():
        runs=qualification["profiles"][p]
        require(set(runs)==caps and all(x["variants"]==24 and x["maximum_common_log10bf_difference"]==0 for x in runs.values()),"Missing "+p+" comparison")
    for name,sha in qualification["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Validated source differs: "+name)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")["files"]
    require(all(refs[k]["full_generation_readback"] and refs[k]["sha256"]==v for k,v in qualification["reference_sha256"].items()),"Reference readback differs")
    before={name:subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT) for name in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior population differs")
    tool=next(t for t in tools if t["id"]=="finemap")
    provider=next(t for t in registry if t["id"]=="finemap")
    require(tool["implementation_status"]=="missing" and set(tool["papers"])==STUDIES.keys(),"Prior coverage differs")
    census=read(ROOT/"docs/literature/finemap-reviewed-source-audit/CENSUS.json")
    old=tool.pop("paper_role_qualification")
    roles={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in STUDIES:
            continue
        role,use_text,scope=STUDIES[pid]
        use=next(t for t in paper["tools"] if t["tool_id"]=="finemap")
        review=next(t for t in ledger["reviews"] if t["tool_id"]=="finemap" and t["pmcid"]==paper["pmcid"])
        anchors=old[pid]["primary_anchors"]
        primary=next(a for a in anchors if a["paragraph_sha256"]==use["evidence_paragraph_sha256"])
        require(primary["paragraph_sha256"]==review["evidence_paragraph_sha256"],"Evidence anchor mismatch")
        edition=old[pid]["original_reported_version"]
        roles[pid]=dict(edition=edition,role=role,use_summary=use_text,scope=scope,pmcid=paper["pmcid"],doi=paper["doi"],
                        primary=primary,paragraphs=anchors,xml_sha256=census["sources"][pid]["sha256"])
        for row in (use,review):
            row.update(analysis_role=role,use_summary=use_text,implementation_scope_note=scope,study_code_evidence=DIR+"STUDY-SOURCES.json",
                       source_role_qualification=dict(operation=role,reported_edition=edition,attribution="reviewed study methods and released analysis code"))
    source=dict(checked_papers=len(census["sources"]),named_papers=len(roles),papers=roles,study_scripts=DIR+"STUDY-SOURCES.json")
    provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,workflow_qualification=QUAL,
                implementation_scope=NOTE,source_role_qualification=SOURCE,paper_role_coverage={k:v["scope"] for k,v in roles.items()},
                source_review_status="three paper roles reviewed; supplied-locus profiles qualified",
                validation_note="Original binaries, an exhaustive six-variant posterior and published results for two human genes.")
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,finemap_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(upstream=180,scoped=222,including_existing_adapters=222+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated population differs")
    after={k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    notice=("FINEMAP locus searches and QTL consensus",NOTICE,NOTE,ACTION,"finemap.md","finemap-notice","bin2cell-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,notice))
    sums=checksums(before[SUMS])
    for name,value in after.items():
        if name.startswith(DATA+"/"):
            sums[Path(name).name]=hashlib.sha256(value).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
