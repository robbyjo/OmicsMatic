"""Promote the qualified VarDictJava caller and record source-verified companion software uses."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import p153_code_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d41a18d53b50d45e1d66aa177e97739a7e24c93c"
DIR = "docs/literature/vardict/"
REGISTRY, SOURCE, GUIDE = DIR + "REGISTRY.json", DIR + "SOURCE-ROLES.json", "literature/vardict/STUDIES.md"
ENTRY = "src/main/java/org/jlinalg/cli/VarDictCli.java"
NOTICE = "vardict-caller-study-roles-notice"
PINS = DIR + "STUDY-SOURCES.json"
STATUS = "upstream-adapter-validated"
SCOPE = ("VarDictJava 1.8.3 single-sample, paired and amplicon calling through its R and Perl postprocessors, "
         "including the released P036 stringent caller settings. A separate Java operation computes P036's two site masks.")
ACTION = ("Supply matching indexed BAMs, reference and target intervals. The P036 site-mask procedure also requires the "
          "combined pre-QC data. The EGA reads require authorized access, and Supplementary Table 3 contains final calls.")
PENDING = "A source-compatible implementation and original data comparison remain pending."
NEW = {"duplexpipe": ("DuplexPipe", "Duplex consensus sequencing workflow"),
       "fgbio": ("fgbio", "UMI grouping and duplex-read consensus"),
       "mosdepth": ("mosdepth", "Whole-genome and targeted sequencing depth"),
       "pisces": ("Pisces", "Targeted small-variant calling and filtering"),
       "replow": ("RePlow", "Replicate-aware low-frequency variant calling")}
PATTERNS = {key: r"\b" + key + r"\b" for key in NEW}
PATTERNS["vardict"] = r"\bvardict(?:[- ]?java)?\b"
# Frozen canonical paragraph indices (first is primary), edition and individually reviewed role.
USES = {
    "vardict": {
        "P036": ((56, 58, 54, 57, 59, 60), "1.8.3",
                 "The released DuplexPipe workflow pinned VarDictJava 1.8.3 for stringent single-sample calling in well-covered human duplex panel and selected off-target regions. The study used its MSI annotation in a later indel site filter."),
        "P056": ((46,), None,
                 "VarDict called mouse GRCm39 amplicon variants at a minimum allele fraction of 0.01. The authors applied noise filtering, removed indels and required two overlapping amplicons and five mutant reads."),
        "P165": ((63,), None,
                 "Ampliconseq used VarDict to validate replicate-based calls on mouse GRCm39 targeted reads. The authors applied position-specific sequencing noise and a lower detection threshold of 0.01% VAF.")},
    "duplexpipe": {"P036": ((54, 55, 56), None,
        "The authors' Nextflow DuplexPipe workflow processed duplex FASTQs through UMI-aware consensus, remapping and stringent variant calling.")},
    "fgbio": {
        "P036": ((54, 55), "2.2.1", "The study used fgbio for UMI extraction and grouping, duplex consensus calling, consensus-read filtering and end clipping."),
        "P137": ((45,), "1.3.0", "FastqToBam generated unmapped BAMs for FFPE–PS specimens. GroupReadsByUMI then grouped UMIs by adjacency with one edit and minimum mapping quality 30.")},
    "mosdepth": {
        "P036": ((56,), "0.3.5", "mosdepth measured per-base and in-target sequencing depth. Off-target regions with median coverage above 15,000 entered calling."),
        "P214": ((9,), "0.3.11", "MosDepth assessed depth of coverage in the HiFi long-read genome sequencing pipeline."),
        "P216": ((16,), None, "mosdepth computed median coverage of selected chrY and autosomal exons from CRAMs for matched-exon normalization of chrY coverage.")},
    "pisces": {"P056": ((43,), "5.2.10.49", "Pisces stitched reads, called SNVs and recalibrated variants for the separate hybrid-capture panel. Normal samples ran in both somatic and germline modes.")},
    "replow": {"P165": ((63,), None, "RePlow estimated low-frequency mutations from replicate amplicon reads, modeling background errors and adjusting allele fractions. The retained variants had a positive probability log ratio in both replicates.")},
    "sambamba": {"P036": ((55, 54), "1.0", "The released DuplexPipe preprocessing module invoked Sambamba 1.0 to sort, index and obtain alignment flag statistics. The paper assigns template-coordinate sorting to SAMtools.")},
    "bcftools": {"P036": ((56, 54), "1.18", "The released DuplexPipe postcalling module normalized and split variant alleles with BCFtools 1.18 before consequence annotation.")},
    "vep": {"P036": ((56, 54), "109", "The released DuplexPipe postcalling module annotated human variant consequences with Ensembl VEP 109 after BCFtools normalization.")},
}
MODULES = {("P036", "vardict"): ("vardict-java=1.8.3", "vardict-java"),
           ("P036", "sambamba"): ("sambamba=1.0", "sambamba"),
           ("P036", "bcftools"): ("bcftools=1.18", "bcftools"),
           ("P036", "vep"): ("ensembl-vep=109", "vep")}


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    old = prior.totals()
    new_roles = sum(len(by_paper) for key, by_paper in USES.items() if key != "vardict")
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1,
                named_labels=old["named_labels"]+len(NEW), provider_definitions=old["provider_definitions"]+len(NEW),
                missing_labels=old["missing_labels"]+len(NEW)-1, observations=old["observations"]+new_roles,
                reviewed_uses=old["reviewed_uses"]+new_roles)


def source_review(cache, papers):
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    index_data = (ROOT/PINS).read_bytes()
    require(digest(index_data) == "b28ddcc6859c1b6542bd8c8409ea413411ccdb4aa75dc22d30071c4f9cc11a86", "Released-study source integrity check failed")
    sources = json.loads(index_data)
    require(len(sources["files"]) == 22 and sources["P036_final_table"]["absent_filter_fields"] ==
            ["MSI", "NM", "FRACTION_N", "CLASS_COVERAGE", "DEPTH", "ID", "MUT_ID"] and
            sources["P036_final_table"]["columns"].count("TYPE") == 2, "Unknown released P036 table schema")
    roles = {key: {} for key in USES}
    corpus = {key: [] for key in PATTERNS}
    patterns = {key: re.compile(expr, re.I) for key, expr in PATTERNS.items()}
    for paper in papers:
        pid = paper["paper_id"]
        data = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(data) == paper["xml_sha256"], "Frozen JATS checksum differs: "+pid)
        root = ET.fromstring(data)
        text = words(root)
        for key, pat in patterns.items():
            if pat.search(text):
                corpus[key].append(pid)
        if not any(pid in record for record in USES.values()):
            continue
        body = {r["paragraph_index"]:r for r in paragraphs(root)}
        for key, by_paper in USES.items():
            if pid not in by_paper:
                continue
            indices, version, summary = by_paper[pid]
            anchors = [dict(paragraph_index=i, section=body[i]["section"], paragraph_sha256=digest(body[i]["text"].encode()))
                       for i in indices]
            anchor = dict(anchors[0])
            source = MODULES.get((pid, key))
            match = patterns[key].search(body[indices[0]]["text"]) if key in patterns else None
            if source:
                pin, source_match = source
                dep = sources["P036_dependency_pins"][pin]
                src = sources["files"][dep["source"]]
                locator = src["url"]+"#L"+str(dep["lines"][0])
                anchor["matched_text"] = match.group() if match else source_match
                code = dict(url=locator, sha256=src["sha256"], module=dep["source"], version_pin=pin,
                            executable_command_lines=dep["executable_command_lines"])
            else:
                require(match is not None, "Expected primary method term missing: "+key+"/"+pid)
                anchor["matched_text"] = match.group()
                locator, code = anchors[0]["section"], None
                if version:
                    require(version in body[indices[0]]["text"], "Reported version missing: "+key+"/"+pid)
            roles[key][pid] = dict(primary=anchor, supporting=anchors, doi=paper["doi"], pmcid=paper["pmcid"],
                use_summary=summary, version_reported=version, reported_version_locator=locator if version else None,
                released_workflow=code)
    for key, matches in corpus.items():
        require(set(matches) == set(USES[key]), "Changed full-JATS candidates require review: "+key+" "+str(matches))
    return dict(papers_checked=len(papers), exact_xml_sha256_verified=len(papers), full_document_search=PATTERNS,
                matching_documents=corpus, roles=roles, study_source_manifest=PINS, study_source_manifest_sha256=digest(index_data),
                scope="Corpus-wide census for VarDict and the five newly registered providers. Three established provider families receive source-code-supported P036 observations.")


def handover(data):
    title, header, rest = data.decode().split("\n\n", 2)
    old, new = prior.totals(), totals()
    for pattern, field in (("**{} tool families**", "scoped_families"), ("{} upstream integrations", "upstream"),
                           ("All {:,} cataloged", "observations"), ("{} named tools", "named_labels"),
                           ("{} missing labels", "missing_labels")):
        text = pattern.format(old[field])
        require(header.count(text) == 1, "Unexpected current handover counts")
        header = header.replace(text, pattern.format(new[field]))
    header = header.replace(prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))
    blocks = rest.split("\n\n")
    i, = [j for j, b in enumerate(blocks) if b.startswith("VarDict is a next implementation priority")]
    blocks[i] = ("VarDictJava 1.8.3 now runs the original caller and postprocessors in single, paired and amplicon "
        "modes. The P036 public workflow pins 1.8.3. Replaying its tissue results requires controlled EGA data or "
        "the complete pre-QC combined input. P056 and P165 identify Ampliconseq without a historical caller edition. "
        "[Caller and site masks](vardict/WORKFLOW.md) · [Paper sources, thresholds and access](vardict/STUDIES.md)")
    blocks.insert(i+1, "mosdepth now has three documented study uses. A next implementation can compare per-base and "
        "interval depth, including per-region median coverage, against its 0.3.5 and 0.3.11 releases. "
        "[Source records](vardict/SOURCE-ROLES.json) · [Original releases](https://github.com/brentp/mosdepth/releases)")
    return "\n\n".join((title, header, *blocks)).encode()



def technical_evidence():
    def report(name):
        return json.loads((ROOT/DIR/(name+".json")).read_bytes())
    b, o, qc, refs = (report(name) for name in ("BUILD", "ORIGINAL-COMPARISON", "SITE-QC-COMPARISON", "REFERENCE-GCS"))
    jar = b["jar_sha256"]
    require(jar == "ee5502d7075f98c59a7f4c0f9173ebc007676761325eed1d50693f812f1fc9e7" and
            o["jar_sha256"] == qc["jar_sha256"] == jar,
            "Calling and full site-filter comparisons must use the identical verified final package")
    require(b["passing_tests"] == {"org.jlinalg.cli.VarDictCliTest":10, "org.jlinalg.cli.VarDictSiteQcTest":7} and
            b["failures"] == b["skipped"] == 0, "Incomplete targeted original and native CLI checks")
    for name, expected in b["sha256_sources"].items():
        require(digest((ROOT/name).read_bytes()) == expected, "Build source differs: "+name)
    require(all(b["executable_checks"][name]["exit"] == code for name,code in
                (("call-help",0),("native-help",0),("native-ok",0),("absent-table",3),("malformed-native",2),
                 ("overwrite-refusal",2))), "Missing executable run, recovery alert or overwrite protection")
    tag = "a7f4e77a118e6bc8bfb96f57237e3dbeca823ad9"
    require(o["release"] == refs["release"] == "1.8.3" and o["release_commit"] == refs["source_commit"] == tag and
            all(r["generation"] and r["full_generation_readback_verified"] and re.fullmatch("[a-f0-9]{64}",r["sha256"])
                for r in refs["original_public_files"].values()), "Incomplete original release or reference retention")
    require(set(o["source_gold"]) == {"single", "paired", "amplicon"}, "Original controls missing")
    for key, expected in (("single",261),("paired",17),("amplicon",5)):
        g = o["source_gold"][key]
        require(g["original_rows"] == expected and g["all_ordered_values_match"],
                "Official ordered VarDict row control disagrees: "+key)
    expected = {"single":(8,8,8,2),"paired":(17,17,16,8),"amplicon":(5,5,4,4),"p036":(1397,1397,1320,45)}
    require(set(o["modes"]) == set(expected), "Missing calling modes")
    for name, amounts in expected.items():
        test = o["modes"][name]
        require(tuple(test[k] for k in ("caller_rows","strand_rows","records","pass_rows")) == amounts and
                all(test[k] for k in ("caller_tsv_bytes_match","strand_tsv_bytes_match","all_vcf_bytes_match")) and
                test["packaged_status"] == "completed" and not test["packaged_warnings"],
                "Caller, strand output or full VCF differs: "+name)
    require(qc["source_sha256"] == "595ed617eea1a0dc6a50d262344379c16a7ccd2359b92638b2a929a2a48853bc" and
            qc["executed_author_function"] == "filter_somatic_function_nicky" and
            {320,324,327,333,334,364,365,369,370,371}.issubset(qc["executed_statement_lines"]),
            "Source pre-mask selection or site-mask gates absent")
    require(set(qc["cases"]) >= {"constructed-default","constructed-changed","colocalls-default","colocalls-depth-zero",
                               "colocalls-constructed-count-overlay"} and
            all(v["rows"]>0 and v["differing_site_flags"] == v["differing_row_decisions"] == v["differing_means"] == 0
                for v in qc["cases"].values()), "Released-source site filters diverged")
    return jar


def transition(cache):
    before = {n:baseline(n) for n in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Previous census differs")
    census = source_review(cache, papers)
    jar = technical_evidence()
    for name in ("STUDIES.md", "WORKFLOW.md", "ORIGINAL.md", "RUNTIME.md"):
        require((ROOT/DIR/name).is_file(), "Missing user guide: "+name)
    by_id = {p["paper_id"]:p for p in papers}
    defs = {r["id"]:r for r in registry}
    items = {r["id"]:r for r in inventory}
    groups = []
    for key, by_paper in census["roles"].items():
        if key in NEW:
            require(key not in defs and key not in items, "Software already registered: "+key)
            name, role = NEW[key]
            definition = dict(id=key,name=name,pattern=PATTERNS[key],role=role,current_coverage="missing",
                              existing_source=None,coverage_note=PENDING)
            item = dict(definition,papers=[],paper_count=0,implementation_status="missing",implementation_source=None,
                        implementation_scope=PENDING,validation_note=PENDING,source_role_qualification=SOURCE)
            registry.append(definition)
            inventory.append(item)
        else:
            definition, item = defs[key], items[key]
            name, role = definition["name"], definition["role"]
        if key == "vardict":
            require(item["implementation_status"] == definition["current_coverage"] == "missing" and
                    set(item["papers"]) == set(by_paper), "Previous VarDict coverage changed")
            definition.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=SCOPE)
            item.update(definition, implementation_status=STATUS, implementation_source=ENTRY,
                        implementation_scope=SCOPE, validation_note=ACTION, current_documentation=DIR+"WORKFLOW.md",
                        current_qualification=DIR+"ORIGINAL-COMPARISON.json", source_role_qualification=SOURCE,
                        native_component_qualification=DIR+"SITE-QC-COMPARISON.json",
                        public_CLI_available=True, global_CLI_dispatch_available=True, new_scoped_integration_credit=1,
                        new_upstream_family_credit=1, new_native_family_credit=0, native_component_family_credit=0)
        for pid, r in by_paper.items():
            paper = by_id[pid]
            a, code = r["primary"], r["released_workflow"]
            version = r["version_reported"]
            attribution = "primary Methods and released study workflow" if code else "individually reviewed primary study"
            section = a["section"] + ("; released workflow "+code["module"].rsplit("/",1)[-1] if code else "")
            fields = dict(analysis_role=role,use_summary=r["use_summary"],matched_text=a["matched_text"],
                          evidence_paragraph_index=a["paragraph_index"],evidence_paragraph_sha256=a["paragraph_sha256"],
                          evidence_locator=code["url"] if code else paper["fulltext_url"]+" (section: "+a["section"]+")",
                          evidence_section=section,source_role_qualification=dict(record=SOURCE,attribution=attribution),
                          reported_version_locator=r["reported_version_locator"])
            if code:
                fields.update(workflow_reported_version=version, workflow_source_sha256=code["sha256"])
            if key == "vardict":
                obs, = [t for t in paper["tools"] if t["tool_id"]==key]
                review, = [t for t in ledger["reviews"] if t["tool_id"]==key and t["pmcid"]==paper["pmcid"]]
                require(obs["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == a["paragraph_sha256"],
                        "Previous primary VarDict evidence changed")
                fields.update(implementation_scope_note=SCOPE+" "+ACTION,current_implementation_qualification=DIR+"BUILD.json")
                obs.update(fields)
                review.update(fields,version_reported=version)
            else:
                require(pid not in item["papers"] and not any(t["tool_id"] == key for t in paper["tools"]),
                        "Duplicate observation "+pid+"/"+key)
                scope_note = PENDING if key in NEW else ("This source establishes a P036 workflow use. "
                    "Reproducing its specific edition and settings requires a separate direct comparison.")
                fields["implementation_scope_note"] = scope_note
                paper["tools"].append(dict(tool_id=key,tool=name,usage_context="analysis-method-description",
                    evidence_source_kind="primary-jats-and-released-code" if code else "primary-jats",
                    evidence_selection="individually-reviewed-paragraph", version_reported_near_name=None if code else version,
                    review_status="usage-summary-reviewed; paper-wide-completeness-review-open",**fields))
                ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,version_reported=version,**fields))
                item["papers"] = sorted([*item["papers"],pid])
                item["paper_count"] = len(item["papers"])
        groups.append((item,by_paper))
    counts = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(statuses),
                   vardict_qualification=DIR+"BUILD.json",vardict_source_roles=SOURCE,
                   paper_tool_observations=counts["observations"],reviewed_tool_uses=counts["reviewed_uses"],
                   distinct_named_tools=len(inventory))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"],upstream=counts["upstream"],
            including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry) == counts, "Final membership counts differ")
    after = {n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE] = encode(dict(census,qualified_jar_sha256=jar))
    status = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
              f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
              f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("VarDictJava 1.8.3 calling and P036 site masks",status,SCOPE,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    after[HANDOVER] = handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args = parser.parse_args()
    before,after = transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(), sort_keys=True))
