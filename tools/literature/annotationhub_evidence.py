"""Admit the P227 human annotation operations using immutable repository evidence."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/annotationhub/"
CATALOG = "46925de07c2b08602ad85183693b38e6837ed1153235c151ceca59d7a1be3f79"
ENSDB = "8d727e6996e37637d0b534e15f89ad77638aba665efe0202406e03682ca7e996"
ROLE = "5edcfe8eec5fcb38e5224333f829665c7103e341c89da28087211eba73de5ef8"
VERSIONS = {"AnnotationHub":"2.18.0","BiocFileCache":"1.10.2","BiocGenerics":"0.32.0"}


def require(ok, field):
    if not ok:
        raise ValueError("AnnotationHub evidence: " + field)


def raw(pin, path):
    require(isinstance(pin,str) and re.fullmatch("[0-9a-f]{40}",pin),"immutable Git commit")
    return subprocess.check_output(["git","show",pin+":"+path],cwd=ROOT)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check_native(q):
    require(q["catalog_sha256"] == CATALOG and q["ensdb_sha256"] == ENSDB and
            q["resource"] == "AH78783" and q["human_transcripts"] == 250641 and q["unique_genes"] == 67998,
            "independently read catalog and human EnsDb")
    require(q["default_id_column"] == "tx_id_version" and q["source_versions"][1:] == ["2.18.0","2.10.0","2019-10-29"]
            and q["source_versions"][0].startswith("R version 3.6.3"), "historical projection and versions")
    expected = {"all":48092,"author":1,"two-releases":2,"case-empty":0,"id-only":0,"before-added":0,
                "author-mapping":250641,"bare-mapping":250641,"literal-na":0}
    c = q["comparisons"]
    for name, count in expected.items():
        require(c[name]["rows"] == count and c[name]["ordered_fields_equal"] is True,name)
    require(set(c) == set(expected) | {"either","attribute-filter"} and c["either"]["rows"]>1
            and c["attribute-filter"]["rows"]>1,"additional query controls")
    for name, val in c.items():
        require(val["ordered_fields_equal"] is True and val["columns"] == (2 if name.endswith("-mapping") else 16),
                "every R metadata or mapping field "+name)
        if not name.endswith("-mapping"):
            require(val["summary_columns"]==8,"public accession listing "+name)
    require(q["id_query_status"] == {"matched":4,"unmatched":2} and q["selected_order_exact"] is True
            and q["selected_distinct_mapped"]==3,"duplicate and missing ID requests")


def check_study(d):
    role=d["STUDY-SOURCE-ROLES"]
    require(role["frozen_papers"]==250 and role["direct_paper_mentions"]==dict.fromkeys(VERSIONS,1)
            and set(role["papers"])=={"P227"}, "corpus and package names")
    p=role["papers"]["P227"]
    require(p["primary"]["paragraph"]==35 and p["primary"]["paragraph_sha256"]==ROLE and
            p["primary"]["doi"]=="10.1016/j.ajhg.2024.06.017"
            and {k:p["methods"][k]["version"] for k in VERSIONS}==VERSIONS, "paper Methods and reported versions")
    src=d["STUDY-SOURCE"]
    require(src["participant_values_exported"] is False and "EGAD00001008015" in str(src["controlled_rna"])
            and src["figure5G"]["reported_carriers"]==10 and len(src["figure5G"]["legend_transcripts"])==9,
            "controlled historical RNA and published figure")
    q=d["STUDY-QUALIFICATION"]
    require(q["ensdb_sha256"]==ENSDB and q["literal_map_sha256"]=="10edfc1fd45167dfbe2e571763fbc9dd15f60d4e83bd88a13be0144e741a4c81"
            and q["stable_map_sha256"]=="c963f55a13fef9510d2a626d90a74a78c792e396576054dc2e2e6bf2be91b0ce"
            and q["case_count"]==5 and
            set(q["cases"])=={"gene-exact","transcript-exact","gene-length-exact","gene-stable","gene-length-stable"},
            "independent human cell-line quantification cases")
    total=0
    for case,result in q["cases"].items():
        for table in ("counts","abundance","length"):
            entry=result[table]
            require(entry["rows"]>0 and entry["sample_columns"]>0 and entry["cells"]==entry["rows"]*entry["sample_columns"]
                    and entry["same_order"] is True
                    and math.isfinite(entry["max_scaled"]) and 0<=entry["max_scaled"]<=1e-9,case+" "+table)
            total+=entry["cells"]
    require(len(q["quantifications"])==3 and q["matrix_cells"]==total==4329657,"measured cell-line samples and matrix cells")
    for sample, qc in q["quantifications"].items():
        for mode, n, missing in (("exact",220626,7671),("stable",227137,1160)):
            require(qc[mode]["matched"]==n and qc[mode]["unmapped"]==missing and qc[mode]["input_transcripts"]==n+missing,
                    sample+" "+mode+" transcript version handling")
    return total


def check_refs(d):
    src=d["ORIGINAL-REFERENCES"]
    original=src["objects"]
    lookup={r["name"]:r for r in original}
    require(len(lookup)==len(original)>=8 and lookup["annotationhub.sqlite3"]["sha256"]==CATALOG
            and lookup["annotationhub.sqlite3"]["bytes"]==137645056 and lookup["EnsDb.Hsapiens.v99.sqlite"]["sha256"]==ENSDB
            and lookup["EnsDb.Hsapiens.v99.sqlite"]["bytes"]==387170304
            and lookup["AnnotationHub_2.18.0.tar.gz"]["sha256"]=="f52060d81776ff42607831b2c51705e9e39574d01dc9f108c2c87c89e61a72a7",
            "canonical source, metadata and dispatched database")
    study_refs=d["STUDY-REFERENCES"]["references"]
    require(len(study_refs)>=2,"study bundle and GENCODE source")
    reviewed=d["NATIVE-REFERENCES"]["references"]
    require(len(reviewed)==1 and reviewed[0]["sha256"]=="4b6df0b628233a25eccaadbf9f3ac11bc6fa031a254302c8af90fd82aebf960a",
            "source-reviewed Ensembl release")
    for r in [*original,*study_refs,*reviewed]:
        uri=r["uri"]+"#"+str(r["generation"])
        require(str(r["generation"]).isdecimal() and uri.startswith("gs://") and uri in str(r["restore"])
                and r["bytes"]>0 and re.fullmatch("[a-f0-9]{64}",r["sha256"]) and
                (r.get("full_readback") is True or r.get("complete_generation_readback") is True),
                "generation-addressed fully checked reference "+uri)


def check_original(q):
    require(set(q["releases"]) == {"2.18.0","4.2.0"},"two authentic AnnotationHub editions")
    for version, rec in q["releases"].items():
        direct=rec["direct"]
        require(int(direct["online_total"])==(48092 if version=="2.18.0" else 71086) and
                direct["online_snapshot"]==("2019-10-29" if version=="2.18.0" else "2026-04-23")
                and int(direct["offline_total"])>=1 and int(direct["offline_total"])<int(direct["online_total"])
                and direct["original_dispatch_class"]=="EnsDb" and direct["original_organism"]=="Homo sapiens"
                and int(direct["transcripts"])==250641 and int(direct["unique_genes"])==67998,version+" original S4 dispatch")
        cases=rec["cases"]
        for case in ("paper-query","offline-query","all-human-build","no-match","prior-snapshot"):
            require(cases[case]["original_equivalent"] is True,version+" "+case)
        require(cases["paper-query"]["rows"]==cases["offline-query"]["rows"]==1 and cases["no-match"]["rows"]==0,
                version+" original metadata hits and honest empty results")
        require(cases["all-human-build"]["rows"]==(14 if version=="2.18.0" else 28)
                and cases["refresh-default"]["rows"]==1 and cases["after-earlier-snapshot"]["rows"]==0
                and cases["refresh-default"]["original_equivalent"] is True
                and cases["after-earlier-snapshot"]["original_equivalent"] is True,version+" preserved cache-index behavior")
        for mode in ("online","offline"):
            f=cases["fetch-"+mode]
            require(f["resource_sha256"]==ENSDB and f["bytes"]==387170304 and f["original_equivalent"] is True,
                    version+" "+mode+" payload")
        for name,exit_code in (("missing-online-id",2),("missing-offline-id",3),("empty-offline-cache",3),
                               ("invalid-snapshot",2),("version-mismatch",3)):
            require(cases[name]["exit"]==exit_code,version+" "+name)


def check_cache(q):
    require(set(q["cases"])=={"fixture","hub","independent"},"historical and independent cache origins")
    controls = q["cases"].values()
    for c in controls:
        comp=c["comparisons"]
        require(c["database_bytes_unchanged"] is True and c["unknown_resource_exit_code"]==2 and c["records"]>0
                and set(comp)=={"inventory","multiple_ids","single_id","exact_name"}
                and all(r["all_core_columns_match"] is True for r in comp.values()),"cache path resolution and read-only recovery")
    require(any(c["comparisons"]["inventory"]["missing_paths"]>0 for c in controls),"cache missing-payload warning")


def check_generics(q,trace):
    require(trace["generic_owner"]=="BiocGenerics" and trace["release"]=="0.32.0" and trace["hub"]=="2.18.0"
            and trace["verified_rows"]==250641 and trace["author_projection"]==["tx_id_version","gene_id"]
            and any(c["call"]=="sort" and c["input_type"]=="integer" and c["in_uid0"] and c["in_db_uid0"]
                    for c in trace["calls"]),"actual dependency dispatch")
    require(q["all_sorted_rds_identical"] is True and q["all_display_columns_identical"] is True
            and q["invalid_integer_exit"]==2 and q["reference_organism"]=="Homo sapiens" and q["ensdb_sha256"]==ENSDB
            and q["versions"][1]=="0.32.0" and len(q["typed_sort_cases"])>=4,"typed sort and organism original")
    cases=q["typed_sort_cases"]
    require(cases["hub_ids-rds"]["length"]==117927 and cases["historical_uid-rds"]["length"]==47835
            and cases["empty-rds"]["length"]==0 and {"runs-rds","factor-rds"} <= set(cases),
            "actual catalog and typed S4 sort cases")
    require(all(re.fullmatch("[a-f0-9]{64}",q["historical_trace"][k]) for k in ("input_sha256","direct_sorted_sha256")),
            "historical resource sort input and direct output")


def verify_evidence(study):
    names=["BUILD-QUALIFICATION","NATIVE-QUALIFICATION","NATIVE-REFERENCES","CACHE-QUALIFICATION","GENERICS-QUALIFICATION",
           "ORIGINAL-QUALIFICATION","ORIGINAL-GENERICS","ORIGINAL-INSTALLER","ORIGINAL-REFERENCES",
           "STUDY-SOURCE-ROLES","STUDY-SOURCE","STUDY-REFERENCES","STUDY-QUALIFICATION"]
    payload={DOC+n+".json":raw(study,DOC+n+".json") for n in names}
    d={n:json.loads(payload[DOC+n+".json"]) for n in names}
    require(all(q.get("status")=="PASS" for q in d.values()),"passing independent receipts")
    b=d["BUILD-QUALIFICATION"]
    require(subprocess.run(["git","merge-base","--is-ancestor",b["source_commit"],study],cwd=ROOT).returncode==0,
            "tested source ancestor")
    sources=b["source_sha256_lf"]
    for path,h in sources.items():
        require(sha(raw(b["source_commit"],path).replace(b"\r\n",b"\n"))==h,"unmatched package source "+path)
    require({"AnnotationHubNativeCli","AnnotationHubNativeQuery","AnnotationHubOriginalCli","BiocFileCacheCli","BiocGenericsCli",
             "AnnotationHubNativeCliTest","AnnotationHubOriginalCliTest","BiocFileCacheCliTest","BiocGenericsCliTest",
             "TranscriptImport","TranscriptImportCli"}
            <= {Path(k).stem for k in sources},"sources of the credited operations")
    require(b["total_tests"]==sum(b["test_groups"].values()) and b["test_groups"]["org.jlinalg.cli.AnnotationHubNativeCliTest"]>=4
            and b["all_project_class_files_in_jar"]>0 and b["hosted_actions_used"] is False,
            "independent build and focused tests")
    jar=b["jar_sha256"]
    smoke=b["packaged_sqlite_smoke"]
    require(smoke["jar_sha256"]==jar and smoke["status"]=="PASS" and smoke["catalog_rows"]==1
            and smoke["mapped_rows"]==2 and smoke["forced_driver"] is False,"packaged SQLite provider")
    require(sha(raw(study,"tools/literature/annotationhub/native_build_smoke.py").replace(b"\r\n",b"\n"))
            ==b["packaged_sqlite_smoke_source_sha256"],"standalone executable smoke driver")
    for family,path in b["packaged_original_R_sha256"].items():
        require(path==sources["src/main/resources/org/jlinalg/cli/"+family+"/original.R"],family+" packaged R provider")
    require(set(b["packaged_original_R_sha256"])=={"annotationhub","biocgenerics"}
            and {"annotationhub query","annotationhub tx2gene","annotationhub fetch-original","annotationhub query-original",
                 "biocfilecache list","biocfilecache resolve","biocgenerics sort-original","biocgenerics organism-original"}
            <=set(b["packaged_entry_checks"]),"normal entry-point coverage")
    prior=b["prior_packaged_failure"]
    require(prior["jar_sha256"]!=jar and "No suitable driver" in prior["diagnostic"]
            and d["STUDY-QUALIFICATION"]["superseded_attempt"]["jar_sha256"]==prior["jar_sha256"]
            and d["STUDY-QUALIFICATION"]["superseded_attempt"]["exit_code"]==2,"superseded standalone failure")
    require(re.fullmatch("[a-f0-9]{64}",jar) and all(d[k]["jar_sha256"]==jar for k in
            ("NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","ORIGINAL-INSTALLER","CACHE-QUALIFICATION","GENERICS-QUALIFICATION",
             "STUDY-QUALIFICATION")),"same released JAR on every execution lane")
    check_refs(d)
    check_native(d["NATIVE-QUALIFICATION"])
    check_original(d["ORIGINAL-QUALIFICATION"])
    require(d["ORIGINAL-QUALIFICATION"]["reference_manifest_sha256"]==sha(payload[DOC+"ORIGINAL-REFERENCES.json"]),
            "original dispatch bound to the authenticated versioned resource")
    check_cache(d["CACHE-QUALIFICATION"])
    check_generics(d["GENERICS-QUALIFICATION"],d["ORIGINAL-GENERICS"])
    installer=d["ORIGINAL-INSTALLER"]
    require(len(installer["private_installations"])==2 and set(installer["reconstructed_caches"])=={"2.18.0","4.2.0"}
            and all(x["original_and_packaged_returned"]=="AH78783" and x["sha256"]==ENSDB and x["localHub_records"]==1
                    for x in installer["reconstructed_caches"].values()),"original restored environment and indexed local fetch")
    trace=d["GENERICS-QUALIFICATION"]["historical_trace"]
    require(installer["trace_rds_sha256"]=={"input":trace["input_sha256"],"sorted":trace["direct_sorted_sha256"]},
            "package sort tested directly on the original traced objects")
    cells=check_study(d)
    return {"study":study,"jar_sha256":jar,"evidence_sha256":{k:sha(v) for k,v in sorted(payload.items())},
            "paper_reported_versions":VERSIONS,"historical_interval_rerun":False,"study_matrix_cells":cells,
            "validated_runtime_versions":["2.18.0","4.2.0"],"human_transcripts":250641,"unique_genes":67998,
            "resource_id":"AH78783","verified_scope":{
                "AnnotationHub":"Released full-catalog metadata selection, typed EnsDb dispatch, versioned ID mapping.",
                "BiocFileCache":"Read-only resource inventory, ID and name resolution, and payload existence checks.",
                "BiocGenerics":"Original typed sort and EnsDb organism operations. Historical sort traced inside AnnotationHub.",
                "study":"Independent public K562 Salmon quantifications using the P227 mapping and original tximport."}}
