"""Add newly source-reviewed methods without assigning additional implementation credit."""
from paper_role_publication import require

APPLICATIONS = {
    "leehom":{"P025","P071"}, "contammix":{"P045","P071"}, "angsd":{"P002","P071"},
    "hapcon":{"P071"}, "pmdtools":{"P071"}, "mtphyl":{"P071"}, "haproh":{"P025","P071"},
    "treemix":{"P071"}, "phylip":{"P071"}
}


def admit(papers, tools, registry, ledger, proof, proof_path):
    by_paper={p["paper_id"]:p for p in papers}
    known={t["id"] for t in tools+registry}
    existing={(p["paper_id"],r["tool_id"]) for p in papers for r in p["tools"]}
    reviewed={(r["pmcid"],r["tool_id"]) for r in ledger["reviews"]}
    families=proof["families"]
    require({k:set(v["papers"]) for k,v in families.items()}==APPLICATIONS,"Additional canonical IDs or source roles differ")
    require(not(set(families)&known),"Additional canonical IDs already exist")
    groups=[]
    for tid,family in families.items():
        name=family["name"]
        scope="The reported applications of "+name+" await implementation and independent validation."
        provider=dict(id=tid,name=name,pattern=family["pattern"],role=family["role"],current_coverage="missing",
                      existing_source=None,coverage_note=scope)
        if family["aliases"]:
            provider["aliases"]=list(family["aliases"])
        registry.append(provider)
        item=dict(provider,papers=sorted(family["papers"]),paper_count=len(family["papers"]),implementation_status="missing",
                  implementation_source=None,implementation_scope=scope,source_role_qualification=proof_path,
                  validation_note="Pending implementation and independent original-software validation.")
        tools.append(item)
        descriptions={}
        for pid,app in sorted(family["papers"].items()):
            paper=by_paper[pid]
            require((pid,tid) not in existing and (paper["pmcid"],tid) not in reviewed,"Repeated paper/tool role")
            require((paper["doi"],paper["pmcid"],paper["xml_sha256"])==(app["doi"],app["pmcid"],app["xml_sha256"]),"Frozen source identity differs: "+pid)
            loc=app["primary"]
            entry=dict(tool_id=tid,analysis_role=family["role"],use_summary=app["use_summary"],implementation_scope_note=scope,
                       evidence_source_kind="primary-jats",evidence_section=loc["section"],evidence_paragraph_index=loc["index"],
                       matched_text=loc["matched_text"],evidence_paragraph_sha256=loc["sha256"],evidence_selection="individually-reviewed-primary-paragraph",
                       evidence_locator=app["evidence_locator"],source_role_qualification=dict(record=proof_path,role="applied software",
                       paragraphs=[p["index"] for p in app["passages"]]))
            paper["tools"].append(dict(entry,tool=name,usage_context="analysis-method-description",version_reported_near_name=app["version"],
                                       review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open"))
            ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=app["version"]))
            descriptions[pid]=app["use_summary"]
            existing.add((pid,tid))
            reviewed.add((paper["pmcid"],tid))
        groups.append((item,descriptions))
    return groups
