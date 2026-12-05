"""Replay the five muscat name collisions across the frozen cohort and update the effective catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import tangram_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import EXCLUDED_SOURCE_PARAGRAPHS, tool_matches
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "b12efe89d079bb145b46622d6922be301c62b65e"
FOLDER = "docs/literature/muscat/"
SOURCE = FOLDER + "SOURCE-CENSUS.json"
REGISTRY = previous.REGISTRY
HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
DECISIONS = {
    "P024": "Reference 161 cites the muscat paper as context for the choice of a modelling approach. The Methods identify Dreamlet as the analysis software.",
    "P109": "Shine Muscat and Muscat Hamburg are grape accessions in the pangenome study.",
    "P159": "Muscat occurs in a hospital affiliation in Oman.",
    "P229": "Muscat is the location of the blood bank and hospital affiliations in Oman.",
    "P241": "The reference names Muscatelli, an author surname containing the search substring.",
}
EXPECTED = {"P024": ([], ["CR161"], []), "P109": ([6, 23], [], []), "P159": ([], [], ["Aff11"]),
            "P229": ([6], [], ["aff2","aff3","aff4","aff6","aff7"]), "P241": ([], ["bib84"], [])}
TERM = re.compile("muscat", re.I)
WORD = re.compile(r"\bmuscat\b", re.I)
FUNCTION = re.compile(r"\b(?:pbDS|mmDS|prepSCE|calcExprFreqs|pbMDS|resDS|aggregateData)\b", re.I)


def totals():
    old = previous.totals()
    return dict(old, named_labels=old["named_labels"] - 1, observations=old["observations"] - 2,
                pending_uses=old["pending_uses"] - 2)


def source_census(papers, cache, definition):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    records = {}
    function_contexts = []
    for paper in papers:
        pmc, pid = paper["pmcid"], paper["paper_id"]
        raw = gzip.decompress((cache / (pmc + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen XML differs for " + pid)
        for hit in FUNCTION.finditer(raw.decode("utf-8")):
            require(pid=="P027" and hit[0]=="PBDs" and b"protein kinase A-anchoring domains (PBDs)" in raw,
                    "Review possible muscat function use in "+pid)
            function_contexts.append(dict(paper_id=pid, spelling=hit[0], meaning="Protein kinase A-anchoring domains"))
        if not TERM.search(raw.decode("utf-8")):
            continue
        require(pid in EXPECTED, "Review new muscat context in " + pid)
        root = ET.fromstring(raw)
        rows = list(paragraphs(root))
        anchors = []
        for row in rows:
            text = row["text"]
            if TERM.search(text):
                anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                    paragraph_sha256=hashlib.sha256(text.encode()).hexdigest(),
                                    whole_word_mentions=len(WORD.findall(text))))
        structures = {}
        for tag in ("ref","aff"):
            entries = []
            for node in root.iter(tag):
                text = " ".join("".join(node.itertext()).split())
                if TERM.search(text):
                    entries.append(dict(id=node.get("id"), text_sha256=hashlib.sha256(text.encode()).hexdigest(),
                                        substring_mentions=len(TERM.findall(text)), whole_word_mentions=len(WORD.findall(text))))
            structures[tag] = entries
        expected = ([a["paragraph_index"] for a in anchors], [a["id"] for a in structures["ref"]],
                    [a["id"] for a in structures["aff"]])
        require(expected == EXPECTED[pid], "Source context changed for " + pid)
        original = tool_matches(rows, [definition])
        corrected = tool_matches(rows, [definition], pmcid=pmc)
        require(bool(original) == (pid in ("P109", "P229")) and not corrected, "Corrected intake differs in " + pid)
        original_row = [r for r in paper["tools"] if r["tool_id"] == "muscat"]
        require(len(original_row) == len(original), "Prior observation differs from extraction in " + pid)
        if original:
            banned = EXCLUDED_SOURCE_PARAGRAPHS[(pmc, "muscat")]
            require(banned == {a["paragraph_sha256"] for a in anchors} and
                    original_row[0]["evidence_paragraph_sha256"] in banned, "Exclusion differs from the paper")
        record = dict(pmcid=pmc, doi=paper["doi"], xml_sha256=paper["xml_sha256"], decision=DECISIONS[pid],
                      article_paragraphs=anchors, references=structures["ref"], affiliations=structures["aff"],
                      withdrawn_observations=original_row)
        if pid == "P024":
            model = next(r for r in rows if r["paragraph_index"] == 78)
            require("we applied Dreamlet" in model["text"] and "161" in model["text"] and "Dreamlet" in model["section"],
                    "Change in original analysis identification")
            record["applied_model"] = dict(package="Dreamlet", paragraph_index=78, section=model["section"],
                                            paragraph_sha256=hashlib.sha256(model["text"].encode()).hexdigest())
        records[pid] = record
    require(set(records)==set(EXPECTED), "One or more original name contexts disappeared")
    require(len(function_contexts)==1, "Cohort-wide alternate-spelling scan changed")
    # A genuine use in another paragraph of a corrected paper must also remain eligible.
    actual = dict(section="Methods", paragraph_index=1, text="We used muscat for differential-state analysis.")
    for pmc in ("PMC11631756", "PMC13078719", "other-paper"):
        require(len(tool_matches([actual],[definition],pmcid=pmc))==1, "An independent muscat use was lost")
    return dict(frozen_primary_articles=250, substring_papers=len(records), applied_muscat_uses=0,
                alternate_functions_scanned=["pbDS","mmDS","prepSCE","calcExprFreqs","pbMDS","resDS","aggregateData"],
                alternate_function_contexts=function_contexts,
                withdrawn_unreviewed_observations=2, records=records,
                provider_capability=dict(id=definition["id"], coverage=definition["current_coverage"],
                                         existing_source=definition["existing_source"]),
                scope="Named use in the 250 frozen primary XMLs. Paper citations, author affiliations and names remain available for future review.")


def transition(cache):
    keys = [*META, SUMS, REGISTRY, HANDOVER]
    before = {name:subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT) for name in keys}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3], META[7], REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(), "Predecessor changed")
    definition = next(t for t in registry if t["id"]=="muscat")
    tool = next(t for t in tools if t["id"]=="muscat")
    require(tool["papers"]==["P109","P229"] and tool["implementation_status"]==definition["current_coverage"]=="method-overlap"
            and (ROOT/definition["existing_source"]).is_file(), "Previous muscat scope changed")
    require(not any(r["tool_id"]=="muscat" for r in ledger["reviews"]), "Genuine paper review would be lost")
    evidence = source_census(papers,cache,definition)
    for paper in papers:
        paper["tools"] = [u for u in paper["tools"] if u["tool_id"]!="muscat"]
    tools.remove(tool)
    expected = totals()
    summary.update(paper_tool_observations=expected["observations"], pending_tool_use_reviews=expected["pending_uses"],
                   distinct_named_tools=expected["named_labels"], implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   muscat_source_exclusions=SOURCE)
    require(validate(papers,tools,summary,ledger,registry)==expected,"Revised counts differ from the complete inventory")
    after = {META[0]:encode(papers),META[1]:encode(tools),META[2]:encode(summary),SOURCE:encode(evidence)}
    notice = ("Corrected muscat paper attributions",
              f"{expected['papers']} papers · {expected['scoped_families']} validated families ({expected['native']} native, {expected['upstream']} upstream) · "
              f"{expected['reviewed_uses']:,} reviewed observations · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "Two prior muscat observations referred to grape cultivars and a city in Oman. One other paper cited the package as background for its Dreamlet analysis.",
              "The 250 primary articles supply no verified application of the muscat package. The toolbox retains its sample-aware single-cell methods.",
              "literature/muscat/SOURCE-CENSUS.json", "muscat-source-notice", "tangram-mapping-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[],None,notice,"Source census and corrections"))
    for name,count in [(META[5],2),(META[6],1)]:
        updated,n = re.subn(r"(?m)^\| muscat \|[^\r\n]*\r?\n","",after[name].decode())
        require(n==count,"Unexpected displayed muscat occurrences");after[name]=updated.encode()
    handover = before[HANDOVER].decode()
    for old,new in (("Of 2,833","Of 2,831"),("and 76 await review","and 74 await review"),("489 named tools","488 named tools")):
        require(handover.count(old)==1,"Handover changed");handover=handover.replace(old,new)
    anchor="\n\nTangram 1.0.3"
    require(handover.count(anchor)==1,"Handover location changed")
    handover=handover.replace(anchor,"\n\nTwo withdrawn muscat observations referred to grape cultivars and a blood bank in Oman. P024 cited the package when explaining its use of Dreamlet. [Source census](muscat/SOURCE-CENSUS.json)"+anchor)
    after[HANDOVER]=handover.encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
