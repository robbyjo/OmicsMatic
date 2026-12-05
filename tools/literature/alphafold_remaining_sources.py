"""Rebuild the AlphaFold source review from the frozen article XML, without editing the catalog."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import BASELINE_RAW_SHA, BASELINE_SHA
from collect_omics_review import matching_words, paragraphs, words

ROOT = Path(__file__).resolve().parents[2]
COHORT = ROOT / "docs/literature/omics-2023-2026/fixed-250-paper-cohort.json.gz"
DOCS = ROOT / "docs/literature/alphafold-remaining"
NAME = re.compile(r"alpha[\s-]*fold", re.I)
RELATED = re.compile(r"colab[\s-]*fold|\bafdb(?:50)?\b", re.I)
TERM = re.compile(
    r"alpha[\s-]*fold(?:[-\s]*(?:multimer|[23](?!\d)))?|colab[\s-]*fold|\bafdb(?:50)?\b|\bAF[23]\b",
    re.I,
)
EXISTING = (
    "P006",
    "P012",
    "P026",
    "P027",
    "P030",
    "P038",
    "P052",
    "P089",
    "P133",
    "P239",
)
MISSING_BODY = ("P001", "P028", "P029", "P057", "P201")
MISSING_CAPTION = ("P091", "P218")
PRIOR_REVIEWS = {"P013", "P178", "P197", "P226", "P232"}
BROAD_SECTION_LABELS = {"P012", "P026", "P027", "P030", "P052", "P057", "P091"}

# Each record separates the authors' attribution from the limits of that attribution.
# The index tuple guards all named and shorthand body matches, including background passages.
ROLES = {
    "P006": (
        "database models",
        None,
        "Use database structures for ligand docking and structural alignment",
        "The authors linked five AlphaFold Protein Structure Database entries. The human TULP3 model supplied a structure for AutoDock Vina, and the linked models also supported structural alignments.",
        "The paper identifies database entries. It does not specify the deposited model release or report running the predictor.",
        (81,),
    ),
    "P012": (
        "original predictions",
        "2.1.1",
        "Interpret experimental structural data using AlphaFold2 predictions",
        "The malaria study reports a local AlphaFold2 installation. A methods passage specifies version 2.1.1 and describes the predictions' contribution to interpretation of cryo-EM data.",
        "The paper distinguishes predicted components from experimental structural observations.",
        (14, 17, 42, 44, 45, 56),
    ),
    "P026": (
        "original predictions",
        "2 and 3",
        "Compare structural predictions with experimental observations",
        "The bacterial defence study reports using AlphaFold2 and AlphaFold3. A separate methods passage credits ColabFold v1.5.2 for comparative modeling.",
        "The article names more than one prediction workflow. Its ColabFold version belongs to the wrapper.",
        (13, 14, 39, 53),
    ),
    "P027": (
        "original predictions",
        "3",
        "Assess proposed protein interactions using structural models",
        "The authors name AlphaFold3 and the AlphaFold Server for protein-interaction modeling. Extended Data Fig. 10 calls the illustrated model an AlphaFold Multimer prediction.",
        "The caption uses a generic multimer label. The methods identify the server and generation, and do not establish a second run of the earlier Multimer implementation.",
        (12, 58),
    ),
    "P030": (
        "prediction used; origin unspecified",
        None,
        "Use an AlphaFold model in interpretation of a cryo-EM structure",
        "The human LINE-1 study identifies a predicted AlphaFold model as a structural input for interpreting the experimental map.",
        "The named passages give neither the AlphaFold release nor the model's acquisition route. Both an author-run prediction and use of an existing model remain possible.",
        (4, 27),
    ),
    "P038": (
        "database models",
        "2",
        "Search archived protein structures for similarity to a known fold",
        "The authors downloaded the AlphaFold database on 20 July 2023 and screened its AlphaFold2 models for structural homology. They name TM-align for comparison and the afdb50-minimal Foldseek database for an additional search.",
        "The article's introductory mention and its discussion of an inverse AlphaFold problem are contextual. The dated download and search methods establish actual database use.",
        (1, 2, 4, 5, 6, 7, 35, 40, 41, 42, 43, 56, 57, 61),
    ),
    "P052": (
        "original predictions and comparative model inputs",
        "2 and 3",
        "Interpret structural data using predicted models",
        "The synthetic assembly study reports AlphaFold3 server predictions and uses AlphaFold2 predictions in a separate comparison. It also attributes other comparative predictions to ESMFold.",
        "The source distinguishes the predictors. The AlphaFold2 comparison alone does not establish an AlphaFold database release or a fresh local run.",
        (8, 25, 39),
    ),
    "P089": (
        "prediction used; origin unspecified",
        None,
        "Interpret a lymphoma-associated RNA-processing complex using mixed structural sources",
        "Extended Data Fig. 8g attributes ZCCHC7 and PAPD5 models to AlphaFold. It identifies the MTR4 and RNA coordinates as PDB 7S7B in the same illustration.",
        "The paper does not identify the AlphaFold generation, acquisition route or a prediction of the entire experimental complex.",
        (11,),
    ),
    "P133": (
        "original modeling reported",
        "3",
        "Model androgen receptor interactions with PTGES3",
        "The authors credit AlphaFold3 alongside experimental PDB structures. Figure 4 and Extended Data Fig. 7 identify models of the androgen receptor and PTGES3 interaction. The methods describe displaying pLDDT confidence.",
        "The structure comparisons and confidence displays provide computational evidence. The article reports its physical binding assays separately.",
        (34,),
    ),
    "P239": (
        "original predictions",
        "3",
        "Prepare structures and assess drug-binding sites",
        "The authors used AlphaFold3 and DiffDock in binding-site identification. They report generating AlphaFold3 structures for targets lacking experimental models, followed by Rosetta refinement, and describe an AlphaFold3 FADS1 model.",
        "The study assigns other docking and refinement steps to their own programs. The AlphaFold role is one part of the analysis.",
        (19, 26),
    ),
    "P001": (
        "original modeling reported",
        "Multimer",
        "Interpret the chaperone interactions observed during translation",
        "The results and multiple figures credit AlphaFold models for structural comparisons involving the nascent polypeptide-associated complex. The article explicitly names multimer modeling.",
        "Multimer is the named model type. The paper does not give a numbered software release in the cited passages.",
        (15, 21),
    ),
    "P028": (
        "original predictions",
        "2 and 3",
        "Model apolipoprotein B100 and assess a possible protein complex",
        "The authors distinguish AlphaFold2 structure predictions for apoB100 from an AlphaFold3 server analysis of a potential complex. The methods identify ColabFold for the earlier prediction workflow.",
        "Paragraph 3 provides background. The results and methods give separate evidence of study use for the two generations.",
        (3, 5, 7, 10, 11, 14, 15, 22, 23, 24, 26),
    ),
    "P029": (
        "original modeling reported",
        "3",
        "Assess a proposed interaction in a mitochondrial stress study",
        "The authors attribute their structural interaction model to AlphaFold3 in the results and Figure 5d.",
        "The source reports a model-based interpretation alongside the study's other experimental observations.",
        (27,),
    ),
    "P057": (
        "original predictions",
        "3",
        "Compare models with experimental structural observations",
        "The virology study explicitly reports using AlphaFold 3. The article and figure captions use the abbreviation AF3.",
        "This record credits structural modeling at the study level.",
        (20, 21, 27),
    ),
    "P201": (
        "prediction used; origin unspecified",
        None,
        "Interpret DNM3 protein isoforms in a population splicing analysis",
        "The authors use AlphaFold predictions to interpret a DNM3 exon-skipping event and report little apparent structural impact.",
        "The article gives no AlphaFold generation or acquisition route. Its structural interpretation is distinct from its sQTL mapping.",
        (29,),
    ),
    "P091": (
        "prediction reported in caption",
        "2",
        "Interpret a structural comparison in an FGFR kinase study",
        "Extended Data Fig. 4 explicitly attributes a structure prediction to AlphaFold2.",
        "The attribution is in the figure caption. It identifies the predictor generation but no software build or source coordinate archive.",
        (),
    ),
    "P218": (
        "prediction reported in caption",
        None,
        "Illustrate the predicted helical structure of SNAPIN",
        "Figure 1 identifies a helical SNAPIN structure generated with AlphaFold and displays model confidence by residue.",
        "The caption does not establish the predictor release or whether the authors downloaded the model.",
        (),
    ),
    "P022": (
        "background only",
        None,
        "Contextual comparison with protein structure prediction",
        "The abstract mentions AlphaFold while explaining how RNA conformers motivate a different prediction problem.",
        "The abstract supplies no evidence that the researchers used AlphaFold in their RNA conformer workflow.",
        (),
    ),
    "P157": (
        "reference titles only",
        None,
        "Discuss a possible future use of folding features",
        "The discussion cites two AlphaFold references when proposing that future pQTL work could integrate effects on folding. The authors do not report using AlphaFold in this study.",
        "The two cited titles contain the program name. The narrative discusses future work.",
        (),
    ),
    "P017": (
        "separate ColabFold observation",
        None,
        "Predict structures for a catalogue of uncultivated taxa",
        "The authors explicitly report running ColabFold for their representative protein families. Both a results and a methods passage identify the service.",
        "The authors cite an AlphaFold database paper to support interpretation of prediction confidence. They do not name an AlphaFold backend or edition for their ColabFold runs.",
        (15, 71),
    ),
}


COLAB = re.compile(r"colab[\s_-]*fold", re.I)
COLAB_ROLES = {
    "P017": (
        (15, 71),
        71,
        None,
        "Predict structures for previously uncharacterized protein families",
        "The authors used ColabFold to predict structures for representative proteins from their FESNov families.",
        "The article names ColabFold and reports incomplete predictions. It does not identify the wrapper version or a specific AlphaFold backend.",
    ),
    "P026": (
        (53,),
        53,
        "1.5.2",
        "Compare computational structural models in a bacterial defence study",
        "A comparative analysis in the paper explicitly used ColabFold v1.5.2.",
        "The paper separately attributes other predictions to AlphaFold2 and AlphaFold3. The ColabFold version applies to the comparative analysis.",
    ),
    "P028": (
        (22,),
        22,
        None,
        "Generate AlphaFold2 models of apolipoprotein B100 through ColabFold",
        "The methods state that ColabFold provided the AlphaFold2 implementation used in the apoB100 structure analysis.",
        "The article identifies the backend generation. It reports no ColabFold release number and separately describes use of the AlphaFold3 server.",
    ),
    "P232": (
        (25,),
        25,
        "1.5.5",
        "Use a ColabFold workflow for JAG1 structural predictions",
        "The authors specify ColabFold v1.5.5 with MMseqs2 for AlphaFold2 modeling involving JAG1 and for predicted template modeling scores.",
        "ColabFold is the cited workflow. MMseqs2 supplies sequence search and AlphaFold2 supplies the prediction model.",
    ),
    "P052": (
        (),
        None,
        None,
        "Cite the ColabFold paper for an AlphaFold2 model input",
        "The structural comparison cites the ColabFold paper as the source reference for AlphaFold2 predictions.",
        "The authors do not identify a ColabFold run or wrapper version for that comparison.",
    ),
}


def colab_record(paper, root, body):
    pid = paper["paper_id"]
    indexes, primary, version, role, summary, scope = COLAB_ROLES[pid]
    named = []
    for row in body:
        match = COLAB.search(row["match_text"])
        if match:
            named.append(
                dict(
                    paragraph_index=row["paragraph_index"],
                    matched_text=match[0],
                    section="Article body"
                    if pid in BROAD_SECTION_LABELS
                    else row["section"],
                    paragraph_sha256=sha(row["text"].encode()),
                )
            )
    require(
        tuple(a["paragraph_index"] for a in named) == indexes,
        f"ColabFold body source differs for {pid}",
    )
    citations = [r for r in root.findall(".//ref") if COLAB.search(matching_words(r))]
    cited = {r.get("id") for r in citations}
    citation_anchors = []
    by_text = {r["text"]: r for r in body}
    for node in root.findall(".//body//p"):
        refs = sorted(
            {x.get("rid") for x in node.findall(".//xref") if x.get("rid") in cited}
        )
        if refs:
            row = by_text.get(words(node))
            if row is not None:
                citation_anchors.append(
                    dict(
                        paragraph_index=row["paragraph_index"],
                        cited_ids=refs,
                        paragraph_sha256=sha(row["text"].encode()),
                    )
                )
    if pid == "P052":
        require(
            [(a["paragraph_index"], a["cited_ids"]) for a in citation_anchors]
            == [(25, ["CR42"])],
            "ColabFold reference context changed in P052",
        )
    return dict(
        pmcid=paper["pmcid"],
        doi=paper["doi"],
        xml_sha256=paper["xml_sha256"],
        review_disposition="model-source-citation" if primary is None else "direct",
        role=role,
        use_summary=summary,
        scope=scope,
        version_reported=version,
        primary_paragraph_index=primary,
        named_paragraphs=named,
        citation_context_anchors=citation_anchors,
        bibliography_mentions=[
            dict(xml_id=r.get("id"), text_sha256=sha(words(r).encode()))
            for r in citations
        ],
    )


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def anchor(raw_text, match_text):
    m = TERM.search(match_text)
    return {"paragraph_sha256": sha(raw_text.encode()), "matched_text": m[0]}


def evaluate(cache):
    packed = COHORT.read_bytes()
    raw = gzip.decompress(packed)
    require(
        sha(packed) == BASELINE_SHA and sha(raw) == BASELINE_RAW_SHA,
        "Frozen cohort changed",
    )
    papers = json.loads(raw)
    require(
        len(papers) == len({p["paper_id"] for p in papers}) == 250,
        "Frozen cohort denominator differs",
    )
    census = {
        k: []
        for k in (
            "body",
            "caption",
            "abstract",
            "table",
            "body_related_without_literal_name",
            "bibliography_without_literal_narrative_name",
        )
    }
    records = {}
    colab_records = {}
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(xml) == paper["xml_sha256"], f"Frozen XML changed for {pid}")
        root = ET.fromstring(xml)
        body = paragraphs(root)
        if COLAB.search(xml.decode("utf-8")):
            require(
                pid in COLAB_ROLES, f"New ColabFold source requires review in {pid}"
            )
            colab_records[pid] = colab_record(paper, root, body)
        figs = [
            (f, f.find("caption"))
            for f in root.findall(".//fig")
            if f.find("caption") is not None
        ]
        abstracts = root.findall(".//abstract")
        texts = {
            "body": [r["match_text"] for r in body],
            "caption": [matching_words(c) for _, c in figs],
            "abstract": [matching_words(a) for a in abstracts],
            "table": [matching_words(t) for t in root.findall(".//table-wrap")],
        }
        for kind, passages in texts.items():
            if any(NAME.search(s) for s in passages):
                census[kind].append(pid)
        if pid not in census["body"] and any(RELATED.search(s) for s in texts["body"]):
            census["body_related_without_literal_name"].append(pid)
        cited = [r for r in root.findall(".//ref") if NAME.search(matching_words(r))]
        if cited and all(pid not in census[k] for k in texts):
            census["bibliography_without_literal_narrative_name"].append(pid)
        if pid not in ROLES:
            continue
        category, version, role, summary, scope, indexes = ROLES[pid]
        named = [
            dict(
                paragraph_index=r["paragraph_index"],
                section=(
                    "Article body" if pid in BROAD_SECTION_LABELS else r["section"]
                ),
                **anchor(r["text"], r["match_text"]),
            )
            for r in body
            if TERM.search(r["match_text"])
        ]
        require(
            tuple(r["paragraph_index"] for r in named) == indexes,
            f"Named body anchors changed for {pid}",
        )
        fig_anchors = [
            dict(
                xml_id=f.get("id"),
                label=words(f.find("label")),
                **anchor(words(c), matching_words(c)),
            )
            for f, c in figs
            if TERM.search(matching_words(c))
        ]
        abs_anchors = [
            dict(xml_id=a.get("id"), **anchor(words(a), matching_words(a)))
            for a in abstracts
            if TERM.search(matching_words(a))
        ]
        refs = [
            dict(xml_id=r.get("id"), text_sha256=sha(words(r).encode()))
            for r in root.findall(".//ref")
            if TERM.search(matching_words(r))
        ]
        citation_contexts = []
        if pid in {"P017", "P157"}:
            ref_ids = {r.get("id") for r in cited}
            rows_by_text = {r["text"]: r for r in body}
            for para in root.findall(".//body//p"):
                ids = sorted(
                    {
                        x.get("rid")
                        for x in para.findall(".//xref")
                        if x.get("rid") in ref_ids
                    }
                )
                row = rows_by_text.get(words(para))
                if ids and row:
                    citation_contexts.append(
                        dict(
                            paragraph_index=row["paragraph_index"],
                            section=row["section"],
                            paragraph_sha256=sha(row["text"].encode()),
                            cited_ids=ids,
                        )
                    )
            expected_cites = {
                "P017": [(71, ["CR80"])],
                "P157": [(35, ["CR58", "CR59"])],
            }
            require(
                [(c["paragraph_index"], c["cited_ids"]) for c in citation_contexts]
                == expected_cites[pid],
                f"Citation context changed for {pid}",
            )
        records[pid] = dict(
            pmcid=paper["pmcid"],
            doi=paper["doi"],
            title=paper["title"],
            xml_sha256=paper["xml_sha256"],
            review_disposition="context-only" if pid in {"P022", "P157"} else "direct",
            attributed_tool="colabfold" if pid == "P017" else "alphafold",
            use_type=category,
            version_reported=version,
            role=role,
            use_summary=summary,
            scope=scope,
            named_paragraphs=named,
            figure_caption_anchors=fig_anchors,
            abstract_anchors=abs_anchors,
            bibliography_mentions=refs,
            citation_context_anchors=citation_contexts,
        )
    require(set(colab_records) == set(COLAB_ROLES), "ColabFold full XML census changed")
    expected_body = set(EXISTING) | set(MISSING_BODY) | PRIOR_REVIEWS
    require(set(census["body"]) == expected_body, "Named body census changed")
    require(
        set(census["caption"]) - expected_body == set(MISSING_CAPTION),
        "Caption-only census changed",
    )
    require(
        set(census["abstract"]) - expected_body == {"P022"},
        "Abstract-only census changed",
    )
    require(
        not set(census["table"]) - expected_body - set(MISSING_CAPTION),
        "Unexpected table-only name",
    )
    require(
        set(census["body_related_without_literal_name"]) == {"P017"},
        "Related-name census changed",
    )
    require(
        set(census["bibliography_without_literal_narrative_name"]) == {"P017", "P157"},
        "Bibliography-only census changed",
    )
    return {
        "cohort_papers": len(papers),
        "frozen_cohort_sha256": BASELINE_RAW_SHA,
        "existing_observations_reviewed": list(EXISTING),
        "additional_body_uses": list(MISSING_BODY),
        "additional_caption_uses": list(MISSING_CAPTION),
        "background_only": ["P022", "P157"],
        "separate_colabfold_use_without_named_backend": ["P017"],
        "previously_reviewed_alphafold_papers": sorted(PRIOR_REVIEWS),
        "corpus_name_census": census,
        "scope": "Searches cite-stripped catalog body paragraphs, full figure captions, abstracts and table wrappers in 250 original article XMLs. Bibliography entries provide attribution context only. Separate supplements and linked materials fall outside this census.",
        "records": records,
        "colabfold_records": colab_records,
    }


def guide(report):
    lines = [
        "# AlphaFold use in the frozen 250-paper review",
        "",
        "Ten existing AlphaFold observations have primary-source support. The same 250 articles contain five additional body-text uses and two uses attributed only in figure captions. An abstract mention and a discussion of future work are contextual. A separate paper reports running ColabFold without naming its backend.",
        "",
        "The review anchors each observation to the article XML and its original paragraph index or figure ID. It records model provenance when the authors identify it. A database entry, a prediction produced in the study and an unspecified predicted model are different levels of attribution. [Machine-readable source review](SOURCE-ROLES.json)",
        "",
    ]
    for heading, ids in [
        ("Ten existing AlphaFold observations", EXISTING),
        ("Five additional body-text uses", MISSING_BODY),
        ("Two additional figure-caption uses", MISSING_CAPTION),
        ("Context and related software", ("P022", "P157", "P017")),
    ]:
        lines.extend([f"## {heading}", ""])
        for pid in ids:
            r = report["records"][pid]
            body = ", ".join(str(a["paragraph_index"]) for a in r["named_paragraphs"])
            figures = ", ".join(a["label"] for a in r["figure_caption_anchors"])
            locators = [
                s
                for s in (
                    "article paragraphs " + body if body else None,
                    figures or None,
                    "abstract" if r["abstract_anchors"] else None,
                    "citation context in paragraph "
                    + ", ".join(
                        str(c["paragraph_index"]) for c in r["citation_context_anchors"]
                    )
                    if r["citation_context_anchors"]
                    else None,
                )
                if s
            ]
            lines.extend(
                [
                    f"**{pid} · {r['role']}.** {r['use_summary']} {r['scope']} Evidence is in {', '.join(locators)}. [Original article](https://doi.org/{r['doi']})",
                    "",
                ]
            )
    lines.extend(
        [
            "## Four direct ColabFold uses",
            "",
            "The full XML census, including references and links, identified five papers mentioning ColabFold. Four identify its use. In the fifth, P052, the relevant passage cites the software paper for an AlphaFold2 model input.",
            "",
        ]
    )
    for pid, record in report["colabfold_records"].items():
        locator = record["primary_paragraph_index"]
        if locator is not None:
            lines.extend(
                [
                    f"**{pid}.** {record['use_summary']} {record['scope']} See article paragraph {locator}. [Original article](https://doi.org/{record['doi']})",
                    "",
                ]
            )
    lines.extend(
        [
            "## Coverage and replay",
            "",
            "The frozen cohort contains 250 distinct papers. The canonical AlphaFold name occurs in the catalog's body paragraphs for 20 papers, including five already reviewed separately. Searching abstracts, figure captions and tables identifies the additional observations above. Matching bibliography titles provide supporting locators only. The census does not inspect separate supplement files. Related names and AF2/AF3 abbreviations qualify an attribution only when the article identifies the software.",
            "",
            "With the project's frozen XML cache, the command below verifies all 250 source fingerprints and independently regenerates the machine-readable review and this guide in memory. The default compares both artifacts to their saved bytes.",
            "",
            "```sh",
            'python tools/literature/alphafold_remaining_sources.py --xml-cache "$FROZEN_XML_CACHE"',
            "```",
            "",
        ]
    )
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument(
        "--write",
        action="store_true",
        help="Write the two project-owned source review artifacts.",
    )
    args = parser.parse_args()
    report = evaluate(args.xml_cache)
    artifacts = {
        "SOURCE-ROLES.json": json.dumps(report, indent=2, ensure_ascii=False) + "\n",
        "README.md": guide(report),
    }
    if args.write:
        DOCS.mkdir(exist_ok=True)
    for name, content in artifacts.items():
        dest = DOCS / name
        if args.write:
            with dest.open("wb") as f:
                f.write(content.encode())
        require(
            dest.read_bytes() == content.encode(), f"Review artifact differs: {name}"
        )
    print(
        "Verified 250 XMLs, ten existing observations, seven additional AlphaFold uses, four direct ColabFold uses and the separate contextual records."
    )


if __name__ == "__main__":
    main()
