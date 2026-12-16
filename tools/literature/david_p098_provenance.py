"""Check the dating of one released P098 GO term using NIH and EMBL-EBI public histories."""
import argparse
import csv
import hashlib
import html
import json
import re
from pathlib import Path
from urllib.request import Request, urlopen


SOURCES = {
    "NIH-retired-knowledgebase.html": "https://davidbioinformatics.nih.gov/documentation/tools/kbUpdate.html",
    "QuickGO-GO0140694-history.json": "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/GO%3A0140694/history",
    "OLS-GO0140694.json": "https://www.ebi.ac.uk/ols4/api/ontologies/go/terms/http%253A%252F%252Fpurl.obolibrary.org%252Fobo%252FGO_0140694",
}


def audit(terms, references, output, fetch=False):
    references.mkdir(parents=True, exist_ok=True)
    source = {}
    for name, url in SOURCES.items():
        path = references / name
        if fetch:
            accept = "text/html" if name.endswith(".html") else "application/json"
            with urlopen(Request(url, headers={"Accept": accept, "User-Agent": "OmicsMatic source verification"}),
                         timeout=60) as response, path.open("xb") as dst:
                dst.write(response.read())
        b = path.read_bytes()
        source[name] = {"url": url, "bytes": len(b), "sha256": hashlib.sha256(b).hexdigest()}
    kb = (references / "NIH-retired-knowledgebase.html").read_text(encoding="utf-8")
    kb_text = " ".join(html.unescape(re.sub("<[^>]+>", " ", kb)).split())
    assert "GENE ONTOLOGY Apr 2016 May 2016" in kb_text
    with terms.open(encoding="utf-8") as f:
        selected = [r for r in csv.DictReader(f, delimiter="\t") if r["Term"].startswith("GO:0140694~")]
    assert len(selected) == 1
    go = json.loads((references / "QuickGO-GO0140694-history.json").read_text(encoding="utf-8"))
    changes = [change for record in go["results"] for change in record["history"]
               if change["action"] == "Added" and change["category"] == "TERM"]
    ols = json.loads((references / "OLS-GO0140694.json").read_text(encoding="utf-8"))
    created = ols["annotation"]["creation date"][0]
    assert ols["obo_id"] == "GO:0140694" and len(changes) == 1
    assert created.startswith("2021-08-09") and changes[0]["timestamp"] == "2021-08-13"
    report = {"study": "P098", "paper_reported_version": "6.8", "term": selected[0]["Term"],
              "table_6_row": int(selected[0]["sheet_row"]), "cluster": int(selected[0]["cluster"]),
              "retired_6_8_go_source_month": "2016-04", "retired_6_8_david_update_month": "2016-05",
              "go_ontology_creation_time": created, "quickgo_first_added_term": changes[0]["timestamp"],
              "finding": "The released table contains an identifier created after the documented retired 6.8 Gene Ontology snapshot. The exact annotation release and any later processing of the table remain unknown.",
              "sources": source}
    with output.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("terms", type=Path)
    parser.add_argument("references", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fetch", action="store_true", help="Download public ontology metadata for one GO ID")
    args = parser.parse_args()
    audit(args.terms, args.references, args.output, args.fetch)
