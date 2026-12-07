"""Compare complete seeded BEAST 2.6.x runs on the historical public primate tutorial."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET


SEEDS = (73040, 73041)
VERSIONS = ("2.6.0", "2.6.7")
XML_SHA = "5278e8b6be0cb8733ac07e0cf7bbe857c36a7452c7f89a8da5440363a70ba89f"


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def alignment(directory):
    xml = directory/"xml/Primates.xml"
    assert sha(xml) == XML_SHA
    root = ET.parse(xml).getroot()
    sequences = {s.get("taxon"): "".join(s.get("value").split()).upper() for s in root.iter("sequence")}
    nexus = re.sub(r"\[[^]]*]", "", (directory/"data/primate-mtDNA.nex").read_text(), flags=re.S)
    matrix = re.search(r"\bmatrix\b(.*?);", nexus, re.I | re.S).group(1)
    original = defaultdict(str)
    for line in matrix.splitlines():
        if line.strip():
            name, seq = line.split()
            original[name] += seq.upper()
    reference = next(iter(original.values()))
    decoded = {name: "".join(ref if base == "." else base for ref,base in zip(reference,seq,strict=True))
               for name,seq in original.items()}
    assert decoded == sequences and set(map(len, decoded.values())) == {898} and len(decoded) == 12
    assert root.find("run").get("chainLength") == "1000000"
    return dict(tutorial_commit="816c32c66ee2ff7e18f0cf6bb93f4a657a9cc72e", xml_sha256=XML_SHA,
                xml_model_requirement=root.get("required"), taxa=len(decoded), sites=len(reference),
                nexus_and_xml_characters_compared=sum(map(len, decoded.values())), chain_length=1000000,
                trace_every=200, tree_every=1000, burnin_rule="Remove floor(0.10 * logged records), separately for traces and trees.",
                partitions={el.get("id"):el.get("filter") for el in root.iter() if el.get("filter")})


def tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def trace(path):
    with path.open() as stream:
        lines = (line.strip() for line in stream if line.strip() and not line.startswith("#"))
        head = next(lines).split("\t")
        vals = [tuple(map(float, v.split("\t"))) for v in lines]
    assert len(vals) == 5001 and all(len(v) == len(head) == 26 for v in vals)
    assert all(math.isfinite(x) for row in vals for x in row)
    assert all(row[0] == i * 200 for i, row in enumerate(vals))
    return head, vals


def analyze(location, summary):
    summary.mkdir()
    script = Path(__file__).with_name("compare_posterior.R")
    subprocess.run(["Rscript", "--vanilla", str(script), str(location/"primate-mtDNA.log"),
                    str(location/"primate-mtDNA.trees"), str(summary)], check=True)
    record, = tsv(summary/"checks.tsv")
    for k in ("max_tree_root_vs_trace","max_human_pan_mrca_vs_trace","maximum_root_to_tip_length_range",
              "max_posterior_minus_prior_plus_likelihood","max_likelihood_minus_partitions"):
        record[k] = float(record[k])
        assert record[k] < 1e-9
    for k in ("trees","binary_edges","retained_trace_rows","retained_tree_rows"):
        record[k] = int(record[k])
    post = {r["variable"]: {k:float(v) for k,v in r.items() if k != "variable"}
            for r in tsv(summary/"posterior.tsv")}
    clades = {r["clade"]: float(r["probability"]) for r in tsv(summary/"clades.tsv")}
    return record, post, clades


def compare_posterior(first, other):
    _, a, c = first
    _, b, d = other
    assert a.keys() == b.keys()
    differences = {name: abs(a[name]["mean"]-b[name]["mean"]) /
                   math.hypot(a[name]["mean_mcse"], b[name]["mean_mcse"]) for name in a}
    distances = {key:abs(c.get(key,0)-d.get(key,0)) for key in c.keys()|d.keys()}
    return dict(parameters=len(a), maximum_absolute_mean_difference_in_combined_MCSE=max(differences.values()),
                largest_standardized_difference_parameter=max(differences,key=differences.get),
                central_95_intervals_overlapping=sum(max(a[k]["p025"],b[k]["p025"])<=
                    min(a[k]["p975"],b[k]["p975"]) for k in a), distinct_clades_compared=len(distances),
                maximum_clade_frequency_difference=max(distances.values()))


def sampled(location, direct, tag, out):
    def file_pair(name):
        matches=list(location.rglob(name))
        assert len(matches) == 1, (name,matches)
        return direct/name, matches[0]
    trace_a, trace_b = file_pair("primate-mtDNA.log")
    tree_a, tree_b = file_pair("primate-mtDNA.trees")
    state_a, state_b = file_pair("run.state")
    head, a = trace(trace_a)
    head_b, b = trace(trace_b)
    assert head == head_b and a == b
    tree_states = lambda path: [int(s) for s in re.findall(r"(?im)^tree\s+STATE_(\d+)\s*=", path.read_text())]
    assert tree_states(tree_a) == tree_states(tree_b) == list(range(0,1000001,1000))
    assert sha(tree_a) == sha(tree_b)
    def state_science(path):
        # BEAST writes accepted/rejected operator instrumentation after the XML.
        read = path.read_text()
        xml = read.split("</itsabeastystatewerein>")[0] + "</itsabeastystatewerein>"
        root = ET.fromstring(xml)
        return root.get("sample"), [(c.attrib, (c.text or "").strip()) for c in root]
    assert state_science(state_a) == state_science(state_b)
    stats = analyze(tree_b.parent,out/tag)
    check, summary, clades = stats
    out_values = dict(trace_rows=len(a), trace_fields=len(head)-1, matched_trace_values=len(a)*(len(head)-1),
        tree_rows=check["trees"], retained_trace_rows=check["retained_trace_rows"], retained_tree_rows=check["retained_tree_rows"],
        trace_values_equal=True, tree_bytes_equal=True, sampled_tree_labels_equal=True,
        trace_file_bytes_equal=sha(trace_a)==sha(trace_b), state_file_bytes_equal=sha(state_a)==sha(state_b),
        final_state_variables_equal=True, tree_root_and_human_pan_ages_checked=2*check["trees"],
        independent_R=check, posterior=summary, distinct_retained_nontrivial_clades=len(clades),
        human_pan_clade_probability=clades.get("Homo_sapiens|Pan",0), trace_sha256=sha(trace_b),
        trees_sha256=sha(tree_b), final_state_sha256=sha(state_b))
    return out_values, stats


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("original_inputs","direct_root","packaged_root","jar","new_output"):
        p.add_argument(name, type=Path)
    a = p.parse_args()
    a.new_output.mkdir(parents=True, exist_ok=False)
    source = alignment(a.original_inputs)
    historical = analyze(a.original_inputs/"precooked_runs",a.new_output/"historical")
    cases = {}
    independent = {}
    for release in VERSIONS:
        cases[release] = {}
        draws = []
        for idx, seed in enumerate(SEEDS):
            tag = f"{release}-{seed}"
            direct = a.direct_root/("direct-"+release+("-second" if idx else ""))
            result, stats = sampled(a.packaged_root/tag,direct,tag,a.new_output)
            result["comparison_to_released_tutorial_posterior"] = compare_posterior(stats,historical)
            cases[release][str(seed)] = result
            draws.append(stats)
        independent[release] = compare_posterior(*draws)
    receipt = dict(status="PASS", jar_sha256=sha(a.jar), source=source,cases=cases, independent_seeds=independent,
        published_tutorial_reference=dict(ape_checks=historical[0],posterior=historical[1],
            human_pan_clade_probability=historical[2].get("Homo_sapiens|Pan",0)),
        study_P041=dict(doi="10.1038/s41586-023-06831-w",study_release="2.6.0",notes_pdf_physical_page=25,
            reported_chain_generations=30000000,reported_tree_interval=1000,reported_ESS_threshold=200,
            historical_model="Uncorrelated lognormal relaxed clock, Bayesian skyline coalescent prior and Fu et al. mitochondrial rate",
            study_posterior_or_XML_publicly_recovered=False,governed_sequences_or_trees_obtained=False,
            historical_study_run=False,public_age_markers_previously_measured=4))
    (a.new_output/"ORIGINAL-COMPARISON.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
