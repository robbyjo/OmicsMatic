"""Compare Figure 1e–h captions with strict-confidence bead counts from the published per-puck arrays."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET


def compare(jats, atlas):
    xml = gzip.decompress(jats.read_bytes())
    if hashlib.sha256(xml).hexdigest() != "d8fcd4d6b75d84050aeb06ece62bd18c715d5a71b2e5cd291bb5e75afcd05fa6":
        raise ValueError("Unexpected P055 publication XML.")
    root = ET.fromstring(xml)
    figure = next(el for el in root.iter("fig") if el.get("id") == "Fig1")
    text = " ".join("".join(figure.itertext()).split())
    if not re.search(r"confidence value\s*>\s*0\.3", text):
        raise ValueError("Figure 1 confidence criterion missing.")
    counts = json.loads(atlas.read_bytes())["figure_1e_to_h"]
    shared = None
    results = {}
    words = {"two": 2, "six": 6}
    for name, data in counts.items():
        found = re.search(re.escape(name) + r"\s*\([efgh],\s*([\w,]+) arrays, ([\d,]+) confident beads total\)", text)
        if not found:
            raise ValueError("Missing Figure 1 caption: " + name)
        count, beads = found.groups()
        target = (words[count] if count in words else int(count.replace(",", "")), int(beads.replace(",", "")))
        if target != (data["caption_arrays"], data["caption_beads"]):
            raise ValueError("Figure caption differs from the comparison inputs.")
        array_counts = list(data["by_array"].values())
        def retained(minimum):
            keep = [n for n in array_counts if n >= minimum]
            return len(keep), sum(keep)
        possibilities = {t for t in range(1, max(array_counts) + 1) if retained(t) == target}
        shared = possibilities if shared is None else shared & possibilities
        results[name] = dict(caption_arrays=target[0], caption_beads=target[1],
                             all_arrays=retained(1)[0], all_beads=retained(1)[1],
                             arrays_at_least_ten=retained(10)[0], beads_at_least_ten=retained(10)[1],
                             matching_array_minima=sorted(possibilities))
    return dict(paper="P055", doi="10.1038/s41586-023-06818-7", figure="1e–h", confidence="strictly greater than 0.3",
                source_xml_sha256=hashlib.sha256(xml).hexdigest(), four_examples=results,
                shared_matching_array_minima=sorted(shared),
                interpretation="Screened whole-number lower bounds on the number of confident beads per cell type per array. Multiple cutoffs reproduce all eight published numbers. The caption specifies the confidence criterion and does not specify this array restriction.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jats_gz", type=Path)
    p.add_argument("atlas_receipt", type=Path)
    p.add_argument("receipt", type=Path)
    args = p.parse_args()
    if args.receipt.exists():
        p.error("Choose a new receipt.")
    record = compare(args.jats_gz, args.atlas_receipt)
    with args.receipt.open("x") as f:
        json.dump(record, f, indent=2)
        f.write("\n")
