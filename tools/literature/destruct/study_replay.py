"""Compare scientific counts in the authors' unmodified P011 figure replay to the deposit."""
import argparse
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import platform
import tarfile
import xml.etree.ElementTree as ET

from study_counts import PREFIX, bar_layers, category_bars, location_counts


EXPECTED_VERSIONS = {"python":"3.9.19", "numpy":"1.26.4", "pandas":"2.1.4", "matplotlib":"3.9.4",
                "seaborn":"0.13.2", "pyranges":"0.0.129", "tqdm":"4.66.2", "scipy":"1.13.1",
                "pypalettes":"0.1.4", "statannotations":"0.7.2"}


class ReplayFigures:
    def __init__(self, directory):
        self.directory = directory

    def extractfile(self, member):
        return (self.directory / Path(member).name).open("rb")


def highlights(source, name, axes):
    bars, _ = bar_layers(source, name, axes)
    if len(bars) < 4:
        raise ValueError("Expected four sample totals")
    centers = [round(x, 4) for x, _ in bars[:4]]
    shaded = {round(x, 4): n for x, n in bars[4:]}
    if len(set(centers)) != 4 or not set(shaded) <= set(centers):
        raise ValueError("Unmatched highlighted bar")
    return {"totals": [n for _, n in bars[:4]], "highlighted": [shaded.get(x, 0) for x in centers]}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def quantitative_content(figures):
    f = "deletions_fragile_overlap.svg"
    with figures.extractfile(PREFIX + "figures/" + f) as reader:
        svg = ET.fromstring(reader.read())
    stars = [x.text for x in svg.iter() if x.tag.endswith("}text") and x.text in ("ns","*","**","***","****")]
    return {
        f: dict(highlights(figures, f, "axes_2"), annotations=stars),
        "num_duplications.svg": highlights(figures, "num_duplications.svg", "axes_1"),
        "deletion_locations.svg": location_counts(figures, "deletion_locations.svg")[0],
        "smalldup_locations.svg": location_counts(figures, "smalldup_locations.svg")[0],
        "sizes_by_type_nodots.svg": category_bars(figures, "sizes_by_type_nodots.svg", "axes_2",
                                                ["deletion", "duplication", "inversion"])[0],
        "sizes_by_chrom_nodots.svg": {
            kind: category_bars(figures, "sizes_by_chrom_nodots.svg", axis, ["6","8","13"])[0]
            for kind, axis in [("deletion","axes_3"), ("duplication","axes_4")]
        }
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("replay_directory", type=Path, help="Original data/, scripts/, and regenerated figures/")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    tested = {"python":platform.python_version()}
    tested.update({name:version(name) for name in EXPECTED_VERSIONS if name != "python"})
    if tested != EXPECTED_VERSIONS:
        raise ValueError("Run this comparison in the published study environment")
    inputs, products = {}, {}
    with tarfile.open(args.archive, "r:gz") as release:
        replay = ReplayFigures(args.replay_directory / "figures")
        for member in release:
            path = Path(member.name).relative_to(PREFIX.rstrip("/"))
            if not member.isfile():
                continue
            if path.parts[0] in {"data", "scripts"}:
                source = release.extractfile(member).read()
                if source != (args.replay_directory / path).read_bytes():
                    raise ValueError("Source bytes changed: " + str(path))
                inputs[path.as_posix()] = digest(source)
            elif path.parts[0] == "figures":
                output = (args.replay_directory / path).read_bytes()
                if not output:
                    raise ValueError("Empty replay figure")
                products[path.name] = {"deposited_sha256":digest(release.extractfile(member).read()),
                                       "replay_sha256":digest(output)}
        before = quantitative_content(release)
        after = quantitative_content(replay)
    if before != after or len(inputs) != 5 or len(products) != 7:
        raise ValueError("Original and regenerated figure contents differ")
    if sorted(after["deletions_fragile_overlap.svg"]["annotations"]) != ["***","****","ns"]:
        raise ValueError("Unexpected deletion-overlap significance annotations")
    result = dict(study="P011", status="PASS", environment=tested, archive_sha256=digest(args.archive.read_bytes()),
                  input_sha256=inputs, products=products, matched_svg_quantities=after,
                  pdf_comparison="PDF produced; the parallel SVG supplies the quantitative check")
    with args.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
