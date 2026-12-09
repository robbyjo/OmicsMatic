"""Prepare human chromosome 22 controls with known retained and discordant alleles."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from germline2.ceu_panel import checksum, interpolate, read_map, read_panel


BITS = 128
TRACT = (6656, 13376)
BAND = (8192, 11776)
PROFILES = {"clean": (0, False), "heterozygous2": (2, False),
            "opposing2": (2, True), "opposing10": (10, True), "opposing11": (11, True)}
PEOPLE = ("donor", "target", "background3", "background4")


def edit_sites(records, count):
    """Select donor-homozygous SNPs distributed across each internal slice."""
    sites = set()
    if count:
        for start in range(*BAND, BITS):
            eligible = [i for i in range(start, start + BITS) if records[i][4][0] == records[i][4][1]]
            if len(eligible) < count:
                raise ValueError("Too few eligible SNPs in a slice")
            sites.update(eligible[(2 * k + 1) * len(eligible) // (2 * count)] for k in range(count))
    if len(sites) != count * ((BAND[1] - BAND[0]) // BITS):
        raise ValueError("Duplicate or missing control edits")
    return sites


def write_profile(records, path, count, opposing):
    sites = edit_sites(records, count)
    alleles = [[] for _ in PEOPLE]
    band = []
    hamming = [0, 0, 0, 0]
    ibs0 = 0
    for i, (_, _, ref, alt, original) in enumerate(records):
        gt = bytearray(original[:8])
        if TRACT[0] <= i < TRACT[1]:
            gt[2] = gt[0]
        if i in sites:
            gt[2] = 1 - gt[0]
            gt[3] = gt[2] if opposing else gt[0]
        if BAND[0] <= i < BAND[1]:
            for k in range(4):
                hamming[k] += int(gt[k // 2] != gt[2 + k % 2])
            ibs0 += int(gt[0] == gt[1] and gt[2] == gt[3] and gt[0] != gt[2])
            if (i + 1) % BITS == 0:
                if hamming[0] != count or ibs0 != (count if opposing else 0):
                    raise ValueError("Constructed genotypes differ from the requested discordance")
                band.append({"slice_start_index": i + 1 - BITS, "copied_haplotype_mismatches": hamming[0],
                             "fewest_pairwise_haplotype_mismatches": min(hamming), "opposing_homozygotes": ibs0})
                hamming = [0, 0, 0, 0]
                ibs0 = 0
        for n, sample in enumerate(alleles):
            sample.extend((ref, alt)[v] for v in gt[2*n:2*n+2])
    with path.open("x") as out:
        for n, (ident, tokens) in enumerate(zip(PEOPLE, alleles)):
            out.write(" ".join([f"F{n + 1}", ident, "0", "0", "0", "-9", *tokens]) + "\n")
    return {"ped_sha256": checksum(path), "edited_sites": len(sites), "slice_checks": band}


def prepare(refs, out):
    out.mkdir()
    samples, records = read_panel(refs / "ceu-array.vcf.gz")
    map_bp, map_cm = read_map(refs / "ceu.map")
    marker_bp = [r[0] for r in records]
    cm = [interpolate(pos, map_bp, map_cm) for pos in marker_bp]
    if marker_bp != sorted(marker_bp) or len(set(marker_bp)) != len(records) or cm != sorted(cm):
        raise ValueError("Unexpected CEU marker or map ordering")
    map_path = out / "chr22.map"
    with map_path.open("x") as stream:
        for (bp, _, _, _, _), distance in zip(records, cm):
            stream.write(f"22 chr22_{bp} {distance:.12f} {bp}\n")
    profiles = {name: write_profile(records, out / (name + ".ped"), count, opposing)
                for name, (count, opposing) in PROFILES.items()}
    def span(pair):
        start, stop = pair
        return {"start_index": start, "stop_index_exclusive": stop, "markers": stop - start,
                "start_bp": marker_bp[start], "end_bp": marker_bp[stop-1],
                "start_cm": cm[start], "end_cm": cm[stop-1], "length_cm": cm[stop-1] - cm[start]}
    return {"source_samples": dict(zip(PEOPLE, samples[:len(PEOPLE)])), "markers": len(records),
            "bits": BITS, "known_copied_tract": span(TRACT), "error_band": span(BAND),
            "vcf_sha256": checksum(refs / "ceu-array.vcf.gz"), "reference_map_sha256": checksum(refs / "ceu.map"),
            "map_sha256": checksum(map_path), "profiles": profiles}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("references", type=Path)
    parser.add_argument("panels", type=Path)
    args = parser.parse_args()
    data = prepare(args.references, args.panels)
    with (args.panels / "inputs.json").open("x") as output:
        json.dump(data, output, indent=2)
        output.write("\n")
