"""Compare the public GLOBETROTTER chromosome-22 painting archive with the upstream default CPv2 example."""

import argparse
import gzip
import json
import re
from pathlib import Path

from original_build_chromopainter import sha
from original_chromopainter_compare import axes


COMMIT = "c9a8bab6ade623c6cbfb98f79c541fefb3e9a185"
DEPOSIT = "BrahuiYorubaSimulationChrom22.samples.out.gz"
DIGEST = "d03f2960e8077f2ae9c396ce88297d1427a65b47b05b746eebdbd2716d63eb49"


def summarize(stream, recipients, donor_haplotypes, snps):
    header = next(stream)
    assert "EM_iter = 0 " in header and "nsamples = 10," in header
    number = re.search(r"N_e_start = ([0-9.]+)", header)
    assert number
    seen, transitions, entries, count = set(), 0, 0, 0
    for recipient in recipients:
        for h in (1, 2):
            assert next(stream).split() == ["HAP", str(h), recipient]
            for s in range(1, 11):
                sample, *donors = map(int, next(stream).split())
                assert sample == s and len(donors) == snps
                seen.update(donors)
                transitions += sum(left != right for left, right in zip(donors, donors[1:]))
                count += 1
                entries += len(donors)
    assert not stream.read().strip() and seen.issubset(donor_haplotypes)
    return dict(recipients=len(recipients), sampled_paths=count, SNPs_per_path=snps,
                donor_states=entries, distinct_observed_donor_codes=len(seen),
                minimum_donor_code=min(seen), maximum_donor_code=max(seen),
                consecutive_marker_donor_code_changes=transitions,
                changes_per_sampled_path=transitions / count, header_switch_parameter=float(number.group(1)),
                header_indicates_division_by_donor_haplotypes="divided by number of donor haplotypes" in header)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--examples", type=Path, required=True)
    p.add_argument("--published-inputs", type=Path, required=True,
                   help="GLOBETROTTER's original example directory with the population ID file and chromosome-22 map")
    p.add_argument("--published", type=Path, required=True)
    p.add_argument("--fresh-default", type=Path, required=True, help="Original paint.samples.out")
    p.add_argument("--fresh-em", type=Path, required=True, help="Original default paint.EMprobs.out")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    assert a.published.stat().st_size == 382387 and sha(a.published) == DIGEST
    _, recipients, _, donors, snps, _ = axes(a.examples)
    for name in ("BrahuiYorubaSimulationChrom22.recomrates", "BrahuiYorubaSimulation.idfile.txt"):
        assert sha(a.published_inputs / name) == sha(a.examples / name)
    with gzip.open(a.published, "rt") as stream:
        deposit = summarize(stream, recipients, donors, snps)
    with a.fresh_default.open() as stream:
        current = summarize(stream, recipients, donors, snps)
    em = [line.split() for line in a.fresh_em.read_text().splitlines() if line.startswith("0 ")]
    assert len(em) == len(recipients)
    observed_ne = set(float(row[-2]) for row in em)
    assert len(observed_ne) == 1
    current["observed_switch_parameter_in_all_em_records"] = observed_ne.pop()
    result = dict(status="PASS", published_url=f"https://raw.githubusercontent.com/hellenthal-group-UCL/GLOBETROTTER/{COMMIT}/example/{DEPOSIT}",
                  published_bytes=a.published.stat().st_size, published_sha256=DIGEST,
                  source_map_and_id_matches="The two repositories distribute byte-identical map and individual labels. Exact participant/marker axes, recipient and haplotype order and all donor-code bounds were verified.",
                  published=deposit, direct=current,
                  scope="The deposited painting specifies its own switch parameter and internal historical genotype-file path. The fresh default uses its installed original implementation and a different switch parameter. Each samples random paths; differences in switch counts do not identify a causal effect or measure a matching fixed-seed replay.")
    with a.out.open("x") as stream:
        stream.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
