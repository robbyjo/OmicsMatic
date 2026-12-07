"""Verify the two complete UCL population-painting examples against original inputs and a packaged replay."""

import argparse
import collections
import gzip
import json
import math
from pathlib import Path

from original_build_chromopainter import COMMIT, sha
from reference_chromopainter import original_inputs


MATRICES = ("priorprobs", "chunkcounts", "chunklengths", "mutationprobs", "regionchunkcounts",
            "regionsquaredchunkcounts")


def rows(path):
    with path.open() as stream:
        return [line.split() for line in stream if line.strip()]


def axes(example):
    original_inputs(example)
    ids = rows(example / "BrahuiYorubaSimulation.idfile.txt")
    design = rows(example / "BrahuiYorubaSimulation.poplist.txt")
    donors = [x[0] for x in design if x[1] == "D"]
    recipient_groups = {x[0] for x in design if x[1] == "R"}
    recipients = [name for name, group, include in ids if include == "1" and group in recipient_groups]
    counts = collections.Counter(group for _, group, include in ids if include == "1" and group in donors)
    donor_haps = {2 * ordinal + h for ordinal, (_, group, inc) in enumerate(ids)
                  if group in donors and inc == "1" for h in (1, 2)}
    recom = rows(example / "BrahuiYorubaSimulationChrom22.recomrates")[1:]
    positions = [int(row[0]) for row in recom]
    with (example / "BrahuiYorubaSimulationChrom22.haplotypes").open() as stream:
        nhap, nsite = int(next(stream)), int(next(stream))
        phase_positions = next(stream).split()
        assert phase_positions[0] == "P" and list(map(int, phase_positions[1:])) == positions
        actual_haps = 0
        for sequence in stream:
            assert len(sequence.strip()) == nsite
            actual_haps += 1
    assert actual_haps == nhap == 2 * len(ids) == 2932 and nsite == len(recom) == 6811
    assert len(donors) == 93 and len(recipients) == 20 and len(donor_haps) == 2892
    diploid_cm = 200 * math.fsum((right - left) * float(row[1])
                                  for left, right, row in zip(positions, positions[1:], recom))
    return donors, recipients, counts, donor_haps, nsite, diploid_cm


def check_samples(path, recipients, samples, nsite, donor_haps):
    n = 0
    with path.open() as stream:
        header = next(stream)
        assert f"nsamples = {samples}," in header
        for recipient in recipients:
            for h in (1, 2):
                assert next(stream).split() == ["HAP", str(h), recipient]
                for sample in range(1, samples + 1):
                    idx, *states = next(stream).split()
                    assert int(idx) == sample and len(states) == nsite
                    assert set(map(int, states)).issubset(donor_haps)
                    n += 1
        assert not stream.read().strip()
    return dict(haplotypes=2 * len(recipients), paths=n, donor_states_checked=n * nsite)


def check_em(path, recipients, iterations):
    records = iter(rows(path))
    final_ne, final_mutation = [], []
    for recipient in recipients:
        assert next(records) == [recipient]
        for i in range(iterations + 1):
            label, ll1, ll2, ne, mutation = next(records)
            assert int(label) == i
            values = list(map(float, (ll1, ll2, ne, mutation)))
            assert all(map(math.isfinite, values))
            assert max(values[:2]) <= 0 and values[2] > 0 and (0 <= values[3] < 1 or values[3] == -9)
        final_ne.append(values[2])
        final_mutation.append(values[3])
    assert next(records, None) is None
    return dict(rows=len(recipients) * (iterations + 1), likelihoods_per_row=2,
                final_ne_mean=math.fsum(final_ne) / len(recipients),
                final_emission_mean=math.fsum(final_mutation) / len(recipients))


def compare_sample_draws(direct, packaged):
    paths = identical = different_states = 0
    with direct.open() as a, packaged.open() as b:
        next(a)
        next(b)
        for first, second in zip(a, b, strict=True):
            if first.startswith("HAP "):
                assert first.split() == second.split()
                continue
            paths += 1
            if first == second:
                identical += 1
                continue
            left, right = first.split(), second.split()
            assert left[0] == right[0]
            different_states += sum(x != y for x, y in zip(left[1:], right[1:], strict=True))
    return dict(paths_compared=paths, complete_paths_identical=identical, different_donor_states=different_states)


def check_case(direct, packaged, example_axes, name):
    donors, recipients, counts, donor_haps, nsite, cm = example_axes
    iterations, samples = (0, 10) if name == "default" else (10, 3)
    if name == "em":
        recipients = recipients[1:10]
    matches = list(packaged.rglob("paint.EMprobs.out"))
    assert len(matches) == 1
    packaged = matches[0].parent
    matrices = {}
    max_cm_error = max_prior_error = 0.0
    for suffix in MATRICES:
        path = direct / f"paint.{suffix}.out"
        assert sha(path) == sha(packaged / path.name)
        data = rows(path)
        regional = suffix.startswith("region")
        assert data[0] == ["Recipient"] + (["num.regions"] if regional else []) + donors
        assert [r[0] for r in data[1:]] == recipients
        for row in data[1:]:
            if regional:
                assert int(row[1]) >= 0
            numbers = list(map(float, row[1 + int(regional):]))
            assert len(numbers) == len(donors) and all(math.isfinite(n) and n >= 0 for n in numbers)
            if suffix == "chunklengths":
                max_cm_error = max(max_cm_error, abs(math.fsum(numbers) - cm))
            if suffix == "priorprobs":
                for group, value in zip(donors, numbers):
                    max_prior_error = max(max_prior_error, abs(value - counts[group] / sum(counts.values())))
        matrices[suffix] = dict(donor_values=len(recipients) * len(donors), complete_bytes_equal=True,
                                regional_counter_values=len(recipients) if regional else 0)
    assert max_cm_error <= len(donors) * 0.5e-6 and max_prior_error <= 0.5e-6
    em = direct / "paint.EMprobs.out"
    assert sha(em) == sha(packaged / em.name)
    em_stats = check_em(em, recipients, iterations)
    paths = []
    for root in (direct, packaged):
        paths.append(check_samples(root / "paint.samples.out", recipients, samples, nsite, donor_haps))
        with gzip.open(root / "paint.copyprobsperlocus.out.gz", "rb") as stream:
            assert not stream.read(1)
    assert paths[0] == paths[1]
    observed_draws = compare_sample_draws(direct / "paint.samples.out", packaged / "paint.samples.out")
    return dict(status="PASS", recipients=len(recipients), donor_groups=len(donors), iterations=iterations,
                samples_per_haplotype=samples, matrices=matrices, emitted_em=em_stats,
                all_em_bytes_equal=True, stochastic_validation_each_run=paths[0],
                observed_stochastic_differences=observed_draws,
                diploid_genetic_map_cm=cm, maximum_diploid_map_difference_cm=max_cm_error,
                maximum_prior_error_against_donor_counts=max_prior_error,
                optional_per_locus_gzip_uncompressed_bytes=0)


def between_examples(root):
    changes = {}
    for suffix in MATRICES:
        original = rows(root / "direct-default" / f"paint.{suffix}.out")
        em = rows(root / "direct-em" / f"paint.{suffix}.out")
        assert original[0] == em[0]
        matched = {r[0]: r for r in original[1:]}
        first_donor = 2 if suffix.startswith("region") else 1
        differences = [abs(float(value) - float(other)) for r in em[1:]
                       for value, other in zip(r[first_donor:], matched[r[0]][first_donor:])]
        assert len(differences) == 9 * 93
        changes[suffix] = dict(donor_values=len(differences),
                               values_changed_at_printed_precision=sum(x != 0 for x in differences),
                               maximum_absolute_change=max(differences))
    return changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--examples", type=Path, required=True)
    parser.add_argument("--direct-root", type=Path, required=True, help="Parent of direct-default and direct-em")
    parser.add_argument("--packaged-root", type=Path, required=True, help="Parent of packaged-default and packaged-em")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--case", choices=("both", "default", "em"), default="both",
                        help="Verify one complete worked example or both, including their matched comparison")
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    info = json.loads((a.runtime / "ORIGINAL-BUILD.json").read_text())
    assert info["source_commit"] == COMMIT
    assert info["source_sha256"] == sha(a.runtime / "source" / "ChromoPainterv2.c")
    assert info["executable_sha256"] == sha(a.runtime / "bin" / "ChromoPainterv2")
    inputs = axes(a.examples)
    names = ("default", "em") if a.case == "both" else (a.case,)
    cases = {name: check_case(a.direct_root / ("direct-" + name), a.packaged_root / ("packaged-" + name),
                              inputs, name) for name in names}
    report = dict(status="PASS", jar_sha256=sha(a.jar), source_commit=COMMIT, runtime=info, cases=cases,
                  whole_original_inputs=dict(phased_haplotypes=2932, people=1466, empirical_donors=1446,
                                             simulated_recipients=20, chromosome=22, snps=6811),
                  scope="Original worked simulations with empirical donors. The release supplies the input files and worked dimensions. It supplies no golden painting values. Sampled paths use the original wall-clock RNG; comparison checks all states and labels against the permitted input without requiring random paths to coincide.")
    if a.case == "both":
        report["matched_recipient_comparison_between_examples"] = between_examples(a.direct_root)
    with a.out.open("x") as stream:
        stream.write(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
