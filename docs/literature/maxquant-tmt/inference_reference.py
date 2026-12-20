# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent P144 protein grouping comparison using the released peptide table.

Only the observed protein sets, peptide identities and scores determine the
prediction. The PRIDE group table and peptide annotations are held back until
the Java output has been checked against that prediction.
"""
from collections import Counter, defaultdict
import csv
from decimal import Decimal
from pathlib import Path


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = reader.fieldnames or []
        _require(len(names) == len(set(names)) and set(fields) <= set(names),
                 f"Check columns in {path.name}")
        for row in reader:
            _require(None not in row and None not in row.values(),
                     f"{path.name} line {reader.line_num} has the wrong width")
            yield row


def _parts(text):
    return text.split(";") if text else []


def _items(text):
    values = _parts(text)
    result = frozenset(values)
    _require(len(result) == len(values) and "" not in result, "Empty or duplicate list element")
    return result


def _compare(path, key, expected):
    """Check multiplicity, key coverage, all fields and set equality independent of order."""
    remaining = set(expected)
    for row in _rows(path, [key, *next(iter(expected.values()))]):
        label = row[key]
        _require(label in remaining, f"{path.name} unexpected or repeated {key} {label}")
        remaining.remove(label)
        for name, value in expected[label].items():
            actual = row[name]
            if isinstance(value, (set, frozenset)):
                actual = _items(actual)
            elif isinstance(value, Decimal):
                actual = Decimal(actual)
            _require(actual == value, f"{path.name} disagrees at {key} {label}, {name}")
    _require(not remaining, f"{path.name} missing {len(remaining)} rows")


def _infer(peptides):
    sequences, scores, candidates = {}, {}, {}
    observed = defaultdict(set)
    for row in _rows(peptides, ("id", "Sequence", "Proteins", "Score")):
        index, sequence = row["id"], row["Sequence"]
        _require(index and sequence and index not in sequences and sequence not in scores,
                 "Expected one peptide ID per distinct sequence in P144")
        sequences[index] = sequence
        score = Decimal(row["Score"])
        _require(score.is_finite() or row["Score"] == "NaN", "Invalid peptide score")
        scores[sequence] = score
        candidates[sequence] = _items(row["Proteins"])
        for protein in candidates[sequence]:
            observed[protein].add(sequence)
    _require(observed, "No observed proteins")

    # Intersect all accession lists for a protein. This finds every superset,
    # including all proteins with exactly the same supporting sequences.
    support = {p: frozenset(q) for p, q in observed.items()}
    supersets = {p: frozenset.intersection(*(candidates[q] for q in s)) for p, s in support.items()}
    maximal = {p for p, v in supersets.items() if all(len(support[x]) == len(support[p]) for x in v)}
    anchors = {p: min(supersets[p]) for p in maximal}
    leaders = set(anchors.values())
    proteins, groups, links = {}, {}, defaultdict(set)
    group_scores = {}
    for a in leaders:
        groups[a] = dict(leaders=supersets[a], members=set(), possible_members=set(),
                         majority=set(), possible_majority=set())
        for q in support[a]:
            links[q].add(a)
        group_scores[a] = sum((scores[q] for q in support[a]), Decimal(0))

    for p, s in support.items():
        choices = {anchors[x] for x in supersets[p] if x in maximal}
        _require(choices, "A protein has no maximal superset")
        majority = {a for a in choices if 2 * len(s) >= len(support[a])}
        proteins[p] = dict(peptides=str(len(s)), groups=choices, majority_groups=majority)
        prefix = "" if len(choices) == 1 else "possible_"
        for a in choices:
            groups[a][prefix + "members"].add(p)
            if a in majority:
                groups[a][prefix + "majority"].add(p)

    assignments = {}
    unique, razor, unresolved = Counter(), Counter(), Counter()
    for index, q in sequences.items():
        choices = links[q]
        owner = ""
        if not choices:
            decision = "UNMAPPED"
        elif len(choices) == 1:
            decision = "UNIQUE"
            owner, = choices
            unique[owner] += 1
        else:
            most = max(len(support[a]) for a in choices)
            top = {a for a in choices if len(support[a]) == most}
            if len(top) == 1:
                decision = "COUNT"
                owner, = top
            elif any(group_scores[a].is_nan() for a in top):
                decision = "MISSING_SCORE"
            else:
                high = max(group_scores[a] for a in top)
                tied = {a for a in top if group_scores[a] == high}
                if len(tied) == 1:
                    decision = "SCORE"
                    owner, = tied
                else:
                    decision = "TIE"
        if owner:
            razor[owner] += 1
        else:
            unresolved.update(choices)
        assignments[index] = dict(Sequence=q, groups=choices, razor=owner, decision=decision,
                                  unique="NA" if not choices else "yes" if len(choices) == 1 else "no")
    for a in leaders:
        missing = sum(scores[q].is_nan() for q in support[a])
        groups[a].update(peptides=str(len(support[a])), unique=str(unique[a]),
                         razor=str(razor[a]), unresolved=str(unresolved[a]),
                         score_sum="NA" if missing else group_scores[a], missing_scores=str(missing))
    return assignments, groups, proteins, support


def _publication(peptides, groups, assignments, inferred, proteins, support):
    # Match by set of sequences, ignoring any vendor order or numeric labels.
    signatures = {support[a]: a for a in inferred}
    published, owner, observed_links = {}, {}, defaultdict(set)
    accession_groups = {}
    counts = Counter()
    exact, unmatched_nonreverse = set(), []
    incompatible_majority = []
    fields = ("id", "Protein IDs", "Majority protein IDs", "Peptide IDs", "Peptide is razor", "Reverse")
    for row in _rows(groups, fields):
        g = row["id"]
        _require(g and g not in published, "Duplicate published protein group")
        ids, flags = _parts(row["Peptide IDs"]), _parts(row["Peptide is razor"])
        _require(ids and len(ids) == len(set(ids)) == len(flags), "Check published peptide IDs")
        key = frozenset(assignments[i]["Sequence"] for i in ids)
        published[g] = key
        for i, flag in zip(ids, flags):
            _require(flag in {"True", "False"}, "Invalid Peptide is razor flag")
            observed_links[i].add(g)
            if flag == "True":
                _require(i not in owner, "Multiple published owners")
                owner[i] = g
        members = _items(row["Protein IDs"])
        majority = _items(row["Majority protein IDs"])
        _require(majority <= members, "Published majority lies outside the group")
        for p in members:
            _require(p not in accession_groups, "Repeated protein across published groups")
            accession_groups[p] = g
        if key not in signatures:
            if row["Reverse"] == "+":
                counts["unmatched_reverse_groups"] += 1
            else:
                unmatched_nonreverse.append(g)
            continue
        a = signatures[key]
        _require(a not in exact, "Duplicate published peptide signature")
        exact.add(a)
        expected = inferred[a]
        for field, found in (("members", members), ("majority", majority)):
            certain = expected[field]
            possible = expected["possible_" + field]
            # Exact compares the publication to certain members only.
            # Compatible allows any subset of the separately listed possibilities.
            matches = certain <= found <= (certain | possible)
            counts["exact_" + field] += found == certain
            counts["compatible_" + field] += matches
            if field == "majority" and not matches:
                incompatible_majority.append(g)
        counts["leader_in_top_set"] += _parts(row["Protein IDs"])[0] in expected["leaders"]

    _require(owner.keys() == assignments.keys(), "Missing published razor owner")
    decisions, ambiguous, shared = Counter(), Counter(), Counter()
    unresolved_ids, disagreements, link_errors = [], [], []
    unmapped_nonreverse = []
    fields = ("id", "Protein group IDs", "Unique (Groups)", "Reverse")
    for row in _rows(peptides, fields):
        i = row["id"]
        item = assignments[i]
        decisions[item["decision"]] += 1
        truth = observed_links[i]
        _require(_items(row["Protein group IDs"]) == truth, "Nonreciprocal published links")
        expected = {support[a] for a in item["groups"]}
        actual = {published[g] for g in truth}
        counts["published_links"] += len(truth)
        counts["inferred_links"] += len(expected)
        counts["matching_links"] += len(actual & expected)
        counts["exact_link_sets"] += actual == expected
        counts["nonunique_single_link"] += len(truth) == 1 and row["Unique (Groups)"] == "no"
        if not expected:
            counts["unmapped_reverse"] += row["Reverse"] == "+"
            if row["Reverse"] != "+":
                unmapped_nonreverse.append(i)
            continue
        if actual != expected:
            link_errors.append(i)
        counts["unique_flag_matches"] += item["unique"] == row["Unique (Groups)"]
        if len(expected) == 1:
            continue
        if not item["razor"]:
            shared["unresolved"] += 1
            unresolved_ids.append(i)
        elif support[item["razor"]] == published[owner[i]]:
            shared["match"] += 1
        else:
            shared["mismatch"] += 1
            disagreements.append(i)
    for p, item in proteins.items():
        options = item["groups"]
        if len(options) > 1:
            assigned = published.get(accession_groups.get(p))
            ambiguous["multiple_maxima"] += 1
            ambiguous["within_options"] += assigned in {support[a] for a in options}
            ambiguous["assigned_to_smaller"] += bool(assigned) and len(assigned) < max(
                len(support[a]) for a in options)
    return dict(published_groups=len(published), signatures=len(exact),
                incompatible_majority_ids=sorted(incompatible_majority) if len(incompatible_majority) <= 20 else None,
                mapped_link_mismatch_ids=sorted(link_errors) if len(link_errors) <= 20 else None,
                unmapped_nonreverse_ids=sorted(unmapped_nonreverse) if len(unmapped_nonreverse) <= 20 else None,
                missing_signatures=len(signatures) - len(exact),
                unmatched_nonreverse_ids=sorted(unmatched_nonreverse) if len(unmatched_nonreverse) <= 20 else None,
                missing_protein_ids=len(proteins.keys() - accession_groups.keys()),
                extra_published_proteins=len(accession_groups.keys() - proteins.keys()),
                ambiguity=dict(ambiguous),
                decisions={k: decisions[k] for k in ("UNMAPPED", "UNIQUE", "COUNT", "SCORE", "MISSING_SCORE", "TIE")},
                shared_razor={k: shared[k] for k in ("match", "unresolved", "mismatch")},
                unresolved_ids=sorted(unresolved_ids) if len(unresolved_ids) <= 20 else None,
                disagreement_ids=sorted(disagreements) if len(disagreements) <= 20 else None,
                **counts)


def verify(peptides: Path, groups: Path, out: Path) -> dict:
    """Compare every inferred row, then measure differences from the published results."""
    assignments, inferred, proteins, support = _infer(peptides)
    _compare(out / "assignments.tsv", "id", assignments)
    _compare(out / "groups.tsv", "group", inferred)
    _compare(out / "proteins.tsv", "protein", proteins)
    report = _publication(peptides, groups, assignments, inferred, proteins, support)
    return dict(status="PASS", peptide_rows=len(assignments), proteins=len(proteins),
                maximal_groups=len(inferred), multiple_leaders=sum(len(g["leaders"]) > 1 for g in inferred.values()),
                publication=report)
