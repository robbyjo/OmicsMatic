"""Independent comparison with the two original PXD083610 MSFragger 4.1 pepXML files."""

import argparse
from array import array
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

try:
    import numpy as np
except ImportError:
    print("SKIP3. Supply NumPy or skip the independent precursor comparison.", file=sys.stderr)
    sys.exit(3)


MANIFEST = Path(__file__).resolve().parents[1] / "prophet-studies" / "REFERENCE-GCS.json"
FASTA = "reconstructed-target-decoy.fasta.gz"
RUNS = {"C_1.pepXML.gz": 59645, "C_2.pepXML.gz": 60482}
# Monoisotopic residue masses in microDa. https://www.matrixscience.com/help/aa_help.html
RESIDUES = {
    "A": 71037114, "R": 156101111, "N": 114042927, "D": 115026943, "C": 103009185 + 57021460,
    "E": 129042593, "Q": 128058578, "G": 57021464, "H": 137058912, "I": 113084064,
    "L": 113084064, "K": 128094963, "M": 131040485, "F": 147068414, "P": 97052764,
    "S": 87032028, "T": 101047679, "U": 150953630, "W": 186079313, "Y": 163063320,
    "V": 99068414,
}
WATER, OX, ACETYL = 18010565, 15994900, 42010600
LOW, HIGH = 500_000_000, 5_000_000_000
ISOTOPE = 10_033_548_378  # 1.0033548378 Da in units of 1e-10 Da


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check_sources(folder):
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    checked = {}
    for name in [FASTA, *RUNS]:
        path, item = folder / name, manifest[name]
        require(path.stat().st_size == item["stored_bytes"] and sha(path) == item["stored_sha256"],
                "Wrong compressed control " + name)
        with gzip.open(path, "rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        require(digest == item["sha256"], "Wrong expanded control " + name)
        checked[name] = digest
    return checked


@dataclass(slots=True)
class Hit:
    identity: dict
    values: dict
    alternatives: set
    mass: int


def parse_query(query):
    hit, = query.findall("{*}search_result/{*}search_hit")
    seq = hit.attrib["peptide"]
    alternatives = hit.findall("{*}alternative_protein")
    require(int(hit.attrib["num_tot_proteins"]) == 1 + len(alternatives), "Protein count")
    mods = hit.find("{*}modification_info")
    acetyl = ox = 0
    sites = set()
    if mods is not None:
        if "mod_nterm_mass" in mods.attrib:
            require(float(mods.attrib["mod_nterm_mass"]) == 43.018425, "Unexpected N terminus")
            acetyl = 1
        for element in mods.findall("{*}mod_aminoacid_mass"):
            position = int(element.attrib["position"]) - 1
            require(0 <= position < len(seq) and position not in sites, "Modification position")
            sites.add(position)
            pair = (seq[position], float(element.attrib["mass"]))
            require(pair in {("M", 147.0354), ("C", 160.03065)}, "Modification identity")
            ox += seq[position] == "M"
    require(len(sites) - ox == seq.count("C"), "Fixed carbamidomethyl positions")
    mass = WATER + sum(RESIDUES[x] for x in seq) + ox * OX + acetyl * ACETYL
    observed = float(query.attrib["precursor_neutral_mass"])
    delta = round(observed * 1e10) - mass * 10_000
    isotope = min(range(3), key=lambda i: abs(delta - i * ISOTOPE))
    ppm = (delta - isotope * ISOTOPE) * 100.0 / mass
    missed = sum(aa in "KR" for aa in seq[:-1])
    require(missed == int(hit.attrib["num_missed_cleavages"]), "Missed cleavage count")
    scores = {e.attrib["name"]: float(e.attrib["value"]) for e in hit.findall("{*}search_score")}
    return Hit(
        dict(index=query.attrib["index"], spectrum=query.attrib["spectrum"],
             charge=query.attrib["assumed_charge"], hit_rank=hit.attrib["hit_rank"],
             peptide=seq, protein=hit.attrib["protein"], isotope=str(isotope), oxidations=str(ox),
             acetyl=str(acetyl), missed_cleavages=str(missed), num_matched_ions=hit.attrib["num_matched_ions"]),
        dict(observed_mass=observed, uncalibrated_mass=float(query.attrib["uncalibrated_precursor_neutral_mass"]),
             reported_mass=float(hit.attrib["calc_neutral_pep_mass"]), massdiff=float(hit.attrib["massdiff"]),
             calculated_mass=mass / 1e6, error_ppm=ppm,
             hyperscore=scores["hyperscore"], nextscore=scores["nextscore"], expect=scores["expect"]),
        {e.attrib["protein"] for e in alternatives}, mass)


def hits(path):
    records = []
    with gzip.open(path, "rb") as stream:
        for _, element in ET.iterparse(stream):
            if element.tag.endswith("}search_summary"):
                require(element.attrib["search_engine_version"] == "MSFragger-4.1", "Version mismatch")
                require(element.attrib["search_engine"] == "X! Tandem", "Engine field mismatch")
            elif element.tag.endswith("}spectrum_query"):
                records.append(parse_query(element))
                element.clear()
    require(len(records) == RUNS[path.name], "Query count " + path.name)
    require(len({record.identity["index"] for record in records}) == len(records), "Duplicate index")
    return records


def proteins(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        # Descriptions in this FASTA contain embedded greater-than signs.
        for record in re.split(r"(?m)^>", f.read())[1:]:
            header, *lines = record.splitlines()
            yield header.split()[0], "".join(lines)


def philosopher_511(target):
    # Independent slicing formulation of https://github.com/Nesvilab/philosopher/blob/v5.1.1/lib/dat/dat.go#L533-L546
    if not target.startswith("M"):
        return target[::-1]
    result = "M" + target[:0:-1]
    # For odd lengths the strict midpoint bound leaves the middle
    # pair of residues in the suffix unswapped in the original loop.
    if len(result) > 1 and len(result) % 2:
        mid = len(result) // 2
        result = result[:mid] + result[mid:mid+2][::-1] + result[mid+2:]
    return result


def paired_database(path, use_511):
    database = dict(proteins(path))
    require(len(database) == 41958, "Expected all paired control proteins")
    for name, sequence in database.items():
        if not name.startswith("rev_"):
            decoy = "rev_" + name
            require(database.get(decoy) == sequence[::-1], "Expected as-supplied reversed pairs")
            if use_511:
                database[decoy] = philosopher_511(sequence)
    return database


def peptides(protein):
    # Merge one, two or three adjacent completely cleaved fragments. Only
    # products starting at the protein N terminus can lose the initial M.
    cuts = [0] + [m.end() for m in re.finditer("[KR]", protein)]
    if cuts[-1] != len(protein):
        cuts.append(len(protein))
    for i, start in enumerate(cuts):
        for end in cuts[i+1:i+4]:
            if 7 <= end - start <= 50:
                yield protein[start:end], start == 0
            if start == 0 and protein.startswith("M") and 8 <= end <= 51:
                yield protein[1:end], True


def residue_mass(seq):
    # Remove every mass shift including the fixed C modification, plus
    # terminal water, for the residue-only interpretation of the digest gate.
    return sum(map(RESIDUES.__getitem__, seq)) - seq.count("C") * 57021460


def digest_database(database, wanted, use_residues):
    # Keep the origin of reported sequences only. The full mass index below
    # includes every eligible site, independent of what the XML reports.
    sites = defaultdict(list)
    groups = [(array("q"), bytearray(), bytearray()) for _ in range(2)]
    stats = Counter()
    for name, protein in database.items():
        decoy = name.startswith("rev_")
        stats["decoy_proteins" if decoy else "target_proteins"] += 1
        masses, methionines, starts = groups[decoy]
        for seq, nterm in peptides(protein):
            try:
                mass = WATER + sum(map(RESIDUES.__getitem__, seq))
            except KeyError as exc:
                require(exc.args[0] in "BXZ", "Unknown residue " + exc.args[0])
                stats["excluded_ambiguous_peptide_sites"] += 1
                continue
            if seq in wanted:
                sites[seq].append((name, nterm))
            if use_residues and not LOW <= mass - WATER - seq.count("C") * 57021460 <= HIGH:
                continue
            masses.append(mass)
            methionines.append(seq.count("M"))
            starts.append(nterm)
    require(stats["target_proteins"] == stats["decoy_proteins"] == 20979, "Control database size")
    return sites, groups, stats


def count_candidates(group, observed, use_residues):
    # Sort the complete theoretical mass list, retaining duplicates. A query
    # selects a range in this list for each allowed isotope. For theoretical
    # mass m (microDa) and corrected precursor s (1e-10 Da), the closed
    # 20 ppm window is exactly 49999*m <= 5*s <= 50001*m.
    masses, methionines, starts = map(np.asarray, group)
    variants = []
    for acetyl in (0, 1):
        for ox in range(4 - acetyl):
            eligible = (methionines >= ox) & (starts >= acetyl)
            candidate = masses[eligible] + ox * OX + acetyl * ACETYL
            if not use_residues:
                candidate = candidate[(candidate >= LOW) & (candidate <= HIGH)]
            variants.append(candidate)
    index = np.concatenate(variants)
    index.sort()
    counts = np.zeros(len(observed), dtype=np.int64)
    for isotope in range(3):
        adjusted = (observed - isotope * ISOTOPE) * 5
        left = np.searchsorted(index, (adjusted + 50000) // 50001)
        right = np.searchsorted(index, adjusted // 49999, side="right")
        counts += right - left
    return counts, len(index)


def verify_hit(row, record, sites, targets, decoys, eligible_mass):
    key, values = record.identity, record.values
    index = key["index"]
    for field, expected in key.items():
        require(row[field] == expected, f"Index {index}, field {field} differs from {expected}")
    for field, expected in values.items():
        tolerance = {"calculated_mass": 1e-10, "error_ppm": 1e-8}.get(field, 0)
        require(abs(float(row[field]) - expected) <= tolerance,
                f"Index {index}, field {field} differs from {expected}")
    # Each occurrence counts once per oxidation count, irrespective of
    # localization. Protein N-acetylation is possible only at eligible starts.
    proteins = []
    if (eligible_mass and abs(values["error_ppm"]) <= 20
            and int(key["oxidations"]) + int(key["acetyl"]) <= 3):
        proteins = [name for name, start in sites.get(key["peptide"], ())
                    if start or key["acetyl"] == "0"]
    expected = dict(target_candidates=int(targets), decoy_candidates=int(decoys),
                    same_peptide=len(proteins), primary_protein=proteins.count(key["protein"]),
                    alternative_proteins=sum(name in record.alternatives for name in proteins))
    for field, count in expected.items():
        require(int(row[field]) == count,
                f"Index {index}, {field} got {row[field]}, independent value {count}")
    outcome = ("OUTSIDE_WINDOW" if abs(values["error_ppm"]) > 20 else
               "NO_PEPTIDE" if not proteins else
               "OTHER_PROTEIN" if not expected["primary_protein"] else "PRIMARY")
    require(row["result"] == outcome, f"Index {index}, outcome differs from {outcome}")
    reported_delta = values["reported_mass"] - values["calculated_mass"]
    residual = values["observed_mass"] - values["reported_mass"] - values["massdiff"]
    require(abs(float(row["reported_minus_calculated_da"]) - reported_delta) < 1e-10 and
            abs(float(row["massdiff_residual_da"]) - residual) < 1e-10, f"Index {index}, residuals")
    return expected, record.alternatives.difference(proteins)


def classify_missing(counter, absent, record, sites, database, eligible_mass):
    # Explain missing alternate IDs without relaxing the actual sequence check.
    seq = record.identity["peptide"]
    acetyl = record.identity["acetyl"] == "1"
    isobaric = 0
    for name in absent:
        if not eligible_mass:
            counter["mass_or_modification_limits"] += 1
            continue
        if name not in database:
            counter["protein_absent"] += 1
            continue
        full = database[name]
        if seq not in full:
            counter["sequence_absent"] += 1
        elif not any(origin == name for origin, start in sites.get(seq, ())):
            counter["cleavage"] += 1
        elif acetyl and not any(origin == name and start for origin, start in sites.get(seq, ())):
            counter["acetyl_outside_protein_start"] += 1
        else:
            counter["mass_or_modification_limits"] += 1
        # Isoleucine and leucine are isobaric. Count eligible alternative
        # digest products separately even if an ineligible exact copy exists.
        collapsed = seq.replace("I", "L")
        if any(candidate != seq and candidate.replace("I", "L") == collapsed
               and (start or not acetyl) for candidate, start in peptides(full)):
            isobaric += 1
    return isobaric


def compare(path, records, sites, targets, decoys, database, use_residues):
    totals = Counter()
    isotopes = Counter()
    discrepancies = Counter()
    reasons = Counter(protein_absent=0, sequence_absent=0, cleavage=0, acetyl_outside_protein_start=0,
                      mass_or_modification_limits=0)
    largest_error = mass_delta = precursor_delta = 0.0
    with path.open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        for row, hit, target, decoy in zip(rows, records, targets, decoys, strict=True):
            key, values = hit.identity, hit.values
            final_ok = LOW <= hit.mass <= HIGH
            residues_ok = LOW <= residue_mass(key["peptide"]) <= HIGH
            eligible_mass = residues_ok if use_residues else final_ok
            discrepancies["outside_final_mass_range"] += not final_ok
            discrepancies["outside_residue_mass_range"] += not residues_ok
            discrepancies["outside_digest_mass_range"] += not eligible_mass
            counts, absent = verify_hit(row, hit, sites, target, decoy, eligible_mass)
            isotopes[key["isotope"]] += 1
            kind = "decoy" if key["protein"].startswith("rev_") else "target"
            totals[kind + "_hits"] += 1
            totals["reported_alternative_ids"] += len(hit.alternatives)
            totals["recovered_alternative_ids"] += len(hit.alternatives) - len(absent)
            totals["target_candidates"] += int(target)
            totals["decoy_candidates"] += int(decoy)
            totals["sequence_recovered"] += counts["same_peptide"] > 0
            totals["primary_recovered"] += counts["primary_protein"] > 0
            totals["all_proteins_recovered"] += counts["primary_protein"] > 0 and not absent
            errors = abs(values["error_ppm"])
            discrepancies["outside_ppm_window"] += errors > 20
            discrepancies["no_sequence_candidate"] += counts["same_peptide"] == 0
            discrepancies["missing_primary"] += counts["primary_protein"] == 0
            discrepancies["missing_primary_" + kind] += counts["primary_protein"] == 0
            discrepancies["missing_alternative_ids"] += len(absent)
            isobaric = classify_missing(reasons, absent, hit, sites, database, eligible_mass) if absent else 0
            require(int(row["alternative_ids"]) == len(hit.alternatives) - len(absent),
                    "Alternate ID count at index " + key["index"])
            require(int(row["isobaric_alternative_ids"]) == isobaric,
                    "I/L-equivalent alternate ID count at index " + key["index"])
            totals["isobaric_alternative_ids"] += isobaric
            discrepancies["missing_alternatives_after_IL_check"] += len(absent) - isobaric
            missing_decoys = sum(name.startswith("rev_") for name in absent)
            discrepancies["missing_alternative_decoy_ids"] += missing_decoys
            discrepancies["missing_alternative_target_ids"] += len(absent) - missing_decoys
            discrepancies["hits_missing_alternatives"] += bool(absent)
            largest_error = max(largest_error, errors)
            mass_delta = max(mass_delta, abs(values["reported_mass"] - values["calculated_mass"]))
            difference = values["observed_mass"] - values["reported_mass"]
            precursor_delta = max(precursor_delta, abs(difference - values["massdiff"]))
    require(sum(reasons.values())
            == discrepancies["missing_alternative_ids"], "Missing alternate IDs not fully explained")
    return dict(missing_alternative_reasons=dict(reasons),
                matches_sha256=sha(path), rows=len(records), verified_count_fields=7 * len(records),
                totals=dict(totals), source_discrepancies=dict(discrepancies), isotopes=dict(isotopes),
                max_abs_error_ppm=largest_error, max_abs_reported_minus_calculated_da=mass_delta,
                max_abs_printed_difference_minus_massdiff_da=precursor_delta)


def run_java(args, path, directory, use_511, use_residues):
    command = [args.java, "-Xmx2g", "-XX:ActiveProcessorCount=2", "-jar", args.jar,
               "human-precursors", "--pepxml", path, "--fasta", args.inputs / FASTA,
               "--out", directory]
    if use_residues:
        command.extend(["--mass-basis", "residues"])
    if use_511:
        command.extend(["--decoys", "philosopher-5.1.1"])
    run = subprocess.run(command, cwd=directory.parent, capture_output=True, timeout=1200)
    if run.returncode == 3:
        raise FileNotFoundError("Java skipped the comparison. Check the inputs and runtime.")
    require(run.returncode == 0, "Java failed " + run.stderr[-450:].decode(errors="replace"))
    require((directory / "matches.tsv").is_file(), "Java omitted matches.tsv")
    return directory / "matches.tsv"


def evaluate_mode(args, controls, use_511, use_residues):
    all_hits = [hit for records in controls.values() for hit in records]
    database = paired_database(args.inputs / FASTA, use_511)
    wanted = {r.identity["peptide"] for r in all_hits}
    sites, groups, stats = digest_database(database, wanted, use_residues)
    observed = np.array([round(h.values["observed_mass"] * 1e10) for h in all_hits], dtype=np.int64)
    targets, stats["target_mass_groups"] = count_candidates(groups[0], observed, use_residues)
    decoys, stats["decoy_mass_groups"] = count_candidates(groups[1], observed, use_residues)
    del groups
    runs = {}
    with tempfile.TemporaryDirectory() as folder:
        start = 0
        for name, records in controls.items():
            destination = Path(folder) / name.split(".")[0]
            matches = run_java(args, args.inputs / name, destination, use_511, use_residues)
            end = start + len(records)
            runs[name] = compare(matches, records, sites, targets[start:end], decoys[start:end],
                                 database, use_residues)
            if use_511 and use_residues:
                require(runs[name]["source_discrepancies"]["missing_primary"] == 0,
                        "Unrecovered primary protein in Philosopher 5.1.1 mode for " + name)
            start = end
    return dict(database=dict(stats), runs=runs,
                decoys="philosopher-5.1.1" if use_511 else "supplied",
                mass_basis="residues" if use_residues else "final")


def verify(args):
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new report file")
    if Path(args.java).is_file():
        args.java = Path(args.java).resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    sources = check_sources(args.inputs)
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)), sources_sha256=sha(MANIFEST),
                  control_sha256=sources,
                  scope="PXD083610 precursor candidates on the reconstructed database. "
                        "No licensed search, fragment scoring, calibration or FDR validation.")
    controls = {name: hits(args.inputs / name) for name in RUNS}
    # Cross both conventions. Release each index before constructing the next.
    report.update(evaluate_mode(args, controls, False, False))
    report["supplied_residues"] = evaluate_mode(args, controls, False, True)
    report["philosopher_5_1_1_final"] = evaluate_mode(args, controls, True, False)
    report["philosopher_5_1_1"] = evaluate_mode(args, controls, True, True)
    report["status"] = "PASS"
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "inputs", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIP3. Supply Java, the JAR and readable pinned control files or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, TypeError, csv.Error, subprocess.TimeoutExpired, ET.ParseError) as exc:
        print("FAIL2. Check the pinned inputs, program, calculations and output path.", exc, file=sys.stderr)
        sys.exit(2)
