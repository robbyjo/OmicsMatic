"""Compare P082's published RNA junction and nearby CK397 caller placements on the same GRCh38 reference."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

from compare_junction_placements import bases
from replay_ck397 import REPORTS, sha


def nearby_star(case, positions, equivalent, radius):
    path = case / "aligned/Chimeric.out.junction"
    groups = {}
    aligned = set()
    spanning = set()
    with path.open() as records:
        for line in records:
            fields = line.split()
            if len(fields) < 14:
                raise ValueError("Incomplete original STAR 2.5.3a junction record")
            if fields[0] != "3" or fields[3] != "3":
                continue
            donor, acceptor = int(fields[1]), int(fields[4])
            signs = (fields[2], fields[5])
            code = int(fields[6])
            if code == -1:
                bounds = sorted((donor, acceptor))
            else:
                donor_exon = donor + (1 if signs[0] == "-" else -1)
                acceptor_exon = acceptor + (-1 if signs[1] == "-" else 1)
                bounds = sorted((donor_exon, acceptor_exon))
            offsets = tuple(b-p for b,p in zip(bounds, positions))
            if max(map(abs, offsets)) > radius:
                continue
            key = (donor, acceptor, *signs, code, *offsets)
            groups.setdefault(key, set()).add(fields[9])
            if code == -1:
                spanning.add(fields[9])
            else:
                oriented = signs == (("-", "-") if donor < acceptor else ("+", "+"))
                if oriented and offsets[0] == offsets[1] and offsets[0] in equivalent:
                    aligned.add(fields[9])
    details = []
    for (donor, acceptor, ds, acs, code, left, right), templates in sorted(groups.items()):
        details.append(dict(raw_donor=donor, raw_acceptor=acceptor, strands=[ds, acs], type_code=code,
                            offset_in_figure_order=[left,right], template_count=len(templates)))
    return dict(source_table_sha256=sha(path), near_junction_groups=details,
                distinct_sequence_equivalent_split_templates=len(aligned),
                distinct_nearby_encompassing_templates=len(spanning),
                conventions="STAR columns 2 and 5 use the first intronic bases. Split records here use the adjacent exonic positions. For type -1 the reported bounds span a pair of reads and are retained as bounds.",
                documentation="https://github.com/alexdobin/STAR/blob/2.5.3a/doc/STARmanual.pdf")


def compare(figure, fasta, case):
    evidence = json.loads(figure.read_bytes())["P082"]["junction_5to3"]
    chroms = [str(e["chromosome"]).removeprefix("chr") for e in evidence]
    if chroms != ["3", "3"] or [e["strand"] for e in evidence] != ["-", "-"]:
        raise ValueError("Unexpected figure partner chromosomes or RNA orientations")
    pos = [e["breakpoint_1based"] for e in evidence]
    radius = 100
    windows = [bases(fasta, c, p-radius, p+radius, "r") for c,p in zip(chroms,pos)]
    # Both windows are in transcript orientation, high genomic coordinates first.
    def arms(delta):
        return windows[0][:radius-delta[0]+1], windows[1][radius-delta[1]:]
    reference = arms([0, 0])
    printed = [e["plotted_arm"] for e in evidence]
    if not reference[0].endswith(printed[0]) or not reference[1].startswith(printed[1]):
        raise ValueError("Reference differs from the two arms printed in the figure")
    joined = "".join(reference)
    digest = lambda text: hashlib.sha256(text.encode("ascii")).hexdigest()
    equivalent = [k for k in range(-radius, radius+1) if "".join(arms([k,k])) == joined]
    receipt = json.loads((case/"CK397.json").read_bytes())
    if receipt["figure_receipt_sha256"] != sha(figure) or receipt["expected_junction"] != [f"3:{p}" for p in pos]:
        raise ValueError("CK397 qualification and figure disagree")
    if sha(fasta) != receipt["reference_sha256"][fasta.name]:
        raise ValueError("Used FASTA differs from the original and packaged caller input")
    result = {}
    for name in REPORTS:
        direct, packaged = case/"original"/name, case/"packaged/results"/name
        expected = receipt["results"][name]
        if sha(direct)!=expected["sha256"] or sha(packaged)!=expected["sha256"]:
            raise ValueError("Caller report changed: " + name)
        candidates = []
        with direct.open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                parsed = [row["breakpoint"+i].removeprefix("chr").split(":") for i in ("1","2")]
                if [v[0] for v in parsed] != chroms:
                    continue
                bp = [int(v[1]) for v in parsed]
                order = [0,1] if abs(bp[0]-pos[0]) <= radius else [1,0]
                delta = [bp[i]-published for i,published in zip(order,pos)]
                if any(abs(k)>radius for k in delta):
                    continue
                strand = [row[f"strand{i}(gene/fusion)"].split("/")[-1] for i in (1,2)]
                observed = "".join(arms(delta))
                parts = row["fusion_transcript"].upper().replace("_","").split("|")
                matches_printed = None
                if len(parts)>=2:
                    left, right = parts[0][-len(joined):], parts[-1][:len(joined)]
                    insert = "".join(parts[1:-1])
                    context, target = left + insert + right, "".join(printed)
                    # Require bases on both sides of the caller junction.
                    first = max(0, len(left) + len(insert) - len(target) + 1)
                    matches_printed = any(context.startswith(target, start) for start in range(first, len(left)))
                candidates.append(dict(caller_breakpoints=bp, offset_in_figure_order=delta, caller_strands=strand,
                                       figure_five_prime_partner_reported_first=order==[0,1],
                                       ref_joins_equal_in_figure_orientation=observed==joined,
                                       ref_join_sha256=digest(observed), printed_sequence_spans_caller_transcript_junction=matches_printed,
                                       confidence=row["confidence"], filters=row["filters"]))
        if len(candidates) != len(expected["exact_coordinate_pair_matches"]) + len(expected["other_calls_within_100bp_of_both_ends"]):
            raise ValueError("Independent candidate enumeration disagrees with replay")
        result[name]=candidates
    return dict(paper="P082",sample="CK397",accession="ERR13632337",published_coordinates=pos,
                figure_sha256=sha(figure),case_sha256=sha(case/"CK397.json"),reference_fasta_sha256=receipt["reference_sha256"][fasta.name],
                inspected_window_radius=radius,reference_join_bases=len(joined),reference_join_sha256=digest(joined),
                same_join_offsets_moving_both_breakpoints=equivalent,results=result,
                star_chimeric_alignments=nearby_star(case, pos, equivalent, radius),
                interpretation="Both distal endpoints are fixed. Shared positive offsets move both boundaries towards higher reference coordinates. Joined-sequence equivalence uses the two published minus-strand orientations. Caller strand, partner order, emitted transcript and filtering are recorded separately.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("figure","fasta","case","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    result=compare(args.figure,args.fasta,args.case)
    with args.out.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")
