"""Cross-check P120 lead rsIDs with the original public hypothyroidism GWAS-SSF release."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile
from verify_p120_study import INPUT_SHA, cells, sha


def compare(workbook, release, metadata, out):
    assert sha(workbook) == INPUT_SHA
    with release.open("rb") as stream:
        assert hashlib.file_digest(stream, "md5").hexdigest() == "13471d6f2b245ba4ad049b76d1b5f032"
    note = metadata.read_text()
    assert "GCST90572791" in note and "genome_assembly: GRCh37" in note and "23andMe" in note and "omitted" in note
    with ZipFile(workbook) as z:
        st7, st17 = cells(z,"ST7"), cells(z,"ST17")
    leads = {st7[i]["B"]:st7[i] for i in range(5,355)}
    positions = defaultdict(set)
    for i in range(4,260):
        r = st17[i]
        positions[r["A"]].add((r["B"], r["C"]))
    samples = defaultdict(list)
    with gzip.open(release,"rt",encoding="utf8",newline="") as stream:
        header=stream.readline().rstrip("\r\n").split("\t")
        id_col=header.index("rs_id")
        total=0
        for line in stream:
            total+=1
            row=line.rstrip("\r\n").split("\t")
            if row[id_col] in leads:
                assert len(row)==len(header)
                samples[row[id_col]].append(dict(zip(header,row)))
    counts=Counter()
    discordances=[]
    output=out/"public-release-lead-comparison.tsv"
    with output.open("x",encoding="utf8",newline="") as stream:
        w=csv.writer(stream,delimiter="\t",lineterminator="\n")
        w.writerow(("ID","source","table7_chr","table7_position_grch38","public_chr","public_position_grch37",
                    "table17_positions_grch37","coordinate_comparison","allele_order","table7_effect_allele","table7_other_allele",
                    "public_effect_allele","public_other_allele","table7_beta","public_beta","table7_n","public_n"))
        for identity,lead in leads.items():
            coords=sorted(positions.get(identity,()))
            cs="|".join(":".join(x) for x in coords)
            records=samples.get(identity,[])
            if not records:
                counts["missing_release_ids"]+=1
                w.writerow((identity,lead["A"],lead["C"],lead["D"],"","",cs,"release_missing","",lead["E"],lead["F"],"","",lead["J"],"",lead["P"],""))
                continue
            counts["found_release_ids"]+=1
            for r in records:
                loc=(r["chromosome"],r["base_pair_location"])
                status="table17_unreported" if not coords else ("same_GRCh37" if loc in coords else "different_GRCh37")
                alleles=(r["effect_allele"],r["other_allele"])
                order="same" if alleles==(lead["E"],lead["F"]) else ("reversed" if alleles==(lead["F"],lead["E"]) else "other")
                if status=="different_GRCh37":
                    discordances.append(dict(index_id=identity,table7_grch38=lead["C"]+":"+lead["D"],
                                             table17_declared_grch37=cs,submitted_grch37=":".join(loc),
                                             equal_signed_offsets=(len(coords)==1 and lead["C"]==loc[0]==coords[0][0]
                                                and int(coords[0][1])-int(loc[1])==int(loc[1])-int(lead["D"]))))
                counts[status]+=1
                counts["alleles_"+order]+=1
                w.writerow((identity,lead["A"],lead["C"],lead["D"],*loc,cs,status,order,lead["E"],lead["F"],
                            *alleles,lead["J"],r["beta"],lead["P"],r["n"]))
    assert len(leads)==350 and len(positions)==202
    report=dict(status="PASS", accession="GCST90572791",submitted_release_build="GRCh37",study_table7_build="GRCh38",
                study_table17_build="GRCh37",release_excludes_23andMe=True,exact_rsID_matching=True,
                input_workbook_sha256=INPUT_SHA,release_sha256=sha(release),release_bytes=release.stat().st_size,
                release_metadata_sha256=sha(metadata),study_leads=len(leads),release_rows_scanned=total,
                same_build_coordinate_lookup_loci=len(positions),comparison_counts=dict(counts),coordinate_discrepancies=discordances,
                matched_release_rows=sum(map(len,samples.values())),rsIDs_with_multiple_release_rows=sum(len(r)>1 for r in samples.values()),
                comparison_tsv_sha256=sha(output),verifier_sha256=sha(Path(__file__)),
                interpretation="The submitted estimates exclude 23andMe. Table 7 positions use GRCh38 and were joined by rsID; only Table 17 and the submitted release share GRCh37 coordinates.")
    with (out/"PUBLIC-RELEASE-CHECK.json").open("x",encoding="utf8") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")
    print(json.dumps(counts))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("workbook","release","metadata","new_directory"):
        parser.add_argument(name,type=Path)
    a=parser.parse_args()
    a.new_directory.mkdir()
    compare(a.workbook,a.release,a.metadata,a.new_directory)
