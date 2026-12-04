"""Compare published P089 panel 7b features with independently verified RNA fusion endpoints."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path


def strand(value):
    observed = value.rsplit("/", 1)[-1]
    return observed if observed in ("+", "-") else None


def endpoints(cell, case):
    evidence = case["independent_split_reads"]
    passing = case["caller_comparison"]["tables"]["fusions.tsv"]
    discarded = case["caller_comparison"]["tables"]["fusions.discarded.tsv"]
    partner = "PVT1" if cell=="SUDHL6" else "CD274"
    genes = evidence["genes"]
    rows = []
    for hit in evidence["regional_arriba_candidates"]:
        row = hit["caller"]
        positions = hit["ordered_partner_then_ZCCHC7_positions"]
        # SUDHL6 junctions are interchromosomal. The RCK8 loci share chr9 and are widely separated.
        partners = []
        for side in (1,2):
            chrom,pos = row["breakpoint"+str(side)].rsplit(":",1)
            pos=int(pos)
            if (chrom.removeprefix("chr")==genes[partner]["chrom"].removeprefix("chr") and
                    pos==positions[0] and genes[partner]["first"]<=pos<=genes[partner]["last"]):
                partners.append(side)
        if len(partners)!=1:
            raise ValueError("Ambiguous RNA fusion partner in regional caller record")
        first=partners[0]
        second=3-first
        transcripts=hit["annotated_caller_transcripts_at_each_breakpoint"]
        p_sites=list(transcripts[first-1].values())
        z_sites=list(transcripts[second-1].values())
        ps=strand(row["strand"+str(first)+"(gene/fusion)"])
        zs=strand(row["strand"+str(second)+"(gene/fusion)"])
        item=dict(table=hit["table"], row=hit["row"], confidence=row["confidence"], positions=positions,
                  order_in_caller=[row["#gene1"],row["gene2"]],
                  partner_site=row["site"+str(first)], ZCCHC7_side_site=row["site"+str(second)],
                  exact_split_template_names=hit["exact_split_template_names"],
                  within_two_bases_split_template_names=hit["within_two_bases_split_template_names"])
        if cell=="SUDHL6":
            item["PVT1_exon1_edge"]=any(q.get("feature")=="exon" and q.get("number")==1 and q.get("reference_exon_edge") for q in p_sites)
            item["ZCCHC7_exon3_edge"]=any(q.get("feature")=="exon" and q.get("number")==3 and q.get("reference_exon_edge") for q in z_sites)
            item["domain_annotated_by_caller"]=row.get("retained_protein_domains")
        else:
            item["CD274_three_prime_UTR_in_called_transcript"]=any(q.get("utr")=="3prime" for q in p_sites)
            item["bp_downstream_of_reference_ZCCHC7_end"]=hit["ZCCHC7_bp_beyond_gene_end"]
            item["transcription_strands"]={partner:genes[partner]["strand"],"ZCCHC7":genes["ZCCHC7"]["strand"]}
            item["fusion_strands"]={partner:ps,"ZCCHC7":zs}
            item["opposite_to_CD274_in_reference_gene_orientation"]=(
                (ps==genes[partner]["strand"]) != (zs==genes["ZCCHC7"]["strand"]) if ps and zs else None)
            distance=item["bp_downstream_of_reference_ZCCHC7_end"]
            item["distance_rounded_to_nearest_kb"]=round(distance/1000)
        rows.append(item)
    kept=[r for r in rows if r["table"]=="fusions.tsv"]
    if cell=="SUDHL6":
        matching=[r for r in kept if r["PVT1_exon1_edge"] and r["ZCCHC7_exon3_edge"]]
        interpretation=("RNA splice sites at the PVT1 exon-1 and ZCCHC7 exon-3 boundaries test the transcript expected "
                        "from an intron-1/intron-2 rearrangement. DNA coordinates are unreported. The panel labels a "
                        "204-amino-acid protein and a RING Zn-finger; the native transcript table labels its own domain "
                        "model. A domain annotation alone does not establish the protein length or peptide sequence.")
    else:
        matching=[r for r in kept if r["CD274_three_prime_UTR_in_called_transcript"] and
                  r["distance_rounded_to_nearest_kb"]==32 and r["opposite_to_CD274_in_reference_gene_orientation"]]
        interpretation=("The paper gives an approximate 32-kb distance, CD274 3-prime UTR and antisense orientation. "
                        "GRCh37 Ensembl 87 determines the distances and transcript annotations here. Intergenic names "
                        "can differ between the caller and the published schematic. Exact historical base positions are unreported.")
    return dict(passing_fusions=passing["rows"],discarded_fusions=discarded["rows"],
                source_named_partner_rows={"passing":len(passing["reported_partner_pair_rows"]),
                                           "discarded":len(discarded["reported_partner_pair_rows"])},
                regional_candidates_by_table=dict(Counter(h["table"] for h in rows)), passing_regional_rows=kept,
                passing_rows_matching_transcript_features=len(matching),
                exact_split_templates_by_matching_row={str(h["row"]):h["exact_split_template_names"] for h in matching},
                source_interpretation=interpretation, independent_regional_unique_templates=evidence["unique_regional_split_templates"],
                gene_and_strand_reconstruction="Associates both fusion breakpoints with the two expected genomic regions regardless of the caller's gene labels.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--study", type=Path, required=True)
    cli.add_argument("--figures", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args=cli.parse_args()
    record=json.loads(args.study.read_bytes())
    panel=json.loads(args.figures.read_bytes())["P089"]
    if record["paper"]!="P089" or set(record["results"])!={"SUDHL6","RCK8"}:
        raise ValueError("Provide the completed two-cell-line P089 study record")
    result=dict(paper="P089",doi=record["doi"], source_panel=record["author_panel"],
                study_sha256=hashlib.sha256(args.study.read_bytes()).hexdigest(),
                source_figures_sha256=hashlib.sha256(args.figures.read_bytes()).hexdigest(),
                cell_lines={k:dict(published_features=panel[k]["source_features"],**endpoints(k,v))
                            for k,v in record["results"].items()})
    with args.out.open("x",encoding="utf-8") as out:
        json.dump(result,out,indent=2,ensure_ascii=False)
        out.write("\n")
