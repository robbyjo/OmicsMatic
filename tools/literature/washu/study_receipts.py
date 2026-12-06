"""Assemble verified public source generations and compact read-only scientific comparisons."""
import argparse
import json
from pathlib import Path


def read(path):
    return json.loads(path.read_text())


def references(directory):
    groups=["roadmap","4dn","geo","comparative","cortex","metadata","P046","H1","H1-archive"]
    results={group:read(directory/f"lock-{group}.json") for group in groups}
    entries=[row for group in groups for row in results[group]]
    assert len({row["uri"] for row in entries})==len(entries)
    assert all(row["full_generation_readback_verified"] and row["restore"][-2]==row["uri"]+"#"+row["generation"] for row in entries)
    return dict(status="PASS",objects=len(entries),bytes=sum(row["bytes"] for row in entries),
                scope="Unmodified publicly deposited reference tracks, published figures, portal source and accession metadata.",
                groups=results)


def scientific(args):
    states=read(args.states)
    contact_cases=[read(path) for path in args.contacts]
    contacts=contact_cases[0].copy()
    contacts["contacts"]=[case for report in contact_cases for case in report["contacts"]]
    assert all(r["jar_sha256"]==contacts["jar_sha256"] and r["status"]=="PASS" for r in contact_cases)
    inset=read(args.inset)
    align=read(args.alignments)
    session=read(args.session)
    figures=read(args.figures)
    h1=read(args.h1)
    assert all(x["status"]=="PASS" for x in [states,contacts,inset,align,session,figures,h1])
    assert states["tracks"]==127 and len(inset["rows"])==4 and len(contacts["contacts"])==10
    assert len(align["alignments"])==14 and len(session["longrange"])==4 and len(figures["figure_calibration"])>=24
    out=dict(status="PASS",jar_sha256=contacts["jar_sha256"],native_producers=dict(states=states["jar_sha256"],contacts=contacts["jar_sha256"],
        alignments=align["jar_sha256"],session_unindexed=session["jar_sha256"],h1_states=h1["jar_sha256"]),
        p003=h1,
        p089=dict(contacts=contacts["contacts"],figure_calibration=figures["figure_calibration"],
                  scope=contacts["figure_scope"],reported_score_range=contacts["score_range"]),
        p126=dict(states=states,printed_inset=inset),
        p053=align,p046=dict(session=session,indexed_comparison="NATIVE-CONTACT-INDEXED.json"))
    def direct(study):
        return read(args.original_dir/study/"source-state.json")
    def summed(rows,key):
        return sum(row[key] for row in rows if row[key] is not None)
    layers=[r for r in direct("P126_states")["records"] if r["type"]=="categorical"]
    full=next(q["label"] for q in states["regions"] if q["label"]=="full_locus_control")
    assert len(layers)==127 and summed(layers,"visible")==sum(states["state_counts"][full].values())
    out["p126"]["original_browser"]=dict(tracks=len(layers),expanded_region_records=summed(layers,"source"),
                                          exact_view_records=summed(layers,"visible"))
    out["p003"]["original_browser"]=[r for r in direct("P003_fig7f")["records"] if r["type"]!="ruler"]
    labels={"1e-DGKB":"P053_etv1","5h-FOXP2":"P053_foxp2","5h-RYR3":"P053_ryr3"}
    for row in out["p053"]["alignments"]:
        if row["mode"]=="rough":
            d=direct(labels[row["panel"]])
            t=next(t for t in d["records"] if t["type"]=="genomealign" and row["query_genome"] in t["name"])
            c,a,b=t["query"][0]
            assert c==row["printed_query_chrom"] and f"{c}:{a}-{b}" in d["track_text"]
            row.update(original_display_query=[c,a,b],original_display_start_difference_bp=a-row["printed_start"],
                       original_display_end_difference_bp=b-row["printed_end"])
    out["p053"]["original_atac"]=[r for r in direct("P053_atac")["records"] if r["type"]=="bigwig"]
    for panel,chrom in {"5b":"chr12","5c":"chr18","5d":"chr9"}.items():
        d=next(r for r in direct("P089_"+chrom)["records"] if r["type"]=="hic")
        rec=next(r for r in out["p089"]["contacts"] if r["view"]==panel and r["normalization"]=="NONE")
        rec.update(original_browser_fetch_records=d["source"],original_browser_overlapping_view_records=d["visible"],
                   overlapping_left_partial_bin_records=d["visible"]-rec["contact_rows"])
    for row in out["p046"]["session"]["longrange"]:
        rec=next(v for v in direct("P046_session")["records"] if v["name"]==row["track"])
        assert rec["source"]==row["precise_visible_rows"]
        row.update(original_browser_source_records=rec["source"],original_both_anchors_visible=rec["visible"])
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="operation",required=True)
    reference=sub.add_parser("references")
    reference.add_argument("directory",type=Path)
    study=sub.add_parser("study")
    for k in ["states","inset","alignments","session","figures","h1"]:
        study.add_argument("--"+k,type=Path,required=True)
    study.add_argument("--contacts",nargs="+",type=Path,required=True)
    study.add_argument("--original-dir",type=Path,required=True,help="Independent original WashU source-state outputs from the original browser comparison.")
    for p in (study,reference):
        p.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    value=references(a.directory) if a.operation=="references" else scientific(a)
    a.out.write_text(json.dumps(value,indent=2)+"\n")
