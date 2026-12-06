"""Compare complete GBM39 graph/walk tables with AA v1.6.r2, original summaries, and BEDTools."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys


REVISION = "c3350be450bd24bbd34891428be1dce1c78a059b"


def table(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def checked(args, **kwargs):
    return subprocess.run([str(x) for x in args], check=True, capture_output=True, text=True, **kwargs).stdout


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()


def oracle(source, repository, graph, cycles, reference):
    # Only vertex coordinates and the original size() operation are used in this check.
    os.environ["AA_DATA_REPO"] = str(repository)
    sys.path.insert(0, str(source))
    import global_names
    global_names.REF = reference
    from breakpoint_graph import breakpoint_edge, breakpoint_graph, graph_decomposition

    b = breakpoint_graph(graphfile=str(graph))
    d = graph_decomposition(file_content=cycles.read_text())
    sequence, adj, expected_loaded = [], [], []
    for line in graph.read_text().splitlines():
        f = line.split("\t")
        kind = f[0]
        if kind == "sequence":
            _, left, right, *rest = f
            e = breakpoint_edge(left + "->" + right, edge_type="sequence")
            sequence.append([e.v1.chrom, e.v1.pos, e.v2.pos, e.v1.strand, e.v2.strand, *rest,
                             abs(e.v2.pos-e.v1.pos) + 1])
            expected_loaded.append((str(e), float(rest[0])))
        elif kind in ("source","discordant","breakpoint","concordant"):
            e = breakpoint_edge(f[1], edge_type="concordant" if kind == "concordant" else "discordant")
            adj.append([kind, e.v1.chrom, e.v1.pos, e.v1.strand, e.v2.chrom, e.v2.pos, e.v2.strand,
                        *f[2:], e.type()])
            if e.type() != "source":
                expected_loaded.append((str(e),float(f[2])))
    actual_loaded = [(str(e),cn) for e,cn in b.copy_count.items() if e is not None]
    assert Counter(actual_loaded) == Counter(expected_loaded)
    regions = lambda records: [[r.info[0],r.chrom,r.start,r.end,r.size()] for r in records]
    original_walks = []
    for identity, cn, steps in d.cycle_dict.values():
        positions = []
        for seg, strand in steps:
            if seg == "0":
                positions.append((seg,strand,"","","",0))
            else:
                r = d.segment_dict[seg]
                first,last = (r.start,r.end) if strand == 1 else (r.end,r.start)
                positions.append((seg,strand,r.chrom,first,last,r.size()))
        original_walks.append({"id":identity, "cn":cn, "steps":positions})
    print(json.dumps(dict(sequence=sequence, adj=adj, intervals=regions(d.ilist),
                          segments=regions(d.segment_list), walks=original_walks, loaded=len(actual_loaded))))


def sign(value):
    return {1:"+", -1:"-"}[value]


def ordered_rows(records):
    return [list(row.values()) for row in records]


def compare_case(args, folder, graph, repeats):
    prefix = graph.name.removesuffix("_graph.txt")
    build = graph.parent.parent.name
    cycles = graph.with_name(prefix + "_cycles.txt")
    cmd = [args.python, "-B", __file__, "oracle", str(args.aa_source), str(args.aa_data_repo), str(graph), str(cycles), build]
    expected = json.loads(checked(cmd))
    dest = folder / (prefix + "-inspect")
    checked([args.java, "-jar", args.jar, "ampliconarchitect", "inspect", "--graph", graph, "--cycles", cycles, "--out", dest], cwd=folder)
    seq, adj = [], []
    for i,(chrom,start,end,s1,s2,*rest) in enumerate(expected["sequence"],1):
        seq.append([i,chrom,start,end,sign(s1),sign(s2),*rest])
    for i,(kind,c1,p1,s1,c2,p2,s2,*rest) in enumerate(expected["adj"],1):
        adj.append([i,kind,c1,p1,sign(s1),c2,p2,sign(s2),*rest])
    walks, steps = [], []
    for walk in expected["walks"]:
        pos = walk["steps"]
        genomic = [r for r in pos if r[0] != "0"]
        walks.append([walk["id"],walk["cn"],"open" if len(genomic)<len(pos) else "closed",len(pos),
                      len(genomic),len({r[0] for r in genomic}),sum(r[-1] for r in genomic)])
        for i,(seg,strand,*rest) in enumerate(pos,1):
            steps.append([walk["id"],i,seg,sign(strand),*rest])
    for name, rows in [("sequence-edges", seq),("breakpoint-edges", adj),("intervals", expected["intervals"]),
                       ("segments", expected["segments"]),("walks",walks),("walk-steps",steps)]:
        got = ordered_rows(table(dest/(name+".tsv")))
        if name == "walks":
            for rec in got:
                rec[1] = str(float(rec[1]))
        assert got == [[str(c) for c in row] for row in rows], (prefix, name)
    metrics = {r["metric"]:float(r["value"]) for r in table(dest/"summary.tsv")}
    aid = prefix.rsplit("_amplicon",1)[1]
    original = graph.parent / (prefix.rsplit("_amplicon",1)[0] + "_summary.txt")
    summary = dict(re.findall(r"^\[amplicon" + aid + r"\] ([^=\n]+) = ([^\n]*)", original.read_text(), re.M))
    assert all(metrics[k] == float(summary[k]) for k in ("TotalIntervalSize","AmplifiedIntervalSize","AverageAmplifiedCopyCount")),prefix
    assert len(seq) == int(summary.get("#SeqenceEdges",summary.get("#SequenceEdges")))
    assert sum(r[1] in ("discordant","breakpoint") for r in adj) == int(summary["#BreakpointEdges"])
    case = {"assembly":build, "amplicon":int(aid), "graph_edges_loaded_by_original":expected["loaded"],
            "sequence_edges":len(seq), "adjacencies":len(adj), "source_rows":sum(row[-1]=="source" for row in adj),
            "intervals":len(expected["intervals"]), "segments":len(expected["segments"]), "walks":len(walks),
            "ordered_steps":len(steps), "open":sum(x[2]=="open" for x in walks),
            "all_native_table_fields_equal":True,"archived_summary_fields_equal":5}
    if build == "GRCh38":
        bb = folder / (prefix + "-bedtools.bed")
        supported = [row for row in adj if row[1] in ("discordant","breakpoint") and row[-1] != "source"]
        points = [f"{row[base]}\t{row[base+1]}\t{row[base+1]+1}\t{row[0]}" for row in supported for base in (2,5)]
        bb.write_text("".join(x+"\n" for x in points))
        bedtools = checked([args.bedtools,"intersect","-a",bb,"-b",repeats,"-c"])
        counts = [int(x.split()[-1]) for x in bedtools.splitlines()]
        native = folder/(prefix+"-overlap")
        checked([args.java,"-jar",args.jar,"ampliconarchitect","junction-overlap","--graph",graph,"--repeats",repeats,"--out",native],cwd=folder)
        got = table(native/"junction-overlaps.tsv")
        assert len(counts) == 2*len(supported) == 2*len(got)
        for i,(row,src) in enumerate(zip(got,supported)):
            p,q = counts[2*i:2*i+2]
            assert list(row.values()) == [*map(str,src[:8]),str(p),str(q),str(bool(p or q)).lower(),str(bool(p and q)).lower()]
        case["repeat_overlap"] = {"rows":len(got),"positive_endpoints":sum(x>0 for x in counts),
                                  "either_end":sum(x["either_end"]=="true" for x in got),"ordered_endpoint_counts_exact":True}
    return case


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("aa-source","aa-data-repo","published","repeats","jar","work","receipt","python"):
        p.add_argument("--"+arg,required=True,type=Path)
    p.add_argument("--java",default="java")
    p.add_argument("--bedtools",default="bedtools")
    args = p.parse_args()
    args.work.mkdir(exist_ok=False,parents=True)
    cases = [compare_case(args,args.work,f,args.repeats) for f in sorted(args.published.glob("*/*AA_results/*_graph.txt"))]
    assert len(cases) == 7 and {r["assembly"] for r in cases} == {"hg19","GRCh38"}
    # Both boundaries, duplicate rows and self-adjacencies are discriminated in an additional short BEDTools control.
    graph = args.work/"boundary_graph.txt"
    graph.write_text("source\tchr1:-1-->chr1:0-\t1\nconcordant\tchr1:9+->chr1:10-\t1\n"
                     "discordant\tchr1:0-->chr1:10+\t1\nbreakpoint\tchr1:5+->chr2:10-\t1\n"
                     "discordant\tchr1:10+->chr1:10+\t1\n")
    bed = args.work/"boundary.bed"
    bed.write_text("chr1\t0\t5\nchr1\t0\t5\nchr1\t10\t15\nchr2\t9\t10\n")
    ends = args.work/"points.bed"
    ends.write_text("chr1\t0\t1\nchr1\t10\t11\nchr1\t5\t6\nchr2\t10\t11\nchr1\t10\t11\nchr1\t10\t11\n")
    counts = [int(l.split()[-1]) for l in checked([args.bedtools,"intersect","-a",ends,"-b",bed,"-c"]).splitlines()]
    out = args.work/"synthetic-overlap"
    checked([args.java,"-jar",args.jar,"ampliconarchitect","junction-overlap","--graph",graph,"--repeats",bed,"--out",out],cwd=args.work)
    observed = [int(row[k]) for row in table(out/"junction-overlaps.tsv") for k in ("from_repeat_hits","to_repeat_hits")]
    assert observed == counts == [2,1,0,0,1,1]
    receipt = {"status":"PASS","jar_sha256":digest(args.jar),"original_source_commit":REVISION,"cases":cases,
               "source_release":"AmpliconSuite-pipeline 9b6cf5696ddc7e6d9bb8bea3ee15dd11cd04ce94 GBM39_FF-8",
               "repeat_records":sum(1 for line in args.repeats.open() if line.strip()), "repeat_bed_sha256":digest(args.repeats),
               "bedtools_version":checked([args.bedtools,"--version"]).strip(),"boundary_endpoint_counts":counts,
               "graph_reader_note":"Source endpoints have no sequence vertex. Each such row is independently compared using the upstream edge constructor and the original graph text."}
    args.receipt.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["oracle"]:
        oracle(*[Path(x) for x in sys.argv[2:6]],sys.argv[6])
    else:
        main()
