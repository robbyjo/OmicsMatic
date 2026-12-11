"""Build or compare public controls for the Mondrian WDL file and record projections."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
from pathlib import Path
from itertools import zip_longest


def text(path, mode="rt"):
    return (gzip.open if path.suffix == ".gz" else open)(path, mode, encoding="utf-8", newline="")


def write_control(directory):
    directory.mkdir(parents=True, exist_ok=True)
    with text(directory / "tagged-reads.tsv", "wt") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        fields = [(11, "first", "++a:CB_A:CB_unused", False), (2, "second", "a:CB_A", False),
                  (11, "second", "a:CB_A", False), (11, "first", "+b:CB_A", True),
                  (11, "first", "b:CB_A", False), (11, "first", "b:CB_B", False),
                  (2, "first", "untagged", False), (2, "first", "c:CB_C", True),
                  (2, "second", "d:CB_.", False), (3, "second", "d:CB_D", True)]
        for i, (prediction, lib, comment, flag) in enumerate(fields):
            writer.writerow((prediction, lib, i, 1, "A", "!", comment, flag))
    with text(directory / "all-types.tsv", "wt") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("prediction_id","chromosome_1","position_1","strand_1","chromosome_2","position_2",
                         "strand_2","type","rearrangement_type","num_reads"))
        cases = [("deletion", "22", 100, "-", "22", 90, "+"), ("duplication", "22", 80, "-", "22", 110, "+"),
                 ("inversion", "21", 111, "+", "21", 113, "+"), ("foldback", "21", 111, "-", "21", 113, "-"),
                 ("translocation", "20", 101, "+", "22", 114, "-"), ("translocation", "20", 104, "-", "22", 116, "+"),
                 ("duplication", "20", 9, "-", "20", 9, "+")]
        for i, (kind, *ends) in enumerate(cases):
            writer.writerow([str(i), *ends, kind, "observed-control", 7 + i])


def append_missing(source, destination):
    with text(source) as src, text(destination, "wt") as dest:
        reader = csv.reader(src, delimiter="\t")
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        header = next(reader)
        assert "rearrangement_type" not in header
        writer.writerow(header + ["rearrangement_type"])
        for row in reader:
            assert len(row) == len(header)
            writer.writerow(row + ["."])


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for piece in iter(lambda: f.read(1024 * 1024), b""):
            h.update(piece)
    return h.hexdigest()


def compare_counts(source, original, native):
    with text(source) as f:
        c = collections.Counter()
        independent = collections.defaultdict(set)
        for row in csv.reader(f, delimiter="\t"):
            c["input_rows"] += 1
            if row[7].lower() in ("true", "1"):
                c["filtered_rows"] += 1
                continue
            bits = row[6].lstrip("+").split(":CB_")
            if len(bits) < 2:
                c["unfiltered_missing_cell_delimiter"] += 1
                continue
            c["tagged_unfiltered_rows"] += 1
            independent[int(row[0]), bits[1]].add(bits[0])
    fields = ["prediction_id", "cell_id", "read_count"]
    expected = [(str(pred), cell, str(len(independent[pred,cell]))) for pred,cell in sorted(independent)]
    with text(original) as f, text(native) as g:
        raw, obs = csv.reader(f), csv.reader(g,delimiter="\t")
        assert next(raw) == next(obs) == fields
        original_rows = list(map(tuple,raw))
        native_rows = list(map(tuple,obs))
    assert original_rows == native_rows == expected
    return dict(c, compared_groups=len(expected), unique_read_count=sum(len(x) for x in independent.values()),
                native_sha256=digest(native), source_sha256=digest(source), all_rows_exact=True)


def compare_records(source, original, native, allow_missing):
    counts = collections.Counter()
    with text(source) as f:
        header = csv.DictReader(f, delimiter="\t")
        assert ("rearrangement_type" not in header.fieldnames) == allow_missing
        for row in header:
            counts[row["type"]] += 1
    n = symbolic = breakends = 0
    body = hashlib.sha256()
    with text(original) as f, text(native) as g:
        native_fields = next(csv.reader([next(g)], delimiter="\t"))
        assert native_fields[:9] == ["#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT"]
        upstream = (line.rstrip("\r\n") for line in f if not line.startswith("#"))
        java = (line.rstrip("\r\n") for line in g)
        for a,b in zip_longest(upstream, java):
            assert a is not None and a == b, "VCF record mismatch at row {}".format(n + 1)
            fields = b.split("\t")
            tags = dict(x.split("=",1) for x in fields[7].split(";") if "=" in x)
            assert len(fields)==10 and fields[9]=="./.:2"
            if allow_missing:
                assert tags["rearrangement_TYPE"]=="."
            if tags["SVTYPE"]=="BND":
                assert tags["MATEID"]==fields[2]
                breakends += 1
            else:
                symbolic += 1
            n += 1
            body.update((b+"\n").encode())
    assert n == sum(v * (1 if k in ("deletion","duplication") else 2) for k,v in counts.items())
    return dict(prediction_rows=sum(counts.values()), by_input_type=counts, records=n, symbolic_records=symbolic,
                breakend_records=breakends, reference_and_native_body_sha256=body.hexdigest(),
                source_sha256=digest(source), all_ten_fields_exact=True, missing_rearrangement_column=allow_missing)


def compare_manifest(source, native, checked):
    obj=json.loads(source.read_text())
    wf=next(iter(obj)).split(".")[0]
    expected=[]
    def emit(role,path,sample="",cell="",flowcell="",lane="",name="",version=""):
        if checked and "://" not in path:
            path=str((source.parent / path).resolve(strict=True))
        expected.append((wf,sample,cell,flowcell,lane,name,version,role,path))
    def emit_ref(ref,prefix):
        for k,v in ref.items():
            if k not in {"genome_name","genome_version"} and v is not None:
                emit(prefix+"."+k,v,name=ref.get("genome_name",""),version=ref.get("genome_version",""))
    emit_ref(obj[wf+".reference"],"reference")
    if wf=="AlignmentWorkflow":
        for ref in obj[wf+".supplementary_references"]:
            emit_ref(ref,"supplementary_reference")
        emit("metadata_yaml",obj[wf+".metadata_yaml"])
        for cell in obj[wf+".fastq_files"]:
            for lane in cell["lanes"]:
                for k in ["fastq1","fastq2"]:
                    emit(k,lane[k],cell=cell["cell_id"],flowcell=lane["flowcell_id"],lane=lane["lane_id"])
    else:
        for k in ("normal_bam","normal_bai"):
            emit(k,obj[wf+"."+k])
        if wf=="DestructWorkflow":
            for k in ("tumour_bam","tumour_bai","metadata_input"):
                emit(k,obj[wf+"."+k],sample=obj[wf+".sample_id"])
        else:
            for sample in obj[wf+".samples"]:
                for k in ("tumour","tumour_bai","metadata_input"):
                    emit(k,sample[k],sample=sample["sample_id"])
    with text(native) as f:
        reader=csv.reader(f,delimiter="\t")
        assert next(reader)==["workflow","sample_id","cell_id","flowcell_id","lane_id","genome_name","genome_version","role","path"]
        actual=list(map(tuple,reader))
    assert collections.Counter(expected)==collections.Counter(actual)
    return dict(workflow=wf, matched_file_roles=len(expected), matched_unique_paths=len({r[-1] for r in actual}),
                sample_ids=len({r[1] for r in actual if r[1]}), cells=len({r[2] for r in actual if r[2]}),
                lane_groups=len({r[2:5] for r in actual if r[2]}), local_files_checked=checked, exact_roles_and_paths=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["controls","append-missing","counts","records","manifest"])
    p.add_argument("source",type=Path)
    p.add_argument("--original",type=Path)
    p.add_argument("--native",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--missing",action="store_true")
    p.add_argument("--checked",action="store_true")
    a=p.parse_args()
    if a.mode=="controls":
        return write_control(a.source)
    if a.mode=="append-missing":
        return append_missing(a.source,a.out)
    if a.mode=="counts":
        result=compare_counts(a.source,a.original,a.native)
    elif a.mode=="records":
        result=compare_records(a.source,a.original,a.native,a.missing)
    else:
        result=compare_manifest(a.source,a.native,a.checked)
    with a.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2); f.write("\n")
    print(json.dumps(result))


if __name__=="__main__":
    main()
