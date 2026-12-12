"""Extract original P234 gene clusters while preserving deposited sample and gene order."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tarfile


def digest(data):
    return hashlib.sha256(data).hexdigest()


def table(folder, source, member):
    with tarfile.open(folder/source, "r:gz") as archive:
        item = archive.getmember(member)
        assert item.isfile()
        text = archive.extractfile(item).read()
    reader = csv.reader(io.StringIO(text.decode()),delimiter="\t")
    return next(reader), list(reader), {"archive":source,"member":member,"bytes":len(text),"sha256":digest(text)}


def sample_matrix(path,header,ids,rows):
    assert len(ids) == len(set(ids)) and all(len(row)==len(header) for row in rows)
    with path.open("w",encoding="utf-8",newline="") as dest:
        output=csv.writer(dest,delimiter="\t",lineterminator="\n")
        output.writerow(["sample",*ids])
        for sample, values in zip(header,zip(*rows),strict=True):
            output.writerow([sample,*values])
    return digest(path.read_bytes())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--tissue",default="Whole_Blood")
    parser.add_argument("--all",action="store_true",help="Export every cluster in the tissue in original row order")
    args=parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9_]+",args.tissue):
        parser.error("Specify an exact tissue identifier.")
    t=args.tissue
    h, clustering, cl=table(args.sources,"clusters.tar.gz",f"clusters/{t}.clusters.txt")
    cluster_rows=[dict(zip(h,row,strict=True)) for row in clustering]
    gene_header, expression, ex=table(args.sources,"expression_inputs.tar.gz",f"expression_inputs/{t}.v8.cluster_genes.bed")
    pc_header, pcs, pc=table(args.sources,"pc_inputs.tar.gz",f"pc_inputs/{t}.pcs.bed")
    assert gene_header==pc_header and gene_header[:4]==["#chr","start","end","gene_id"]
    samples=gene_header[4:]
    assert len(samples)==len(set(samples)) and all(samples)
    genes_by_id={r[3]:r[4:] for r in expression}
    pcs_by_id={r[3]:r[4:] for r in pcs}
    assert len(genes_by_id)==len(expression) and len(pcs_by_id)==len(pcs)
    selection=[cluster_rows[0]]
    for size in (2,3):
        row=next(c for c in cluster_rows if int(c["num_genes"])==size)
        if row not in selection:
            selection.append(row)
    if args.all:
        selection=cluster_rows
    args.out.mkdir(parents=True,exist_ok=False)
    records=[]
    for i, cluster in enumerate(selection,1):
        name=cluster["cluster_id"];genes=name.split("_")
        assert len(genes)==int(cluster["num_genes"])
        expected_gene_ids=[name+"_e_"+gene for gene in genes]
        expected_pc_ids=[name+"_pc"+str(j) for j in range(1,len(genes)+1)]
        root=args.out/(f"cluster-{i:04}" if args.all else f"cluster-{i:02}");root.mkdir()
        input_hash=sample_matrix(root/"matrix.tsv",samples,genes,[genes_by_id[g] for g in expected_gene_ids])
        pc_hash=sample_matrix(root/"deposited-pcs.tsv",samples,["PC"+str(j) for j in range(1,len(genes)+1)],
                              [pcs_by_id[g] for g in expected_pc_ids])
        records.append({"panel":root.name,"cluster_id":name,"samples":len(samples),"gene_count":len(genes),
                        "gene_order":genes,"source_cluster_ordinal":cluster_rows.index(cluster)+1,
                        "matrix_sha256":input_hash,"pc_matrix_sha256":pc_hash,"original_pc_ids":expected_pc_ids})
    if args.all:
        assert sum(r["gene_count"] for r in records)==len(expression)==len(pcs)
    with (args.out/"index.tsv").open("w",encoding="utf-8",newline="") as dest:
        output=csv.writer(dest,delimiter="\t",lineterminator="\n")
        output.writerow(["panel","matrix","deposited","cluster_id","samples","genes"])
        for row in records:
            panel=row["panel"]
            output.writerow([panel,panel+"/matrix.tsv",panel+"/deposited-pcs.tsv",row["cluster_id"],row["samples"],row["gene_count"]])
    summary={"tissue":t,"deposited_clusters":len(cluster_rows),"deposited_gene_rows":len(expression),
             "deposited_pc_rows":len(pcs),"samples":len(samples),"sample_order_sha256":digest(("\n".join(samples)+"\n").encode()),
             "selection":"All source clusters in original row order." if args.all else "First deposited cluster and first clusters of size two and three, deduplicated in that order.",
             "members":[cl,ex,pc],"panels":records}
    (args.out/"panels.json").write_text(json.dumps(summary,indent=2)+"\n")


if __name__=="__main__":
    main()
