"""Exercise release 2.5 candidate order, locus handling and failure behavior on explicit software controls."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import sys

from match_compare import comparison, sha, SOURCE


def experiment(directory, records, calls, counts, compressed=False):
    directory.mkdir(parents=True)
    vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    vcf += "".join("\t".join(map(str, row)) + "\t.\tPASS\t.\n" for row in records)
    if compressed:
        (directory/"souporcell_merged_sorted_vcf.vcf.gz").write_bytes(gzip.compress(vcf.encode(),mtime=0))
    else:
        (directory/"common_variants_covered.vcf").write_text(vcf, encoding="utf-8")
    clusters = "barcode\tstatus\tassignment\n" + "".join(f"cell{x}\t{call}\t{label}\n" for x,(call,label) in enumerate(calls))
    (directory/"clusters.tsv").write_text(clusters, encoding="utf-8")
    for allele, filename in enumerate(("ref.mtx","alt.mtx")):
        body = "".join(f"{row} {cell} {n[allele]}\n" for row, cells in enumerate(counts,1) for cell,n in enumerate(cells,1))
        header = f"%%MatrixMarket matrix coordinate integer general\n%\n{len(records)} {len(calls)} {sum(map(len,counts))}\n"
        (directory/filename).write_text(header+body,encoding="utf-8")


def main(args):
    if sha(args.original) != SOURCE:
        raise ValueError("The source release digest differs")
    args.work.mkdir(parents=True, exist_ok=False)
    loci = [("1","10","rs1","C","G"),("1","20",".","A","T"),("2","1",".","G","A")]
    first = [("singlet",2),("singlet",0),("doublet","0/2"),("unassigned","NA")]
    second = [("singlet",0),("singlet",7),("doublet","0/7"),("unassigned","NA")]
    # Third row has depth seven for just one cluster, making it ineligible in every pair.
    c1 = [[(11,2),(2,8),(90,10),(1,2)],[(0,13),(7,1),(20,20),(1,2)],[(2,5),(8,3),(20,20),(1,2)]]
    c2 = [[(1,9),(7,2),(90,10),(1,2)],[(7,1),(1,8),(20,20),(1,2)],[(3,5),(6,2),(20,20),(1,2)]]
    results = {}
    cases = [
        ("oriented",loci,loci,c1,c2,2,False), ("compressed",loci,loci,c1,c2,2,True),
        ("equal-and-capped",loci,loci,c1,c1,1,False), ("zero-shared",loci,loci,c1,c2,0,False),
        ("insufficient-depth",loci,loci,[[ (2,1) for _ in first] for _ in loci],c2,1,False),
        ("different-id-or-alt",loci,[("1","10","different","C","A"),*loci[1:]],c1,c2,4,False),
        ("different-ref",loci,[("1","10","rs1","A","G"),*loci[1:]],c1,c2,4,False),
        ("position-width-and-contig", [("1","2",".","C","G"),*loci], [loci[0],loci[-1]], [c1[0],*c1],[c2[0],c2[-1]],2,False),
    ]
    for tag, left, right, a, b, n, zipped in cases:
        base = args.work/tag
        p,q = base/"first", base/"second"
        experiment(p,left,first,a,zipped)
        experiment(q,right,second,b,zipped)
        results[tag] = comparison(args.original,args.jar,p,q,n,base/"check",args.java)
    base = args.work/"oriented"
    results["reverse-experiments"] = comparison(args.original,args.jar,base/"second",base/"first",2,base/"reverse",args.java)

    for tag in ("conflicting-first-chromosome","matrix-coordinates","absent-first-cluster-zero","missing-second-vcf"):
        base = args.work/tag
        p,q = base/"first",base/"second"
        calls = [("singlet",3) if label == 0 else (status,label) for status,label in first] if tag == "absent-first-cluster-zero" else first
        experiment(p,loci,calls,c1)
        experiment(q,[("3","1",".","A","G"),*loci[1:]] if tag == "conflicting-first-chromosome" else loci,second,c2)
        if tag == "matrix-coordinates":
            path=q/"alt.mtx"
            text=path.read_text().replace("1 1 9\n","1 2 9\n",1)
            path.write_text(text,encoding="utf-8")
        if tag == "missing-second-vcf":
            (q/"common_variants_covered.vcf").unlink()
        upstream = subprocess.run([sys.executable,str(args.original),"-1",str(p),"-2",str(q),"-n","1"],capture_output=True)
        run = subprocess.run([args.java,"-jar",str(args.jar),"souporcell","match","--experiment1",str(p),
                             "--experiment2",str(q),"--shared","1","--out",str(base/"packaged")], capture_output=True)
        expected_code = 3 if tag == "missing-second-vcf" else 2
        marker = "SKIP3" if expected_code == 3 else "FAIL2"
        state = "skipped" if expected_code == 3 else "failed"
        notes = (base/"packaged/WARNINGS.md").read_text(encoding="utf-8")
        manifest = (base/"packaged/manifest.yaml").read_text(encoding="utf-8")
        if (upstream.returncode == 0 or run.returncode != expected_code or marker.encode() not in run.stderr
                or marker not in notes or "analysis_status: " + state not in manifest or (base/"packaged/results").exists()):
            raise ValueError("Input diagnostic failed: " + tag)
        results[tag] = dict(original_failed=True, packaged_exit=run.returncode, visible_error=True,
                            warning_record_present=True, manifest_status=state, scientific_results_absent=True)
    receipt = dict(status="passed", sha256_original=SOURCE, jar_sha256=sha(args.jar),
                   scope="Constructed positive and negative software controls. Actual count-matrix comparison has separate evidence.",cases=results)
    (args.work/"controls.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--original",type=Path,required=True)
    cli.add_argument("--jar",type=Path,required=True)
    cli.add_argument("--work",type=Path,required=True)
    cli.add_argument("--java",default="java")
    main(cli.parse_args())
