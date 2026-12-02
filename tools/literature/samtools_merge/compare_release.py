"""Compare packaged coordinate merging with the original SAMtools 1.24 regression."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.request import urlopen

COMMIT = "dc71c7274044d1050ccb64901731373ec7e915b6"
URL = "https://raw.githubusercontent.com/samtools/samtools/" + COMMIT + "/test/"
FILES = {
    "dat/test_input_1_a.sam":"118cde86ba54fff6b3a45e35ae1d6d4f509e73c9e374bc7004c8e19353acfdeb",
    "dat/test_input_1_b.sam":"9ea81d45c1722ab151300f4b78a484f188934ed996969b6f61fb97d931a6ad8e",
    "dat/test_input_1_c.sam":"a46cf89c10fb019687a3bee87b8c5f55dbdcc77e53afefba8dfc71b2b30b28d8",
    "dat/test_input_1_a.bam":"48308cf909d579c36c42b7fb253d1d9ecad3ac1fdcee8f1079c572981a8451e3",
    "dat/test_input_1_b.bam":"ec7330d1c87843033915b56db30a7388614ca34638e9bf0a92c2cc87aff027bb",
    "dat/test_input_1_c.bam":"020dfb45038f6695cbb919b0fb6f35a23cb175ebd70496168e6fb7850c5c81bc",
    "merge/2.merge.expected.sam":"e7024530748e43ac81ffc73483a198c175fb9979783d2f346e37860da69d976d",
}


def checked(args):
    p = subprocess.run(list(map(str, args)), capture_output=True, check=False)
    if p.returncode:
        raise RuntimeError(p.stderr.decode(errors="replace")+p.stdout.decode(errors="replace"))
    return p.stdout


def lines(data):
    return [line for line in data.decode("utf-8").splitlines() if not line.startswith("@PG\t")]


def compare(java, jar, exe, target):
    target.mkdir(parents=True, exist_ok=False)
    for key, digest in FILES.items():
        with urlopen(URL + key, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Official regression file changed: "+key)
        (target/Path(key).name).write_bytes(data)
    expected = lines((target/"2.merge.expected.sam").read_bytes())
    reference_reads = [line for line in expected if not line.startswith("@")]
    results = []
    for ext in ("sam", "bam"):
        inputs = target/(ext+".txt")
        inputs.write_text("".join("test_input_1_"+q+"."+ext+"\n" for q in "abc"), encoding="utf8")
        output = target/(ext+"-output")
        checked([java,"-jar",jar,"hts-tools","--method","sam-merge","--input",inputs,
                 "--out",output,"--samtools",exe,"--seed","1"])
        actual = lines(checked([exe,"view","--no-PG","-h",output/"alignment.bam"]))
        # The release suite removes @PG header lines. Keep the per-record PG tags,
        # @RG headers, reference dictionary, optional fields, order and comments.
        if actual != expected:
            first = next(((a,b) for a,b in zip(actual,expected) if a!=b),None)
            raise ValueError(f"Official output differs for {ext}: {first}; lengths {len(actual)} and {len(expected)}")
        metrics = dict(line.split("\t") for line in (output/"results.tsv").read_text().splitlines()[1:])
        if int(metrics["output_records"]) != len(reference_reads) or metrics["input_records"] != metrics["output_records"]:
            raise ValueError("Unexpected read count")
        if int(metrics["unresolved_input_rg_pg_tags"]) != 5 or not (output/"WARNINGS.md").is_file():
            raise ValueError("Missing orphan program-tag warning")
        results.append(dict(format=ext, matched_lines=len(actual), records=len(reference_reads),
                            source_read_groups=sum(l.startswith("@RG\t") for l in expected),
                            orphan_program_tags_removed=5, exact_upstream_comparison=True))
    with jar.open("rb") as binary:
        jar_digest=hashlib.file_digest(binary,"sha256").hexdigest()
    result=dict(source_commit=COMMIT,source_url=URL,source_sha256=FILES,
                runtime=checked([exe,"--version"]).decode().splitlines()[:2],cases=results,
                upstream_comparison="Exact expected SAM lines after the original regression's @PG-header exclusion. Per-record RG/PG tags are compared.",
                jar_sha256=jar_digest)
    (target/"comparison.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("java","jar","samtools","target"): p.add_argument(name,type=Path)
    opts=p.parse_args()
    print(json.dumps(compare(opts.java.resolve(),opts.jar.resolve(),opts.samtools.resolve(),opts.target.resolve()),indent=2))
