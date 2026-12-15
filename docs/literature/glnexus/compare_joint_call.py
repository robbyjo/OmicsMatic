"""Check GLnexus joint calling on four synthetic diploid human gVCFs.

Requires Linux, GLnexus 1.4.1, bcftools, bgzip and tabix. Optional --jar
also compares OmicsMatic's normal command to the direct executable.
"""
import argparse
import hashlib
import json
import subprocess as sp
import tempfile
from pathlib import Path

def make_gvcfs(folder):
    """Construct four fabricated sample callsets with diploid DeepVariant likelihoods."""
    folder.mkdir(parents=True)
    header = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr22,length=50818468>",
        '##ALT=<ID=*,Description="Represents any possible alternative allele">',
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="Last block coordinate">',
    ]
    fields = [
        ("GT", "1", "String", "Diploid genotype"), ("GQ", "1", "Integer", "Genotype quality"),
        ("DP", "1", "Integer", "Read depth"), ("MIN_DP", "1", "Integer", "Minimum block depth"),
        ("AD", "R", "Integer", "Allele depths"), ("PL", "G", "Integer", "Normalized Phred likelihoods"),
    ]
    for key, number, kind, description in fields:
        header.append(f'##FORMAT=<ID={key},Number={number},Type={kind},Description="{description}">')
    sample_ids = ["SYN_A", "SYN_B", "SYN_C", "SYN_D"]
    # None denotes a reference block. "absent" leaves the coordinate uncovered.
    sites = {
        20: [("C", "0/1"), ("G", "0/1"), None, "absent"],
        40: [("T", "1/1"), None, "absent", ("T", "0/1")],
        60: [None, ("C", "1/1"), ("C", "0/1"), None],
        80: [("G", "0/1", "weak"), None, None, None],
    }
    paths = []
    for column, sample in enumerate(sample_ids):
        lines = header + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample]

        def add_reference_block(lo, hi):
            if lo <= hi:
                lines.append(f"chr22\t{lo}\t.\tA\t<*>\t.\tPASS\tEND={hi}\t"
                             "GT:GQ:DP:MIN_DP:PL\t0/0:50:30:30:0,50,100")

        start = 1
        for pos, group in sites.items():
            call = group[column]
            if call is None:
                continue
            add_reference_block(start, pos - 1)
            start = pos + 1
            if call == "absent":
                continue
            allele, gt = call[:2]
            weak = len(call) == 3
            gq = 2 if weak else 50
            if gt == "0/1":
                pl = "2,0,3,50,50,60" if weak else "50,0,50,80,70,100"
                ad = "15,15,0"
            else:
                pl = "100,50,0,120,100,130"
                ad = "0,30,0"
            lines.append(f"chr22\t{pos}\t.\tA\t{allele},<*>\t{gq}\tPASS\t.\t"
                         f"GT:GQ:DP:AD:PL\t{gt}:{gq}:30:{ad}:{pl}")
        add_reference_block(start, 100)
        path = folder / (sample + ".g.vcf.gz")
        with path.open("wb") as writer:
            sp.run(["bgzip", "-c"], input=("\n".join(lines) + "\n").encode(), stdout=writer, check=True)
        sp.run(["tabix", "-p", "vcf", str(path)], check=True)
        paths.append(path)
    (folder / "selected.bed").write_text("chr22\t19\t20\nchr22\t59\t60\n")
    return paths

def text_output(*cmd):
    return sp.check_output(list(map(str, cmd)), text=True)


def record_details(path):
    header = text_output("bcftools", "view", "-h", path).splitlines()
    samples = text_output("bcftools", "query", "-l", path).splitlines()
    records = text_output("bcftools", "view", "-H", path)
    variants = [line.split("\t") for line in records.splitlines()]
    annotations = dict(line[2:].split("=", 1) for line in header if line.startswith("##GLnexus"))
    return samples, variants, annotations, records


def direct_call(executable, folder, config, inputs, bed=None):
    command = [str(executable), "--config", str(config), "--dir", str(folder / "direct.DB"),
               "--threads", "2", "--mem-gbytes", "1"]
    if bed:
        command += ["--bed", str(bed)]
    command += ["--list", str(inputs)]
    with (folder / "direct.bcf").open("wb") as output:
        direct = sp.run(command, stdout=output, stderr=sp.PIPE)
    if direct.returncode:
        raise RuntimeError(direct.stderr.decode(errors="replace"))
    return folder / "direct.bcf"


def hand_check(name, rows):
    expected_sites = {"wgs": [20, 40, 60], "unfiltered": [20, 40, 60, 80],
                      "custom-bed": [20, 60], "no-sites": []}
    assert [int(row[1]) for row in rows] == expected_sites[name]
    expected_gt = {20: ["0/1", "0/2", "0/0", "./."], 40: ["1/1", "0/0", "./.", "0/1"],
                   60: ["0/0", "1/1", "0/1", "0/0"], 80: ["0/1", "0/0", "0/0", "0/0"]}
    for row in rows:
        pos = int(row[1])
        assert row[0] == "chr22" and row[3] == "A"
        keys = row[8].split(":")
        cells = [dict(zip(keys, value.split(":"))) for value in row[9:]]
        assert [c["GT"] for c in cells] == expected_gt[pos]
        if pos == 20:
            assert cells[3]["AD"] == "." and cells[3]["RNC"] == "MM"
            assert row[4] == "C,G" and cells[1]["AD"] == "15,0,15"
            assert cells[1]["PL"] == "50,80,100,0,70,50"
        if pos == 40:
            assert cells[2]["RNC"] == "MM" and cells[2]["DP"] == "."
        if pos in (40, 60):
            homo_alt = cells[0 if pos == 40 else 1]
            assert homo_alt["GQ"] == ("47" if name == "wgs" else "50")
        if pos == 80:
            assert cells[0]["GQ"] == "2"


def run(folder, args):
    inputs = make_gvcfs(folder / "gvcfs")
    listing = folder / "samples.list"
    listing.write_text("".join(str(p) + "\n" for p in inputs))
    empty_interval = folder / "reference_only.bed"
    empty_interval.write_text("chr22\t89\t90\n")
    custom = folder / "unfiltered.yml"
    cases = [("wgs", "DeepVariantWGS", None), ("unfiltered", "DeepVariant_unfiltered", None),
             ("custom-bed", custom, inputs[0].parent / "selected.bed"),
             ("no-sites", "DeepVariantWGS", empty_interval)]
    report = {}
    for name, config, bed in cases:
        case = folder / name
        case.mkdir()
        direct = direct_call(args.glnexus, case, config, listing, bed)
        samples, rows, annotations, rendered = record_details(direct)
        assert samples == ["SYN_A", "SYN_B", "SYN_C", "SYN_D"]
        assert annotations["GLnexusVersion"] == "v1.4.1-0-g68e25e5"
        if name == "unfiltered":
            custom.write_text(annotations["GLnexusConfig"] + "\n")
        hand_check(name, rows)
        result = dict(sites=len(rows), sample_genotypes=len(samples) * len(rows),
                      sample_format_fields=sum(len(row[8].split(":")) * len(samples) for row in rows),
                      decoded_records_sha256=hashlib.sha256(rendered.encode()).hexdigest(),
                      configuration_crc32c=annotations["GLnexusConfigCRC32C"])
        if args.jar:
            output = case / "adapter"
            command = [args.java, "-jar", str(args.jar), "glnexus", "joint-call", "--gvcf-list", str(listing),
                       "--caller-config", str(config), "--threads", "2", "--mem-gbytes", "1",
                       "--glnexus", str(args.glnexus), "--out", str(output), "--no-config", "--no-log"]
            if bed:
                command += ["--bed", str(bed)]
            call = sp.run(command, cwd=case, capture_output=True, text=True)
            if call.returncode:
                raise RuntimeError(call.stdout + call.stderr)
            matched = record_details(output / "cohort.bcf")
            assert matched[0] == samples and matched[3] == rendered
            for k in ("GLnexusVersion", "GLnexusConfigCRC32C", "GLnexusConfig"):
                assert matched[2][k] == annotations[k]
            result["equal_to_direct"] = True
        report[name] = result
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--glnexus", required=True, type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    args.glnexus = args.glnexus.resolve(strict=True)
    if args.jar:
        args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="glnexus-qualification-") as temporary:
        print(json.dumps(run(Path(temporary), args), indent=2))


if __name__ == "__main__":
    main()
