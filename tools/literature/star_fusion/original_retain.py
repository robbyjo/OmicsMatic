"""Keep measured cell-line inputs and source results privately, with a complete member-by-member readback."""
from pathlib import Path
import hashlib
import json
import os
import sys
import tarfile
from original_compare import PROFILES
from original_profiles import RUNTIME, SAMPLES
from original_references import digest, save


def main(stage, jar=None):
    os.umask(0o077)
    records = {}
    def include(key, p):
        if not p.is_file():
            raise FileNotFoundError(p)
        records[key] = p

    comparison = json.loads((stage / "ORIGINAL-COMPARISON.json").read_text())
    sha = digest(jar) if jar else comparison["jar_sha256"]
    assert comparison["status"] == "PASS" and comparison["jar_sha256"] == sha
    for sample in SAMPLES.values():
        for side in (1, 2):
            filename = f"{sample}_{side}.fq.gz"
            include("published-inputs/" + filename, RUNTIME / "testing/data" / filename)
    for mode in ("direct", "packaged"):
        for name in PROFILES:
            base = stage / mode / name
            if mode == "packaged":
                include(f"{mode}/{name}/summary.tsv", base / "summary.tsv")
                base = base / "original"
            paths = list(base.glob("star-fusion.fusion_predictions*.tsv"))
            assert len(paths) >= 2
            for s in ("Chimeric.out.junction", "Aligned.out.bam", "ReadsPerGene.out.tab", "SJ.out.tab"):
                if (base / s).is_file():
                    paths.append(base / s)
            paths.extend(x for x in (base / "star-fusion.preliminary").glob("star-fusion.*") if x.is_file())
            if name in ("inspect", "validate"):
                fi = base / ("FusionInspector-" + name)
                for leaf in ("finspector.FusionInspector.fusions.tsv", "finspector.FusionInspector.fusions.abridged.tsv",
                             "finspector.fusion_inspector_web.html", "finspector.fusion_inspector_web.json",
                             "finspector.consolidated.bam", "finspector.consolidated.bam.bai",
                             "finspector.spanning_reads.bam", "finspector.junction_reads.bam"):
                    assert (fi / leaf).is_file(), (name, leaf)
                    paths.append(fi / leaf)
            for p in paths:
                include(f"{mode}/{name}/" + str(p.relative_to(base)), p)
    for name in ("bt474-missing-carp.log", "inspect-new-igv-compatibility.log",
                 "inspect-modern-reporter-fail/WARNINGS.md", "diagnostics/missing-trinity/caller.log"):
        include("original-diagnostics/" + name, stage / name)
    for name in ("ORIGINAL-COMPARISON.json", "ORIGINAL-DIAGNOSTICS.json", "ORIGINAL-REFERENCES.json", "ORIGINAL-RUNTIME.json"):
        include("provenance/" + name, stage / name)
    keep = Path.home() / ".local/share/omicsmatic/star-fusion/original"
    keep.mkdir(parents=True, exist_ok=True)
    archive = keep / ("observed-cells-" + sha[:12] + ".tar.gz")
    inventory = archive.with_suffix(".members.json")
    expected = {name: digest(p) for name, p in sorted(records.items())}
    pending = archive.with_name(archive.name + ".creating")
    if archive.exists() or inventory.exists():
        raise FileExistsError("A private archive or member inventory already exists")
    with tarfile.open(pending, "x:gz", dereference=True) as stream:
        for key in sorted(records):
            stream.add(records[key], arcname=key, recursive=False)
    with tarfile.open(pending, "r:gz") as stream:
        verified = {e.name: hashlib.file_digest(stream.extractfile(e), "sha256").hexdigest() for e in stream if e.isfile()}
    assert expected == verified
    pending.rename(archive)
    save(inventory, expected)
    save(stage / "ORIGINAL-RETENTION.json", dict(status="PASS", jar_sha256=sha,
         private_archive="$HOME/.local/share/omicsmatic/star-fusion/original/" + archive.name,
         archive_bytes=archive.stat().st_size, archive_sha256=digest(archive), members=len(verified),
         member_inventory=inventory.name, member_inventory_sha256=digest(inventory), all_members_fully_reread=True,
         includes="Eight published FASTQ mates, measured discovery and preliminary evidence, molecular alignments, FusionInspector primary reports and viewer products, verified dependencies and diagnostic controls."))
if __name__ == "__main__":
    main(*[Path(a).resolve() for a in sys.argv[1:]])
