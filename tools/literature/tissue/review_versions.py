"""Compare the released 2024 wheel with a later checkout that retains the 1.0.1 version string."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
import tempfile
import numpy as np
import pandas as pd


def stream_sha(stream):
    digest = hashlib.sha256()
    for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
        digest.update(chunk)
    return digest.hexdigest()


def sha(path):
    with path.open("rb") as stream:
        return stream_sha(stream)


def compare(root, jar, published_source, new_ref):
    runs={}
    for name in ["Dataset3","Dataset11"]:
        earlier=root/"direct-2024"/name
        later=root/"direct"/name
        a=pd.read_csv(earlier/"intervals.tsv.gz",sep="\t",float_precision="round_trip")
        b=pd.read_csv(later/"intervals.tsv.gz",sep="\t",float_precision="round_trip")
        assert a[["cell","gene","fold","alpha"]].equals(b[["cell","gene","fold","alpha"]])
        diffs={}
        for col in ["observed","predicted","uncertainty","lower","upper"]:
            x=a[col].to_numpy();y=b[col].to_numpy()
            finite=np.isfinite(x)&np.isfinite(y)
            diffs[col]=dict(finite=int(finite.sum()),
                nonfinite_mismatches=int((~finite&~((np.isnan(x)&np.isnan(y))|(x==y))).sum()),
                literal_differences=int((x[finite]!=y[finite]).sum()),
                max_absolute=float(np.max(np.abs(x[finite]-y[finite]),initial=0)))
        same=(a.lower<a.observed)&(a.observed<a.upper)
        same2=(b.lower<b.observed)&(b.observed<b.upper)
        keys=["coverage.tsv","calibration-error.tsv"]
        tabs={n:sha(root/"qualified"/name/n)==sha(root/"qualified-2024"/name/n) for n in keys}
        runs[name]=dict(rows=len(a),numerics=diffs,membership_differences=int((same!=same2).sum()),
                        identical_scientific_tables=tabs)
    formal=json.loads((root/"review-2024-package.json").read_bytes())
    assert formal["jar_sha256"]==sha(jar) and formal["total_intervals"]==sum(v["rows"] for v in runs.values())
    return dict(status="PASS",jar_sha256=formal["jar_sha256"],profiles=runs,
                source_fields_identical=all(not item["literal_differences"] and not item["nonfinite_mismatches"] for run in runs.values() for item in run["numerics"].values()),
                package_comparison=formal,release_source=dict(commit="ffc35998004ecf44eaf2aedf774c2f6a2292e7b9",
                    main_sha256=sha(published_source/"tissue/main.py"),experiments_sha256=sha(published_source/"tissue/experiments.py"),
                    reference="ORIGINAL-REFERENCES.json"),
                later_source=dict(commit="2dd4bd2f5fbb7edcd827c7bea3db8b4108f2e3bf",main_sha256=sha(root/"main.py"),
                    experiments_sha256=sha(root/"experiments.py"),reference=json.loads(new_ref.read_bytes())))


def archive(root,dest):
    os.umask(0o077);dest.mkdir(exist_ok=True,parents=True)
    files=[p for p in (root/"direct-2024").rglob("*") if p.is_file()]
    files.extend((root/"qualified-2024").rglob("*.tsv"))
    files.extend(root/n for n in ["REVIEW-VERSIONS.json","review-2024-package.json"])
    names={p.relative_to(root).as_posix():sha(p) for p in files}
    archive=dest/"mouse-2024-release-intervals.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f:tmp=Path(f.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=2) as t:
                for n in sorted(names):t.add(root/n,arcname=n,recursive=False)
            os.link(tmp,archive)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(archive,"r|gz") as t:
        assert names=={m.name:stream_sha(t.extractfile(m)) for m in t}
    h=sha(archive)
    (dest/"versions-inventory.json").write_text(json.dumps(dict(archive_sha256=h,members=names),indent=2)+"\n")
    return dict(status="PASS",full_member_readback=True,archived_files=len(names),logical_bytes=sum(p.stat().st_size for p in files),archive_sha256=h)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["root","jar","publication_source","source_ref","private_storage"]:p.add_argument(k,type=Path)
    a=p.parse_args();root=a.root.resolve()
    r=compare(root,a.jar,a.publication_source,a.source_ref)
    (root/"REVIEW-VERSIONS.json").write_text(json.dumps(r,indent=2)+"\n")
    (root/"REVIEW-VERSIONS-RETENTION.json").write_text(json.dumps(archive(root,a.private_storage),indent=2)+"\n")
