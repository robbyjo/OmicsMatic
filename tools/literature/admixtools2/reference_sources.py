"""Make an immutable source lock for the published ADMIXTOOLS 2 R distribution."""

import argparse
import hashlib
import json
from pathlib import Path
import tarfile


COMMIT = "b9be65b5e62144c94467ac7868b754a6a00b0e68"
ARCHIVE = "admixtools-b9be65b5.tar.gz"
ARCHIVE_SHA = "1425a44277c3f589ab6d5c210cfdf17449d0fe0bcbe49ee23c0981f0be2d39c4"
CRAN = "https://packagemanager.posit.co/cran/2024-03-03/src/contrib/"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/admixtools2/original-v1/"
DEPENDENCIES = {
    "bit64_4.0.5.tar.gz": "d1384ae265d391726d1d0201fece42c5589eb33a213f6841b637e1592c39d485",
    "bit_4.0.5.tar.gz": "73af90f66495daf7cd85ecc78d921e7daeb1aad81fe6a5260b12ebfa72318051",
    "clipr_0.8.0.tar.gz": "e79390c9ac94bf654f6b65d1478bf43a2df3a470439acb08c9e4b5ae3fb1a219",
    "cubelyr_1.0.2.tar.gz": "b04c1b5b453cbaf1ede06ce575cd279cb37a4b8935e3d18837d8112b9c231553",
    "data.tree_1.1.0.tar.gz": "f7f8b8b6acdbd440d62a1cbbbfe3d7c50edf83458c63195aea03747009fe95ab",
    "furrr_0.3.1.tar.gz": "c3975c28ad3cd852643f1d886ec446b2e62f927760862447f794edc498d283cd",
    "hms_1.1.3.tar.gz": "94e21545fe8ae13d5330e2a595e20c969ebf239e1e1a7de2c95e7d4edf66c51b",
    "lobstr_1.1.2.tar.gz": "140dd3800dba8af9d2655cc51a624a62d86f134c29ed7faea86142319cbf6e64",
    "prettyunits_1.2.0.tar.gz": "2c02bb99b8e14f3ee1cdfcc10b08257edf90dc8ea3b67f98076ef749eee690d3",
    "progress_1.2.3.tar.gz": "dcab090978ea0ce052619e5ace3aeaf8c82c6b6160bb5cf948192769c8a86619",
    "quadprog_1.5-8.tar.gz": "b00b346d8f1c33ae4add1314f3e17c9313e9408ccc86463f903e9f223be14ee5",
    "readr_2.1.5.tar.gz": "b63f015c686924e595491a72459b67c72cf9bbe6dfe0ee74f760cbd669827e8b",
    "tzdb_0.4.0.tar.gz": "ebe93b4919aa1f5dca6fc20c05fe2843a1bba453f89296f4d627077d9a648934",
    "vroom_1.6.5.tar.gz": "22dd46c4bbb1cc60a91dd713d57db7506b80a7d56f74ddfb84f8d2e5e30c4a10"
}
MEMBERS = (
    "DESCRIPTION", "R/qpadm.R", "R/qpgraph.R", "R/toposearch.R",
    "data/example_f2_blocks.rda", "data/example_graph.rda",
    "data/example_igraph.rda", "data/example_opt.rda", "data/example_qpgraph_ref_results.rda",
    "vignettes/admixtools.Rmd", "vignettes/graphs.Rmd",
    "docs/articles/admixtools.html", "docs/articles/graphs.html",
)

ALLMAP = {
    "uri": "gs://fhs-data/joehanes/omicsmatic/references/admixtools/original-v1/examples.tar.gz",
    "generation": "1796614356378483",
    "bytes": 182747970,
    "sha256": "61db38489a59a683ada6de439525949b5d8b455cdec4830b7f6094bde925913b",
    "source_url": "https://reich.hms.harvard.edu/sites/reich.hms.harvard.edu/files/inline-files/AdmixTools_Example_Data.tar_.gz",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--verified-bundle", type=Path, help="Complete create-only generation readback receipt")
    parser.add_argument("--restored-allmap", type=Path, help="Original archive restored from the listed immutable generation")
    args = parser.parse_args()
    pins = {ARCHIVE: (f"https://codeload.github.com/uqrmaie1/admixtools/tar.gz/{COMMIT}", ARCHIVE_SHA)}
    pins.update({name: (CRAN + name, sha) for name, sha in DEPENDENCIES.items()})
    files = {}
    for name, (url, expected) in pins.items():
        path = args.source / name
        with path.open("rb") as stream:
            observed = hashlib.file_digest(stream, "sha256").hexdigest()
        if observed != expected:
            raise ValueError(f"Unexpected SHA-256 for {name}")
        files[name] = dict(source_url=url, sha256=expected, bytes=path.stat().st_size)
    members = {}
    with tarfile.open(args.source / ARCHIVE) as archive:
        for name in MEMBERS:
            raw = archive.extractfile(f"admixtools-{COMMIT}/{name}").read()
            members[name] = dict(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    metadata = dict(source_commit=COMMIT, upstream_release_name="v2.0", upstream_release_tag="v2.0.1",
                    r_package_version="2.0.0", original_package_license="GPL-3", archive_members=members,
                    dependencies="Complete original CRAN packages; see each DESCRIPTION and license.",
                    release_url="https://github.com/uqrmaie1/admixtools/releases/tag/v2.0.1")
    result = dict(gcs_bundle_prefix=PREFIX, files=files, metadata=metadata)
    if (args.verified_bundle is None) != (args.restored_allmap is None):
        parser.error("--verified-bundle and --restored-allmap must be provided together")
    if args.verified_bundle:
        result = json.loads(args.verified_bundle.read_bytes())
        if set(result["files"]) != set(files) or result["bundle_prefix"] != PREFIX:
            raise ValueError("Recovered public reference set differs")
        for name, row in result["files"].items():
            if (row["uri"] != PREFIX + name or not row["full_generation_readback_verified"]
                    or not str(row["generation"]).isdigit() or row["bytes"] != files[name]["bytes"]
                    or row["sha256"] != files[name]["sha256"]):
                raise ValueError(f"Reference generation disagrees for {name}")
        with args.restored_allmap.open("rb") as stream:
            if (args.restored_allmap.stat().st_size != ALLMAP["bytes"]
                    or hashlib.file_digest(stream, "sha256").hexdigest() != ALLMAP["sha256"]):
                raise ValueError("Incorrect restored original allmap archive")
        result["metadata"] = metadata
        result["reused_reference"] = dict(**ALLMAP, full_generation_readback_verified=True,
                                          used_members=["data/allmap." + ext for ext in ("geno", "snp", "ind")])
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
