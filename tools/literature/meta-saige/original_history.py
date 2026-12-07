"""Test the authors' older chromosome-wide T2D example at its depositing commit."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import urllib.request

from original_compare import numerical, table
from original_run import configure

HISTORICAL = "f7f394f2ba8bad93b37a61c8c034fb2d5c7734ff"
PUBLICATION = "83700615c97d1b0eb2603378af64b9a37c2e2465"
GENES = {"AASS", "GCK", "JAZF1"}
SOURCES = {
    "R/MetaSAIGE.R": "dd180b89f3f0d4b15662e8e54c274b969a4c231cb663c030ff0c4760cd4def8f",
    "inst/scripts/RV_meta_GC.R": "c2c6c523b268c0a7edcd3d5cf454881f0d813ac54f3afc506662c0302f067cae",
}


def public_tree(revision):
    uri = f"https://api.github.com/repos/leelabsg/META_SAIGE/git/trees/{revision}?recursive=1"
    with urllib.request.urlopen(uri, timeout=60) as response:
        tree = json.load(response)
    if tree["truncated"]:
        raise ValueError("truncated Git tree")
    return {r["path"]:r["sha"] for r in tree["tree"] if r["type"]=="blob"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extdata", type=Path, required=True, help="published v1.0 extdata directory")
    parser.add_argument("--out", type=Path, required=True, help="new directory")
    parser.add_argument("--r-library", type=Path, required=True)
    args = parser.parse_args()
    ext = args.extdata.resolve(strict=True)
    out = args.out.absolute()
    out.mkdir()
    older, publication = public_tree(HISTORICAL), public_tree(PUBLICATION)
    prefixes = ["extdata/test_input/cohort1/LD_mat/", "extdata/test_input/cohort2/LD_mat/",
                "extdata/test_input/groupfiles/", "extdata/test_input/cohort1/GWAS_summary/t2d",
                "extdata/test_input/cohort2/GWAS_summary/t2d"]
    paths = {k for k in older.keys() | publication.keys() if any(k.startswith(p) for p in prefixes)}
    for k in paths:
        payload = (ext.parent/k).read_bytes()
        git_id = hashlib.sha1(f"blob {len(payload)}\0".encode()+payload).hexdigest()
        if older.get(k) != git_id or publication.get(k) != git_id:
            raise ValueError(f"historical input differs: {k}")
    fixture = ext/"test_output/GC_t2d_chr7_0.01_missense_lof_res_Rscript.txt"
    key = "extdata/test_output/"+fixture.name
    if older[key] != publication[key]:
        raise ValueError("archived output changed")
    trait, _, count, _, mac, groups, maf, gw, info, pref, gf = configure(ext/"test_input","t2d-all")
    with tempfile.TemporaryDirectory(dir=out) as temp:
        work = Path(temp)
        for name, sha in SOURCES.items():
            url = f"https://raw.githubusercontent.com/leelabsg/META_SAIGE/{HISTORICAL}/{name}"
            with urllib.request.urlopen(url,timeout=60) as response:
                payload = response.read()
            if hashlib.sha256(payload).hexdigest() != sha:
                raise ValueError(f"historical source differs: {name}")
            (work/name).parent.mkdir(parents=True,exist_ok=True)
            (work/name).write_bytes(payload)
        markers = []
        for i, original in enumerate(info):
            selected = work/f"markers{i}.tsv"
            with Path(original).open("rb") as source, selected.open("xb") as dest:
                header = source.readline()
                dest.write(header)
                col = header.rstrip().split(b"\t").index(b"Set")
                for line in source:
                    if line.rstrip().split(b"\t")[col].decode() in GENES:
                        dest.write(line)
            markers.append(str(selected))
        cmd = ["Rscript","--vanilla","inst/scripts/RV_meta_GC.R","--num_cohorts",str(count),
               "--trait_type",trait,"--chr","7","--col_co",str(mac),"--info_file_path",*markers,
               "--gene_file_prefix",*pref,"--gwas_path",*gw,"--output_prefix",str(out/"results.tsv"),
               "--groupfile",gf,"--annotation",*groups,"--mafcutoff",*maf]
        env = {**os.environ, "R_LIBS_USER": str(args.r_library.resolve(strict=True)),
               "OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1","R_DATATABLE_NUM_THREADS":"1"}
        with (out/"execution.log").open("xb") as log:
            subprocess.run(cmd,check=True,timeout=1800,env=env,cwd=work,stdout=log,stderr=subprocess.STDOUT)
    replay = table(out/"results.tsv")
    expected = {k:v for k,v in table(fixture).items() if k[1] in GENES}
    report = dict(source_revision=HISTORICAL, source_hashes=SOURCES, publication=PUBLICATION,
                  identical_publication_and_historical_input_git_blobs=len(paths),
                  unchanged_historical_fixture_git_blob=older[key],selected=sorted(GENES),
                  selection="Include original complete marker-info rows for these gene names in each cohort; retain both unmodified GWAS summaries, per-gene LD matrices, and group file.",
                  original_rows=len(replay), archived_rows=len(expected), same_keys=replay.keys()==expected.keys(),
                  count_field_mismatches=sum(replay[k][4:7]!=expected[k][4:7] for k in replay.keys()&expected.keys()),
                  probability=numerical(replay,expected,3), collapsed_probability=numerical(replay,expected,7))
    (out/"comparison.json").write_text(json.dumps(report, indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
