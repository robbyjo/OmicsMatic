"""Audit P117's three deposited human adrenal tissue GEMs and bin-40 matrix conversions."""
import argparse
import ast
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from zipfile import ZipFile

ARTICLE = "https://doi.org/10.1038/s41588-026-02737-1"
SAMPLES = {
    "GSM8874476": (607484998, "ee1098f3004e62c2f4b1bd737bb1869caaf4f7e77e05468ce292482b8427a3cb"),
    "GSM8874477": (719790562, "fc95a553a2c51327f4162388ebd545f8c06d6b4f3db7992dfe14a62a836bf4d1"),
    "GSM8874478": (413170195, "22d04eb93edab214f5d81dcc77fe15619cf3477dd5d495d4bad0d0c7804576c6"),
}
HEADER = ["geneID", "x", "y", "MIDCount", "ExonCount"]


def require(check, reason):
    if not check:
        raise ValueError(reason)


def file_sha(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def string_digest(values):
    sha = hashlib.sha256()
    for value in values:
        require("\n" not in value and value, "Unexpected empty or multiline axis identifier")
        sha.update(value.encode("utf-8") + b"\n")
    return sha.hexdigest()


def study_source(directory, sample, fetch, published_metadata):
    source = directory / (sample + ".tissue.gem.gz")
    size, expected = SAMPLES[sample]
    if published_metadata is not None:
        metadata = json.loads(published_metadata.read_bytes())["cases"][sample]["source"]
        require(metadata["accession"] == sample and metadata["bytes"] == size and metadata["sha256"] == expected,
                "Published GEO source metadata differs")
        require(source.is_file() and source.stat().st_size == size and file_sha(source) == expected,
                "Restore the generation-pinned GEM before offline verification")
        return source, metadata
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + sample + "&targ=self&form=text&view=brief"
    with urlopen(Request(url, headers={"User-Agent": "OmicsMatic source audit"}), timeout=60) as response:
        fields = dict(line.split(" = ", 1) for line in response.read().decode().splitlines() if " = " in line)
    require(fields["!Sample_geo_accession"] == sample, "Unexpected GEO accession")
    files = [v.replace("ftp://", "https://") for k, v in fields.items() if k.startswith("!Sample_supplementary_file")]
    gem, = [f for f in files if f.endswith("_tissue.gem.gz")]
    cellbin, = [f for f in files if f.endswith("_adjusted.cellbin.h5ad")]
    if not source.exists():
        require(fetch, "Restore the GEM from its verified GCS generation or specify --fetch.")
        directory.mkdir(parents=True, exist_ok=True)
        partial = source.with_suffix(".gz.part")
        subprocess.run(["curl", "--fail", "--location", "--retry", "3", "--continue-at", "-", "--output",
                        str(partial), gem], check=True)
        require(partial.stat().st_size == size and file_sha(partial) == expected, "Downloaded original differs")
        partial.rename(source)
    require(source.stat().st_size == size and file_sha(source) == expected, "GEO GEM differs: " + sample)
    with urlopen(Request(cellbin, method="HEAD"), timeout=45) as response:
        cellbin_size = int(response.headers["Content-Length"])
    return source, dict(accession=sample, geo_record=url, gem=gem, bytes=size, sha256=expected,
                        deposited_gef=[f for f in files if f.endswith(".gef")], adjusted_cellbin_h5ad=cellbin,
                        adjusted_cellbin_bytes=cellbin_size)


def numeric_digest(values):
    import numpy as np
    return hashlib.sha256(np.asarray(values, dtype="<i8").tobytes()).hexdigest()


class MatrixDigest:
    """Hash the complete nonzero counts in (zero-based row, column, integer count) order."""

    def __init__(self):
        self.hash = hashlib.sha256()
        self.entries = 0
        self.total = 0
        self.max_count = 0
        self.last = None

    def update(self, rows, cols, counts):
        import numpy as np
        if len(counts) == 0:
            return
        values = np.column_stack([rows, cols, counts]).astype("<i8", copy=False)
        require(np.all(values[:, :2] >= 0) and np.all(values[:, 2] > 0), "Unexpected negative index or nonpositive count")
        require(np.all((values[1:, 0] > values[:-1, 0]) | ((values[1:, 0] == values[:-1, 0]) &
                      (values[1:, 1] > values[:-1, 1]))), "Matrix coordinate is duplicated or unordered")
        start, end = tuple(values[0, :2]), tuple(values[-1, :2])
        require(self.last is None or self.last < start, "Matrix batch boundary is unordered")
        self.last = end
        self.hash.update(values.tobytes())
        self.entries += len(values)
        self.total += int(np.sum(values[:, 2], dtype=np.int64))
        self.max_count = max(self.max_count, int(np.max(values[:, 2])))

    def result(self):
        return dict(nonzero_pairs=self.entries, total_midcount=self.total, max_bin_gene_midcount=self.max_count,
                    nonzero_triplets_sha256=self.hash.hexdigest())


def sql_matrix(db, query):
    fingerprint = MatrixDigest()
    for batch in db.execute(query).fetch_record_batch(256 * 1024):
        fingerprint.update(*(column.to_numpy(zero_copy_only=False) for column in batch.columns))
    return fingerprint.result()


def axes(bins, genes, xy):
    import numpy as np
    bins = np.asarray(bins, dtype=np.uint64)
    coords = np.asarray(xy)
    require(coords.shape == (len(bins), 2) and np.all(np.isfinite(coords)), "Invalid spatial matrix shape")
    require(np.array_equal(coords[:, 0], bins >> np.uint64(32)) and
            np.array_equal(coords[:, 1], bins & np.uint64(0xffffffff)), "Coordinates differ from packed bin identifiers")
    require(len(set(genes)) == len(genes) and len(np.unique(bins)) == len(bins), "Axis identifiers repeat")
    return dict(bins=len(bins), genes=len(genes), bin_ids_in_order_sha256=numeric_digest(bins),
                gene_ids_in_order_sha256=string_digest(genes), xy_in_order_sha256=numeric_digest(coords))


def connect(database):
    import duckdb
    db = duckdb.connect(str(database))
    db.execute("SET threads=4")
    db.execute("SET memory_limit='12GB'")
    db.execute("SET preserve_insertion_order=false")
    return db


def audit(args):
    import numpy as np
    source, meta = study_source(args.references, args.sample, args.fetch, args.published_metadata)
    args.out.mkdir(parents=True, exist_ok=False)
    comments = []
    with gzip.open(source, "rt", encoding="utf-8", newline="") as f:
        for line in f:
            if line.startswith("#"):
                comments.append(line.rstrip("\r\n"))
            else:
                require(line.rstrip("\r\n").split("\t") == HEADER, "Unexpected source columns")
                break
    require("#BinSize=1" in comments and "#FileFormat=GEMv0.1" in comments, "Unexpected public GEM source resolution")
    with connect(args.out / "audit.duckdb") as db:
        # Independent SQL aggregation uses neither Stereopy's reader nor the project's conversion code.
        db.execute("""CREATE TEMP TABLE measurements AS
            SELECT geneID AS gene, x, y, MIDCount AS mids, ExonCount AS exons,
                   ((((x // 40) * 40)::UBIGINT << 32) | ((y // 40) * 40)::UBIGINT) AS bin
            FROM read_csv(?, delim='\t', header=true, skip=?, quote='', compression='gzip',
                columns={'geneID':'VARCHAR','x':'BIGINT','y':'BIGINT','MIDCount':'BIGINT','ExonCount':'BIGINT'})""",
                   [str(source.resolve()), len(comments)])
        row = db.execute("""SELECT count(*), min(x), max(x), min(y), max(y), min(mids), max(mids),
                            sum(mids), sum(exons), count(*) FILTER (WHERE gene IS NULL OR x IS NULL OR y IS NULL
                            OR mids IS NULL OR exons IS NULL), count(*) FILTER (WHERE mids=0) FROM measurements""").fetchone()
        require(row[9] == 0 and row[1] >= 0 and row[3] >= 0 and row[5] > 0, "A source value needs explicit treatment")
        db.execute("""CREATE TABLE pairs AS SELECT gene, bin, sum(mids)::BIGINT AS n
                      FROM measurements GROUP BY gene,bin""")
        db.execute("""CREATE TABLE genes AS SELECT gene, row_number() OVER (ORDER BY gene)-1 AS gene_index
                      FROM (SELECT DISTINCT gene FROM pairs)""")
        db.execute("""CREATE TABLE bins AS SELECT bin, row_number() OVER (ORDER BY first_gene,bin)-1 AS bin_index
                      FROM (SELECT bin, min(gene) AS first_gene FROM pairs GROUP BY bin)""")
        gene_ids = [r[0] for r in db.execute("SELECT gene FROM genes ORDER BY gene_index").fetchall()]
        bin_ids = db.execute("SELECT bin FROM bins ORDER BY bin_index").fetchnumpy()["bin"]
        xy = np.column_stack([bin_ids >> np.uint64(32), bin_ids & np.uint64(0xffffffff)])
        matrix = sql_matrix(db, """SELECT b.bin_index, g.gene_index, p.n FROM pairs p JOIN bins b USING (bin)
                                   JOIN genes g USING (gene) ORDER BY b.bin_index,g.gene_index""")
        require(matrix["total_midcount"] == row[7] and matrix["max_bin_gene_midcount"] < 2**31, "Count conservation or int32 limit")
    stamp = dict(source=meta, gem_comments=comments, raw_columns=HEADER, source_records=row[0], raw_x_range=list(row[1:3]),
                 raw_y_range=list(row[3:5]), raw_midcount_range=list(row[5:7]), exonic_midcount_sum=row[8],
                 duplicate_bin_gene_records_collapsed=row[0]-matrix["nonzero_pairs"],
                 bin_size=40, bin_coor_offset=False, expression_column="MIDCount",
                 fingerprint={**axes(bin_ids, gene_ids, xy), **matrix})
    (args.out / "independent.json").write_text(json.dumps(stamp, indent=2) + "\n", encoding="utf-8")


def csr_counts(matrix, shape, total_counts=None, gene_counts=None):
    import numpy as np
    require(matrix.attrs["encoding-type"] == "csr_matrix" and tuple(matrix.attrs["shape"]) == shape,
            "Unexpected expression representation")
    ptr = matrix["indptr"][...].astype(np.int64)
    require(ptr[0] == 0 and ptr[-1] == matrix["indices"].shape[0] == matrix["data"].shape[0], "Broken CSR")
    finger = MatrixDigest()
    for start in range(0, shape[0], 256):
        end = min(shape[0], start+256)
        begin, finish = ptr[start], ptr[end]
        cols = matrix["indices"][begin:finish]
        values = matrix["data"][begin:finish]
        require(np.all(np.isfinite(values)) and np.all(values == values.astype(np.int64)), "H5AD contains noninteger counts")
        lengths = np.diff(ptr[start:end+1])
        rows = np.repeat(np.arange(start, end, dtype=np.int64), lengths)
        if total_counts is not None:
            observed = np.bincount(rows - start, weights=values, minlength=end-start)
            require(np.array_equal(observed, total_counts[start:end]), "Seurat nCount_Spatial differs from counts")
        if gene_counts is not None:
            require(np.array_equal(lengths, gene_counts[start:end]), "Seurat nFeature_Spatial differs from counts")
        finger.update(rows, cols, values)
    return finger.result()


def check_h5ad(path, paper_options):
    import h5py
    import numpy as np
    with h5py.File(path, "r") as f:
        def ids(axis):
            node = f[axis]
            return node[node.attrs["_index"]].asstr()[...].tolist()
        bins, genes = ids("obs"), ids("var")
        axis = axes(bins, genes, f["obsm/spatial"][...])
        shape = (len(bins), len(genes))
        if paper_options:
            raw = csr_counts(f["uns/raw_counts"], shape)
            active = csr_counts(f["X"], shape, f["obs/nCount_Spatial"][...], f["obs/nFeature_Spatial"][...])
            require(raw == active, "The raw checkpoint differs from active unnormalized counts")
            require(f["uns/raw_cellname"].asstr()[...].tolist() == bins, "Raw cell axis differs from obs")
            require(f["uns/raw_genename"].asstr()[...].tolist() == genes, "Raw gene axis differs from var")
            require(np.all(np.isfinite(f["obs/percent.mito"][...])), "Nonfinite mitochondrial QC")
        else:
            active = csr_counts(f["X"], shape)
    return {**axis, **active}


def check_native(path, temp):
    import numpy as np
    with (path / "spots.tsv").open(encoding="utf-8", newline="") as f:
        spots = list(csv.DictReader(f, delimiter="\t"))
    with (path / "genes.tsv").open(encoding="utf-8", newline="") as f:
        genes = [r["gene_id"] for r in csv.DictReader(f, delimiter="\t")]
    axis = axes([r["spot"] for r in spots], genes, np.array([(int(r["x"]), int(r["y"])) for r in spots]))
    mtx = path / "matrix.mtx.gz"
    with gzip.open(mtx, "rt", encoding="ascii") as f:
        require(f.readline().strip() == "%%MatrixMarket matrix coordinate integer general", "Unexpected Matrix Market encoding")
        header_lines = 1
        for line in f:
            header_lines += 1
            if not line.startswith("%"):
                shape = tuple(map(int, line.split()))
                break
    require(shape[:2] == (axis["bins"], axis["genes"]), "Native matrix axes differ")
    with connect(temp) as db:
        query = """SELECT r-1,c-1,n FROM read_csv(?, delim=' ', header=false, skip=?, compression='gzip',
                   columns={'r':'BIGINT','c':'BIGINT','n':'BIGINT'}) ORDER BY r,c"""
        db.execute("CREATE TEMP TABLE native AS " + query, [str(mtx.resolve()), header_lines])
        matrix = sql_matrix(db, 'SELECT * FROM native ORDER BY 1,2')
    require(matrix["nonzero_pairs"] == shape[2], "Native nonzero count differs")
    return {**axis, **matrix}


def compare(args):
    original = json.loads(args.independent.read_bytes())["fingerprint"]
    require(not args.receipt.exists(), "Choose a new receipt")
    if args.h5ad is not None:
        result = check_h5ad(args.h5ad, args.paper_options)
    else:
        require(not args.paper_options, "--paper-options checks the Seurat-flavor AnnData representation")
        result = check_native(args.native, args.receipt.with_suffix(".duckdb"))
    differences = {k: dict(independent=v, actual=result[k]) for k, v in original.items() if result.get(k) != v}
    report = dict(status="mismatch" if differences else "all_axes_and_nonzero_counts_match", result=result,
                  independent_receipt_sha256=file_sha(args.independent), differences=differences,
                  paper_option_fields_verified=(["uns/raw_counts = X", "uns/raw_cellname = obs IDs",
                                                "uns/raw_genename = var IDs", "obs/nCount_Spatial = row sum",
                                                "obs/nFeature_Spatial = nonzero genes", "obs/percent.mito finite"]
                                               if args.paper_options else []))
    args.receipt.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    require(not differences, "Whole-sample count or axis discrepancy; inspect " + str(args.receipt))


def package_evidence(candidate, final):
    packages = {key: dict(bytes=p.stat().st_size, sha256=file_sha(p)) for key, p in
                (("three_section_candidate", candidate), ("qualified", final))}
    bridge = "org/jlinalg/omics/stereopy/stereopy_convert.py"
    with ZipFile(candidate) as previous, ZipFile(final) as qualified:
        native = sorted(n for n in qualified.namelist() if re.fullmatch(r"org/jlinalg/cli/StereopyGem(?:\$\w+)?\.class", n))
        require(native and set(native) == {n for n in previous.namelist() if n.startswith("org/jlinalg/cli/StereopyGem")},
                "Native class sets differ")
        for name in native:
            require(qualified.read(name) == previous.read(name), "Native bytecode changed: " + name)
        hashes = {n: hashlib.sha256(qualified.read(n)).hexdigest() for n in native}
        members = [bridge, "org/jlinalg/cli/StereopyCli.class"]
        for key, archive in (("three_section_candidate", previous), ("qualified", qualified)):
            packages[key]["members"] = {n: hashlib.sha256(archive.read(n)).hexdigest() for n in members}

        class GemBranch(ast.NodeTransformer):
            def visit_If(self, node):
                # GEM does not execute either GEF-only branch.
                test = node.test.values[0] if isinstance(node.test, ast.BoolOp) and isinstance(node.test.op, ast.And) else node.test
                if ast.dump(test) == ast.dump(ast.parse("args.format == 'gef'", mode="eval").body):
                    return [child for stmt in node.orelse for child in self.flatten(self.visit(stmt))]
                return self.generic_visit(node)

            @staticmethod
            def flatten(value):
                return value if isinstance(value, list) else [value]

        def gem_ast(archive):
            tree = ast.parse(archive.read(bridge))
            require(ast.get_docstring(tree), "Missing module docstring")
            tree.body = [node for node in tree.body[1:] if not
                         (isinstance(node, ast.FunctionDef) and node.name == "tissue_gene_axis")]
            return ast.dump(GemBranch().visit(tree))

        require(gem_ast(previous) == gem_ast(qualified), "GEM execution statements differ between packaged bridges")
    return dict(packages=packages, identical_native_class_sha256=hashes,
                bridge_gem_ast_identical=True,
                bridge_comparison="Compared parsed modules after removing the module docstring, the tissue_gene_axis helper and paths guarded by args.format == 'gef'. The qualified bridge adds tissue-bin gene-axis and segmented-cell count checks for GEF.",
                qualified_replay_accession="GSM8874478")


def record(args):
    """Assemble whole-sample input, count, axis, checkpoint and on-disk evidence."""
    import h5py
    import numpy as np
    base = args.work
    reference = json.loads((base / "ADRENAL-REFERENCE-GCS.json").read_bytes())
    official_hashes = {obj["sha256"] for obj in reference["objects"]}
    require({digest for _, digest in SAMPLES.values()}.issubset(official_hashes), "Missing verified original GEM")
    package = package_evidence(args.jar, args.final_jar)
    cases = {}
    for sample in SAMPLES:
        independent_path = base / ("independent-" + sample) / "independent.json"
        audit_record = json.loads(independent_path.read_bytes())
        results = {}
        methods = ["direct", "native", "adapter"]
        if sample == package["qualified_replay_accession"]:
            methods.extend(["final-native", "final-adapter"])
        for method in methods:
            command = method.removeprefix("final-")
            result = json.loads((base / (sample + "." + method + ".json")).read_bytes())
            require(result["status"] == "all_axes_and_nonzero_counts_match" and not result["differences"] and
                    result["result"] == audit_record["fingerprint"] and
                    result["independent_receipt_sha256"] == file_sha(independent_path), "Incomplete comparison: " + sample)
            require(len(result["paper_option_fields_verified"]) == (0 if command == "native" else 6),
                    "Missing paper-specific raw/QC checks: " + sample)
            run = base / (method + "-" + sample)
            files = ([run / "section.h5ad"] if command == "direct" else
                     [run / "results/section.h5ad", run / "results/runtime.json"] if command == "adapter" else
                     [run / "results" / n for n in ("spots.tsv", "genes.tsv", "matrix.mtx.gz")])
            observed = {p.name: dict(bytes=p.stat().st_size, sha256=file_sha(p)) for p in files}
            results[method] = dict(status=result["status"], qc_and_checkpoint=result["paper_option_fields_verified"],
                                   artifact_bytes_and_sha256=observed)
            if command == "direct":
                original = json.loads((run / "source.json").read_bytes())
                require(original["input_sha256"] == SAMPLES[sample][1] and original["stereopy"] == "1.1.0" and
                        original["shape"] == [audit_record["fingerprint"][key] for key in ("bins", "genes")] and
                        original["qc"] and original["raw_checkpoint"] and original["flavor"] == "seurat",
                        "Unexpected original runner metadata")
                results[method]["original_runner"] = original
            else:
                key = "qualified" if method.startswith("final-") else "three_section_candidate"
                manifest = (run / "manifest.yaml").read_text(encoding="utf-8")
                require("analysis_status: completed" in manifest and SAMPLES[sample][1] in manifest,
                        "Missing original input or completion in manifest")
                for p in files:
                    require(re.search(re.escape("results/" + p.name) + r":\s*" + observed[p.name]["sha256"], manifest),
                            "Output differs from the CLI manifest: " + str(p))
                if command == "adapter":
                    bridge_sha = package["packages"][key]["members"]["org/jlinalg/omics/stereopy/stereopy_convert.py"]
                    require("bridge_sha256: " + bridge_sha in manifest, "Recorded bridge differs from JAR")
                results[method].update(package=key, manifest_sha256=file_sha(run / "manifest.yaml"),
                                       cli_input_and_scientific_output_sha256_verified=True)
        cases[sample] = dict(**audit_record, comparisons=results)
    replay = cases[package["qualified_replay_accession"]]["comparisons"]
    file_matches = {}
    for method in ("native", "adapter"):
        earlier = replay[method]["artifact_bytes_and_sha256"]
        final = replay["final-" + method]["artifact_bytes_and_sha256"]
        file_matches[method] = {name: earlier[name] == final[name] for name in earlier}
    require(all(file_matches["native"].values()), "Serialized native matrices or axes differ across packages")
    package["candidate_vs_qualified_files_identical_on_replayed_accession"] = file_matches
    totals = dict(sections=len(cases), gem_records=sum(v["source_records"] for v in cases.values()))
    for field in ("bins", "nonzero_pairs", "total_midcount"):
        totals[field] = sum(v["fingerprint"][field] for v in cases.values())
    deposited = base / "originals/GSM8874478.adjusted.cellbin.h5ad"
    cell_sha = file_sha(deposited)
    require(cell_sha in official_hashes, "Deposited H5AD differs from its verified GCS generation")
    with h5py.File(deposited) as f:
        x = f["X"]
        cell = dict(accession="GSM8874478", bytes=deposited.stat().st_size, sha256=cell_sha,
                    shape=list(map(int, x.attrs["shape"])), X_encoding=x.attrs["encoding-type"],
                    stored_counts=int(len(x["data"])), spatial_shape=list(f["obsm/spatial"].shape),
                    count_sum=int(np.sum(x["data"][...], dtype=np.int64)), raw_present="raw" in f, layers=list(f["layers"]))
    note = dict(paper_id="P117", doi=ARTICLE, pmcid="PMC13553300",
                original_jats_sha256="e4853ce47676f59ccb1964304954bffadbc36e267dfb8fcb54030f8de728b91a",
                reported_methods=dict(section="Methods / High-resolution spatial transcriptomics (Stereo-seq) of human adrenal glands",
                    paragraph_index=50, paragraph_sha256="e2c6f98e5541a60faa48a5498ea4c082d1daa727103b49f2db92c7a1d21e8d88",
                    operations="SAW v7.0.0 on GRCh38. Stereopy 1.1.0 read_gef and stereo_to_anndata processed bin40 tissue GEF and adjusted segmented-cell GEF. A separate h5ad2rds.R script converted the material to Seurat."),
                author_notebook=dict(url="https://gitlab.com/MaksimovDenis/adrenalglandscatlas/-/blob/5eb548cf9eaa330819fe6441bebefdacbb2dfbf1/Adrenal2/StereoSeq/DataConversion_to_Seurat_h5.ipynb",
                    archive="https://doi.org/10.5281/zenodo.20258071", sha256="a5e4b837c86e40454cafdda0764768245c3d69b6554455b77676dd97fcddb111",
                    binned="Notebook code cells 2–9 (zero based) read tissue GEFs for all three chips at sizes 20 through 60 in increments of five. Each bin size receives cal_qc, raw_checkpoint, Seurat-flavor conversion and h5ad2rds.R.",
                    segmented="Cells 11 and 14 start from existing cells.h5ad with X_spatial for C01939E6 and D02170D2. Cell 17 starts from adjusted.cellbin.gef for A02996D4."),
                implementation=dict(upstream_version="1.1.0", bin_size=40, gene_name_index=False, bin_coor_offset=False,
                    source="https://github.com/STOmics/Stereopy/blob/v1.1.0/stereo/io/reader.py",
                    package_evidence=package, upstream_runner_sha256=file_sha(args.runner),
                    direct="Original read_gem, cal_qc, raw_checkpoint and stereo_to_anndata(flavor='seurat').",
                    adapter="Packaged stereopy-convert with the original release and matching options.",
                    native="Packaged stereopy-bin-gem; sparse integer expression, ordered spots, genes and spatial coordinates.",
                    audit="Independent SQL grouping by gene and absolute 40-unit grid origins. Cells are ordered by first gene and packed coordinate; genes sort lexicographically. Every sorted (row,column,count) triplet is hashed as three little-endian signed 64-bit integers. Spatial origins and ordered packed identifiers use the same integer encoding. Gene identifiers are UTF-8, newline terminated."),
                coverage="All three deposited human adrenal tissue GEMs were read end-to-end. GEO deposits tissue.gem.gz and adjusted.cellbin.h5ad at distinct resolutions. The paper reports GEF input, and the original tissue/cell GEF files were absent from these GEO records. This comparison qualifies GEM count conversion on exactly matched whole-sample inputs. Raw alignment, segmentation and biological conclusions remain separate.",
                reference_gcs="ADRENAL-REFERENCE-GCS.json", deposited_cellbin=cell, section_totals=totals, cases=cases)
    note["recovery"] = dict(
        inputs="Run each generation-qualified restore_command in ADRENAL-REFERENCE-GCS.json inside $WORK/originals. Check the recorded compressed byte length and SHA-256 before running.",
        setup="Set REPO to this source checkout, WORK to a new writable directory, AUDIT_PY to Python 3.12 with duckdb 1.4.3, numpy 1.26.4, h5py 3.12.1 and pyarrow 18.1.0, and ST_PY to the project’s qualified Stereopy 1.1.0 interpreter (UPSTREAM-RUNTIMES.json). Set JAR to the qualified package in implementation.package_evidence. The three_section_candidate was run on all three samples and the qualified package was run on GSM8874478. Set SAMPLE to one accession in turn.",
        accessions=list(SAMPLES),
        original_runtime_profile="For the exact GEM comparisons, use the UPSTREAM-RUNTIMES.json profile keyed 1.1.0, with Python 3.8.20 and GEFpy 1.1.1. The adrenal paper specifies Stereopy 1.1.0 and gives no GEFpy version.",
        commands=[
            'D="$REPO/tools/literature/stereopy"',
            'GEM="$WORK/originals/$SAMPLE.tissue.gem.gz"',
            'AUDIT="$WORK/independent-$SAMPLE/independent.json"',
            '"$AUDIT_PY" -B "$D/adrenal_study.py" audit --references "$WORK/originals" --sample "$SAMPLE" --out "$WORK/independent-$SAMPLE" --published-metadata "$REPO/docs/literature/stereopy/ADRENAL-STUDY.json"',
            '"$ST_PY" -B "$D/run_stereopy.py" --version 1.1.0 --format gem --bin-size 40 --flavor seurat --qc --raw-checkpoint --input "$GEM" --out "$WORK/direct-$SAMPLE"',
            'java -Xmx4g -XX:ActiveProcessorCount=4 -jar "$JAR" stereopy-bin-gem --input "$GEM" --bin-size 40 --out "$WORK/native-$SAMPLE"',
            'java -Xmx4g -XX:ActiveProcessorCount=4 -jar "$JAR" stereopy-convert --format gem --version 1.1.0 --python "$ST_PY" --bin-size 40 --flavor seurat --cal-qc --raw-checkpoint --input "$GEM" --out "$WORK/adapter-$SAMPLE"',
            '"$AUDIT_PY" -B "$D/adrenal_study.py" compare --independent "$AUDIT" --h5ad "$WORK/direct-$SAMPLE/section.h5ad" --paper-options --receipt "$WORK/$SAMPLE.direct.json"',
            '"$AUDIT_PY" -B "$D/adrenal_study.py" compare --independent "$AUDIT" --native "$WORK/native-$SAMPLE/results" --receipt "$WORK/$SAMPLE.native.json"',
            '"$AUDIT_PY" -B "$D/adrenal_study.py" compare --independent "$AUDIT" --h5ad "$WORK/adapter-$SAMPLE/results/section.h5ad" --paper-options --receipt "$WORK/$SAMPLE.adapter.json"'],
        comparison="Compare each generated independent.json fingerprint with its source accession under cases in this published receipt. Each compare command also requires the complete ordered axes and nonzero matrix to match, and stops on a discrepancy.")
    require(not args.receipt.exists(), "Choose a new study receipt")
    args.receipt.write_text(json.dumps(note, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="command", required=True)
    a = modes.add_parser("audit")
    a.add_argument("--sample", choices=SAMPLES, required=True)
    a.add_argument("--references", type=Path, required=True)
    a.add_argument("--out", type=Path, required=True)
    a.add_argument("--fetch", action="store_true")
    a.add_argument("--published-metadata", type=Path,
                   help="Verify restored input offline against the published ADRENAL-STUDY.json GEO record.")
    c = modes.add_parser("compare")
    c.add_argument("--independent", type=Path, required=True)
    inputs = c.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--h5ad", type=Path)
    inputs.add_argument("--native", type=Path)
    c.add_argument("--receipt", type=Path, required=True)
    c.add_argument("--paper-options", action="store_true",
                   help="Verify QC summaries and the original Seurat-flavor raw checkpoint across all observations.")
    r = modes.add_parser("record")
    for name in ["work", "jar", "final-jar", "runner", "receipt"]:
        r.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.command == "audit":
        audit(args)
    elif args.command == "compare":
        compare(args)
    else:
        record(args)
