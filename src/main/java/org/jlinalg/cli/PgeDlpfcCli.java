/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.singlecell.ScanpyHighlyVariableGenes;
import org.jlinalg.singlecell.ScanpyHighlyVariableGenes.*;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

final class PgeDlpfcCli {
    static final String HELP = """
            pge-dlpfc --input ATLAS.h5ad --out NEW [--chunk-size 500000]
              [--python PYTHON] [--expected-version ANNDATA_VERSION] [--timeout SECONDS]
            P021 DLPFC. Supply nonnegative log expression in CSR X, unique gene and observation
            labels, obs.Source batches, var.gene_type and var.gene_chrom. Optional CSR raw.X
            must have the same gene order. The AnnData worker applies the same mask to both
            matrices. Reduce --chunk-size to limit block memory. Annotations stay in memory.
            Java ranks up to 6000 genes from X with Scanpy 1.9.3 cell_ranger dispersion rules.
            No normalization, Cell Ranger software, original PGE runtime or cohort download.
            Outputs include subset.h5ad, genes.tsv, AGING_hvg6k.txt and a manifest.
            SKIP3. Restore the input or supply --python with anndata, numpy, scipy, h5py and pandas.
            FAIL2. Check labels, CSR contents and per-batch dispersions. Inspect WARNINGS.md.
            """;

    private PgeDlpfcCli() {}

    static int run(String[] args) { return run(args, System.out, System.err); }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "out", "chunk-size", "python",
                    "expected-version", "timeout"));
            return VariantScoreAnalysis.execute("pge-dlpfc", "select", opts, out, err,
                    (dir, manifest, warnings) -> select(dir, opts, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pge-dlpfc --help.");
            return 2;
        }
    }

    private static void select(Path dir, Map<String,String> opts, Map<String,Object> manifest,
                               List<String> warnings) throws Exception {
        int chunk = FollowupSupport.integer(opts, "chunk-size", 500000, 1, 500000);
        var input = AnalysisFileSupport.input(opts, "input");
        manifest.put("input_sha256", input.sha256());
        manifest.put("chunk_size", chunk);
        manifest.put("batch_key", "Source");
        manifest.put("expression", "X supplied by caller, without transformation");
        manifest.put("selection", "Scanpy 1.9.3 cell_ranger, top 6000, inplace=False, subset=False");
        warnings.add("P021 uses a study helper with no pinned version. Check the supplied X scale and Source "
                + "groups. This independent workflow applies the Scanpy 1.9.3 profile to X as supplied.");
        AnnDataCli.runWorker("/org/jlinalg/anndata/selection.py", "pge-dlpfc",
                Map.of("input", input.path().toString(), "chunk-size", chunk, "p021-autosomal", true,
                        "use-raw", false, "transpose", false), dir, opts, manifest, warnings);
        input.check();
        Path subset = Files.move(dir.resolve("data.h5ad"), dir.resolve("subset.h5ad"));
        manifest.put("subset_h5ad_sha256", manifest.remove("data_h5ad_sha256"));
        var options = new Options(Flavor.CELL_RANGER, 6000, 20, 0.0125, 3, 0.5, Double.POSITIVE_INFINITY,
                null, null, Export.DATAFRAME);
        Result result = PgeH5ad.select(subset, Profile.SCANPY_1_9_3, options);
        for (var w : result.warnings())
            warnings.add(w.code() + " (" + w.affected() + "). " + w.message() + " " + w.requiredAction());
        if (!result.usable()) throw new IOException("HVG selection is undefined. Inspect the Source groups "
                + "and dispersion warnings. No gene list was retained");
        if (!FollowupSupport.hash(subset).equals(manifest.get("subset_h5ad_sha256")))
            throw new IOException("Filtered matrix changed during selection. Retry with a private output directory");
        List<String> selected = result.selectedFeatures();
        if (selected.isEmpty()) throw new IOException("No genes selected. Check Source groups and X");
        if (selected.size() < 6000)
            warnings.add("Fewer than 6000 genes were selected. Check how many genes survived the P021 filter.");
        Path ids = dir.resolve("AGING_hvg6k.txt");
        Files.writeString(ids, String.join("\n", selected) + "\n");
        writeTable(dir, result);
        manifest.put("batches", result.batchDiagnostics().size());
        manifest.put("filtered_genes", result.features().size());
        manifest.put("selected_genes", selected.size());
        manifest.put("selected_sha256", FollowupSupport.hash(ids));
        manifest.put("genes_tsv_sha256", FollowupSupport.hash(dir.resolve("genes.tsv")));
    }

    private static void writeTable(Path dir, ScanpyHighlyVariableGenes.Result result) throws IOException {
        double[] mean = result.means(), dispersion = result.dispersions(), norm = result.normalizedDispersions();
        int[] counts = result.highlyVariableBatchCounts();
        boolean[] intersection = result.highlyVariableIntersection(), selected = result.selected();
        try (var table = VariantScoreAnalysis.output(dir, "genes.tsv", "gene", "means", "dispersions",
                "dispersions_norm", "highly_variable_nbatches", "highly_variable_intersection", "highly_variable")) {
            for (int i = 0; i < selected.length; i++)
                table.printRecord(result.features().get(i), mean[i], dispersion[i], norm[i],
                        counts[i], intersection[i], selected[i]);
        }
    }
}
