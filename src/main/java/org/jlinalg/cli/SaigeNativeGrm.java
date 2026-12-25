/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.SaigeSparseGrm;

import static org.jlinalg.cli.FollowupSupport.hash;

/** Native sparse GRM generation using the typed SAIGE recipe and the same output audit. */
final class SaigeNativeGrm {
    private final SaigeGrmInputs.Spec spec;
    private final boolean sampled;
    private SaigeSparseGrm panel;

    SaigeNativeGrm(SaigeGrmInputs.Spec spec, String screen) {
        this.spec = spec;
        sampled = switch (screen) {
            case "sampled" -> true;
            case "all" -> false;
            default -> throw new IllegalArgumentException("Use --pair-screen sampled or all");
        };
    }

    SaigeGrmInputs.Prepared prepare(Path directory) throws Exception {
        for (String suffix : List.of(".bed", ".bim", ".fam")) {
            Path input = Path.of(spec.prefix() + suffix);
            if (!Files.isRegularFile(input))
                throw new SaigeRuntime.Unavailable("Missing PLINK source " + input);
        }
        return SaigeGrmInputs.prepare(spec, directory, sampled, (total, id, dosages) -> {
            if (panel == null) panel = new SaigeSparseGrm(dosages.length, total, spec.minMaf(),
                    spec.maxMissing(), spec.limits().threads(), (long) (spec.limits().memoryGiB() * (1L << 30)));
            panel.add(id, dosages);
        });
    }

    Map<String,Object> calculate(SaigeGrmInputs.Prepared inputs, Path directory, List<String> warnings)
            throws Exception {
        int n = inputs.sampleIds().size();
        Path body = directory.resolve("matrix-rows.tmp");
        Path matrix = directory.resolve("grm.mtx");
        Path ids = directory.resolve("sample-ids.txt");
        Path markers = directory.resolve("markers.tsv");
        SaigeSparseGrm.Summary summary;
        Path pairs = directory.resolve("pairs.tsv");
        try (BufferedWriter writer = Files.newBufferedWriter(body);
             BufferedWriter graph = sampled ? null : Files.newBufferedWriter(pairs)) {
            if (graph != null) graph.write("sample_a\tsample_b\trelatedness\n");
            summary = panel.write(sampled ? spec.randomMarkers() : 0, spec.cutoff(),
                    spec.limits().matrixEntries(), (i, j, x) -> {
                        writer.write((i + 1) + " " + (j + 1) + " " + (double) x + "\n");
                        if (graph != null && i != j)
                            graph.write(inputs.sampleIds().get(i) + "\t" + inputs.sampleIds().get(j)
                                    + "\t" + (double) x + "\n");
                    });
        }
        try (var out = new java.io.BufferedOutputStream(Files.newOutputStream(matrix))) {
            String header = "%%MatrixMarket matrix coordinate real symmetric\n"
                    + n + " " + n + " " + summary.entries() + "\n";
            out.write(header.getBytes(java.nio.charset.StandardCharsets.US_ASCII));
            Files.copy(body, out);
        }
        Files.delete(body);
        try (var writer = Files.newBufferedWriter(ids)) {
            for (String id : inputs.sampleIds()) writer.write(id + "\n");
        }
        try (var writer = VariantScoreAnalysis.output(directory, "markers.tsv", "variant_index",
                "marker", "frequency", "missing", "passed", "draw", "imputation", "sampling_pool")) {
            int i = 0;
            for (var marker : panel.markers())
                writer.printRecord(++i, marker.id(), (double) marker.frequency(), marker.missing(),
                        marker.retainedIndex() >= 0 ? 1 : 0, panel.drawNumber(marker),
                        marker.missing() == 0 ? "NA" : marker.fill(), marker.poolEligible());
        }
        var checked = SaigeGrmInputs.auditMatrix(matrix, n, spec.cutoff(), spec.limits().matrixEntries());
        var audit = new LinkedHashMap<String,Object>();
        audit.put("status", "completed-with-review-warnings");
        audit.put("operation", "sparse-grm");
        audit.put("engine", "native-java");
        audit.put("assembly_declaration", spec.assembly());
        audit.put("source_samples", n);
        audit.put("source_variants", inputs.variants());
        audit.put("source_unresolved_allele_label_markers", inputs.unresolvedAlleleMarkers());
        audit.put("native_exact_observed_QC_eligible_markers", inputs.exactEligibleMarkers());
        audit.put("refinement_markers", summary.retained());
        audit.put("sampling_pool", summary.pool());
        audit.put("random_markers_used", summary.draws());
        audit.put("worker_threads", summary.workers());
        audit.put("pair_screen", sampled ? "sampled" : "all");
        audit.put("pair_coverage", sampled ? "candidate-screened;not-certified-complete-above-cutoff"
                : "all-off-diagonal-pairs-at-float-cutoff");
        audit.put("float_cutoff", (double) (float) spec.cutoff());
        audit.put("possible_pairs", (long) n * (n - 1) / 2);
        audit.put("refined_pairs", summary.candidatePairs());
        if (sampled) {
            var omitted = List.of(summary.omittedFirst() + 1, summary.omittedSecond() + 1);
            audit.put("omitted_sample_rows_one_based", omitted);
            audit.put("fixed_R_seed", 1);
            warnings.add("INCOMPLETE PAIR COVERAGE. The random-marker screen can miss relatives. "
                    + "The SAIGE 1.5.2 loop also skips sample rows " + omitted + " (one-based). "
                    + "Required action: check sample-ids.txt and rerun with --pair-screen all "
                    + "before treating the matrix as a complete threshold graph.");
            if (summary.pool() == 1)
                warnings.add("The sampling pool has one marker. R treats a single index as an upper bound. "
                        + "Check the actual draw in markers.tsv.");
        } else {
            audit.put("pairs_sha256", hash(pairs));
            warnings.add("Exhaustive comparison. All sample pairs were evaluated without a random screen. "
                    + "Use pairs.tsv only for the same sample set, additive GRM scale and compatible cutoff. "
                    + "Do not attribute this mode to the original SAIGE implementation.");
        }
        warnings.add("Review markers.tsv for rounded imputation and post-imputation QC. "
                + "Thresholds and coefficients use single precision. Recheck borderline pairs. "
                + "Observed diagonals and a sparse cutoff do not guarantee a positive definite matrix.");
        if (inputs.unresolvedAlleleMarkers() > 0)
            warnings.add("Unresolved BIM alleles present. Verify hard-call coding and marker QC before modeling.");
        if (((Number) checked.get("total_zero_diagonals")).longValue() > 0)
            warnings.add("ZERO DIAGONALS. Check sample variation and panel suitability before fitting a model.");
        audit.put("matrix", checked);
        audit.put("grm_sha256", hash(matrix));
        audit.put("sample_ids_sha256", hash(ids));
        audit.put("markers_sha256", hash(markers));
        return audit;
    }
}
