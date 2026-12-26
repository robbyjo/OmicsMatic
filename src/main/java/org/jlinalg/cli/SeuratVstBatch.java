/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.sequence.SeuratVariableFeatures;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** VST for each count layer in a QC export followed by shared feature selection. */
final class SeuratVstBatch {
    private SeuratVstBatch() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        var options = FollowupSupport.options(args, Set.of("datasets", "seurat-version", "nfeatures",
                "integration-features", "span", "clip", "rscript", "timeout", "out"));
        return VariantScoreAnalysis.execute("seurat-groups", "vst-batch", options, out, err,
                (dir, meta, warnings) -> analyze(options, dir, meta, warnings));
    }

    private record Settings(SeuratVariableFeatures.Profile profile, int take, double span, String clip) {}

    private static void analyze(Map<String,String> options, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        String version = FollowupSupport.required(options, "seurat-version");
        var settings = new Settings(SeuratFeatures.profile(version),
                FollowupSupport.integer(options, "nfeatures", 2000, 1, Integer.MAX_VALUE),
                FollowupSupport.number(options, "span", .3), options.getOrDefault("clip", "auto"));
        int panelSize = FollowupSupport.integer(options, "integration-features", 2000, 1, Integer.MAX_VALUE);
        Pin list = AnalysisFileSupport.input(options, "datasets");
        var pins = new LinkedHashMap<String,Pin>();
        pins.put("datasets", list);
        var samples = SeuratQc.samples(list, pins);
        if (samples.size() < 2 || samples.get(0).genes() == null)
            throw new IOException("Supply at least two sparse datasets with dataset, file, genes and cells columns");
        var seen = new HashSet<Path>();
        for (var sample : samples) {
            if (!seen.add(sample.matrix().path().toRealPath()))
                throw new IOException("Repeated count matrix at " + sample.id() + ". Supply one independent layer per row");
        }
        var hashes = new LinkedHashMap<String,String>();
        pins.forEach((key, pin) -> hashes.put(key, pin.sha256()));
        meta.put("input_sha256", hashes);
        meta.put("profile", "Seurat " + version);
        meta.put("nfeatures", settings.take());
        meta.put("span", settings.span());
        meta.put("clip", settings.clip());
        meta.put("integration_features", panelSize);
        var trend = SeuratFeatures.trend(options, dir, meta, warnings);
        meta.put("trend", trend == null ? "Java interpolated LOESS" : "R stats::loess");
        var datasets = new ArrayList<Map<String,Integer>>();
        var rankedHashes = new LinkedHashMap<String,String>();
        var root = Files.createDirectory(dir.resolve("samples"));
        warnings.add("Confirm the retained dataset list, count layer and spike-in policy. A QC run may omit "
                + "samples with no remaining cells. Feature IDs must denote the same genes across all datasets.");
        try (var paths = output(dir, "rankings.tsv", "dataset", "statistics");
             var audit = output(dir, "sample-summary.tsv", "dataset", "cells", "genes", "nonconstant",
                     "selected", "clip", "singular_local_fits", "recomputed_rows", "selected_ercc")) {
            for (var sample : samples) {
                String id = sample.id();
                Path target = Files.createDirectory(root.resolve(id));
                try {
                    datasets.add(fitOne(sample, target, settings, trend, audit, warnings));
                } catch (VariantScoreAnalysis.Unavailable | NoSuchFileException e) {
                    throw e;
                } catch (IllegalArgumentException | IOException e) {
                    throw new IOException("Dataset " + id + ". " + e.getMessage(), e);
                }
                rankedHashes.put(id, FollowupSupport.hash(target.resolve("statistics.tsv")));
                paths.printRecord(id, "samples/" + id + "/statistics.tsv");
            }
        }
        meta.put("statistics_sha256", rankedHashes);
        SeuratFeatures.panel(datasets, panelSize, dir, meta, warnings);
        for (var pin : pins.values()) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256()))
                throw new IOException("Input changed during feature selection. Restore " + pin.path());
        }
    }

    // Keep only the feature universe and ranks after each layer. Do not pool counts across samples.
    private static Map<String,Integer> fitOne(SeuratQc.Sample sample, Path dir, Settings settings,
            SeuratVariableFeatures.Trend trend, VariantScoreAnalysis.TableWriter audit,
            List<String> warnings) throws IOException {
        var matrix = new SeuratQcMatrix("MT-");
        SeuratQcSparse.read(sample.matrix(), sample.genes(), sample.cells(), matrix);
        int n = matrix.cells.size();
        long stored = matrix.cells.stream().mapToLong(c -> c.size).sum();
        if (stored > 100_000_000L) throw new IOException("More than 100 million stored values in one count layer");
        int[] pointers = new int[n+1], rows = new int[(int)stored];
        double[] values = new double[rows.length];
        int empty = 0;
        for (int i=0; i<n; i++) {
            var c = matrix.cells.get(i);
            c.copyTo(rows, values, pointers[i]);
            pointers[i+1] = pointers[i] + c.size;
            if (c.size == 0) empty++;
        }
        if (empty > 0) warnings.add(sample.id() + " has " + empty + " empty cells. Review cell filtering.");
        double clip = settings.clip().equals("auto") ? Math.sqrt(n)
                : AnalysisFileSupport.number(settings.clip(), "clip");
        var ids = matrix.genes.stream().map(SeuratQcMatrix.Gene::id).toList();
        var messages = new ArrayList<String>();
        var result = SeuratFeatures.fit(dir, ids, pointers, rows, values, settings.take(), settings.span(),
                clip, trend, settings.profile(), new LinkedHashMap<>(), messages);
        for (String message : messages) warnings.add(sample.id() + ". " + message);
        var ranks = new LinkedHashMap<String,Integer>();
        int selected = 0, controls = 0;
        for (int i=0; i<ids.size(); i++) {
            int rank = result.features().get(i).rank();
            ranks.put(ids.get(i), rank);
            if (rank > 0) {
                selected++;
                if (matrix.genes.get(i).spike()) controls++;
            }
        }
        audit.printRecord(sample.id(), n, ids.size(), result.nonconstant(), selected, clip,
                trend == null ? result.singularFits() : "NA", result.recomputed(), controls);
        if (controls > 0) warnings.add(sample.id() + " selected " + controls
                + " ERCC- rows. Review control features before integration.");
        return ranks;
    }
}
