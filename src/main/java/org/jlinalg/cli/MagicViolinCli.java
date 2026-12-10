/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.plot.PlotOptions;
import org.jlinalg.plot.Plots;

final class MagicViolinCli {
    private static final String HELP = """
            magic violin --imputed imputed.tsv --metadata cells.tsv --gene NAME --group COLUMN --out NEW
            The matrix starts with cell followed by gene columns. Metadata starts with cell and
            contains the named group. Supply one annotation per matrix cell, in any row order.
            Writes violin.png, distribution.tsv and summary.tsv in the input expression units.
            """;

    private MagicViolinCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("imputed", "metadata", "gene", "group", "out"));
            return VariantScoreAnalysis.execute("magic", "violin", options, out, err, (work, manifest, warnings) -> {
                Path input = Path.of(FollowupSupport.required(options, "imputed"));
                Path meta = Path.of(FollowupSupport.required(options, "metadata"));
                String gene = FollowupSupport.required(options, "gene");
                String group = FollowupSupport.required(options, "group");
                var matrix = MagicNativeInput.read(input);
                int col = matrix.features().indexOf(gene);
                if (col < 0) throw new IOException("Gene '" + gene + "' is absent from the imputed matrix");
                var labels = readGroups(meta, group);
                if (!labels.keySet().equals(new HashSet<>(matrix.cells())))
                    throw new IOException("Metadata and imputed matrix must contain exactly the same cell identifiers");
                Map<String, List<Double>> groups = new LinkedHashMap<>();
                try (var raw = VariantScoreAnalysis.output(work, "distribution.tsv", "cell", "group", "gene", "value")) {
                    for (int i = 0; i < matrix.cells().size(); i++) {
                        String cell = matrix.cells().get(i);
                        String label = labels.get(cell);
                        double value = matrix.values()[i][col];
                        raw.printRecord(cell, label, gene, value);
                        groups.computeIfAbsent(label, key -> new ArrayList<>()).add(value);
                    }
                }
                Map<String, double[]> series = new LinkedHashMap<>();
                try (var stats = VariantScoreAnalysis.output(work, "summary.tsv", "group", "gene", "cells",
                        "zeros", "minimum", "q1", "median", "q3", "maximum")) {
                    for (var entry : groups.entrySet()) {
                        double[] values = entry.getValue().stream().mapToDouble(Double::doubleValue).sorted().toArray();
                        long zeros = Arrays.stream(values).filter(v -> v == 0.0).count();
                        stats.printRecord(entry.getKey(), gene, values.length, zeros, values[0],
                                quantile(values, 0.25), quantile(values, 0.5), quantile(values, 0.75),
                                values[values.length - 1]);
                        if (values[0] == values[values.length - 1])
                            warnings.add("Group '" + entry.getKey() + "' has no expression spread. Its displayed density uses a fallback bandwidth.");
                        series.put(entry.getKey(), values);
                    }
                }
                var plot = PlotOptions.builder().title(gene).xLabel(group).yLabel("Imputed expression")
                        .size(Math.max(760, Math.min(4096, series.size() * 120 + 140)), 560).build();
                Plots.violinPlot(series, plot).save(work.resolve("violin.png"));
                manifest.put("imputed_sha256", FollowupSupport.hash(input));
                manifest.put("metadata_sha256", FollowupSupport.hash(meta));
                manifest.put("gene", gene);
                manifest.put("group", group);
                manifest.put("cells", matrix.cells().size());
                manifest.put("groups", series.size());
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See magic violin --help.");
            return 2;
        }
    }

    private static Map<String, String> readGroups(Path path, String column) throws IOException {
        try (var reader = FollowupSupport.textReader(path)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Metadata is empty");
            if (line.startsWith("\uFEFF")) line = line.substring(1);
            var header = DelimitedData.parse(line, '\t', 1, path);
            int group = header.indexOf(column);
            if (header.isEmpty() || !header.get(0).equals("cell") || group <= 0
                    || header.stream().anyMatch(String::isBlank) || new HashSet<>(header).size() != header.size())
                throw new IOException("Metadata needs unique named columns starting with cell and a group column '" + column + "'");
            Map<String, String> labels = new HashMap<>();
            long row = 1;
            while ((line = reader.readLine()) != null) {
                var fields = DelimitedData.parse(line, '\t', ++row, path);
                if (fields.size() != header.size() || fields.get(0).isBlank() || fields.get(group).isBlank())
                    throw new IOException("Missing or malformed cell annotation at metadata row " + row);
                if (labels.putIfAbsent(fields.get(0), fields.get(group)) != null)
                    throw new IOException("Duplicated cell identifier at metadata row " + row);
            }
            return labels;
        }
    }

    private static double quantile(double[] values, double probability) {
        double index = (values.length - 1) * probability;
        int lower = (int) index;
        return values[lower] * (1 - (index - lower)) + values[(int) Math.ceil(index)] * (index - lower);
    }
}
