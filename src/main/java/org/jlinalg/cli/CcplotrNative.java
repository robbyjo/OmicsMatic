/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class CcplotrNative {
    private CcplotrNative() {}
    static final Set<String> OPTIONS = Set.of("interactions", "expression", "option", "top", "cell-colors",
            "palette", "scale", "legend", "cex", "out");

    static List<CcplotrLayout.Input> select(Path path, int n, Map<String,Object> manifest) throws IOException {
        var values = new ArrayList<CcplotrLayout.Input>();
        long missing = 0;
        try (var table = CcplotrTable.open(path, "source", "target", "ligand", "receptor", "score")) {
            for (var row : table) {
                CcplotrTable.checkWidth(row);
                double score = CcplotrTable.number(row, "score");
                if (Double.isNaN(score)) {
                    missing++;
                    continue;
                }
                values.add(new CcplotrLayout.Input(row.getRecordNumber(), row.get("source"), row.get("target"),
                        row.get("ligand"), row.get("receptor"), score));
            }
        }
        if (values.size() < n && missing > 0)
            throw new IOException("A missing score would enter the requested top interactions. Supply scores or reduce --top");
        if (values.isEmpty()) throw new IOException("The interaction table contains no scored rows");
        values.sort(Comparator.comparingDouble(CcplotrLayout.Input::score).reversed());
        int end = Math.min(n, values.size());
        double cutoff = values.get(end - 1).score();
        while (end < values.size() && values.get(end).score() == cutoff) end++;
        manifest.put("input_interactions", values.size() + missing);
        manifest.put("missing_scores", missing);
        manifest.put("top_requested", n);
        manifest.put("selected_with_ties", end);
        manifest.put("cutoff_score", cutoff);
        return List.copyOf(values.subList(0, end));
    }

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        if (!options.getOrDefault("option", "C").equals("C"))
            throw new IOException("Use ccplotr original for options A and B, or --option C for the native expression plot");
        int n = FollowupSupport.integer(options, "top", 15, 1, Integer.MAX_VALUE);
        double cex = FollowupSupport.number(options, "cex", 1);
        if (!(cex > 0 && Double.isFinite(cex))) throw new IOException("Use a finite positive --cex");
        boolean scale = FollowupSupport.bool(options, "scale", false);
        boolean legend = FollowupSupport.bool(options, "legend", true);
        var selected = select(GgdistData.file(options, "interactions", manifest), n, manifest);
        var segments = new LinkedHashSet<String>();
        var cells = new LinkedHashSet<String>();
        for (var row : selected) {
            CcplotrTable.checkLabel(row.source());
            CcplotrTable.checkLabel(row.target());
            CcplotrTable.checkLabel(row.ligand());
            CcplotrTable.checkLabel(row.receptor());
            cells.add(row.source());
            segments.add(row.source() + "|" + row.ligand());
        }
        for (var row : selected) {
            cells.add(row.target());
            segments.add(row.target() + "|" + row.receptor());
        }
        var means = new LinkedHashMap<String,Double>();
        var expression = GgdistData.file(options, "expression", manifest);
        try (var table = CcplotrTable.open(expression, "gene", "cell_type", "mean_exp")) {
            for (var row : table) {
                CcplotrTable.checkWidth(row);
                String key = row.get("cell_type") + "|" + row.get("gene");
                if (!segments.contains(key)) continue;
                double value = CcplotrTable.number(row, "mean_exp");
                if (Double.isNaN(value)) throw new IOException("Missing measured mean expression for " + key
                        + ". The upstream minimum and maximum require finite matched observations");
                if (means.putIfAbsent(key, value) != null) throw new IOException("Duplicate matched expression row for " + key);
            }
        }
        if (means.isEmpty()) throw new IOException("No expression rows match the selected cell and gene labels");
        int absent = segments.size() - means.size();
        if (absent > 0) warnings.add(absent + " plotted cell-gene sectors have no matching expression row. Their bands are transparent. Check the gene and cell_type labels.");
        var range = means.values().stream().mapToDouble(Double::doubleValue).summaryStatistics();
        var breaks = CcplotrColors.breaks(range.getMin(), range.getMax());
        String palette = options.getOrDefault("palette", "BuPu");
        var stops = CcplotrColors.stops(palette, breaks.size());
        var expressionColors = new LinkedHashMap<String,String>();
        means.forEach((key, value) -> expressionColors.put(key, CcplotrColors.interpolate(value, breaks, stops)));
        Path cellFile = options.containsKey("cell-colors") ? GgdistData.file(options, "cell-colors", manifest) : null;
        var cellColors = CcplotrColors.cells(cells, cellFile, warnings);
        CcplotrLayout.draw(dir, selected, cellColors, means, expressionColors, breaks, stops, scale, legend, cex, warnings);
        manifest.put("option", "C");
        manifest.put("palette", palette);
        manifest.put("scale", scale);
        manifest.put("legend", legend);
        manifest.put("cex", cex);
        manifest.put("expression_breaks", breaks);
        manifest.put("matched_expression_sectors", means.size());
        manifest.put("unmatched_expression_sectors", absent);
    }
}
