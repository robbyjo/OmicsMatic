/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** The candidate and model rules of legacy SnapATAC predictGenePeakPair, applied to named tabular matrices. */
final class SnapAtacLinks {
    private SnapAtacLinks() {}
    private static final String HEADER = "gene\tfeature\tchromosome\tstart\tend\tstrand\tbeta\tstde\tzvalue\tPval\tlogPval\n";
    record Range(String name, String chromosome, int start, int end, String strand) {}

    static List<Range> features(Path file) throws IOException { return ranges(file, "feature"); }

    private static List<Range> ranges(Path file, String name) throws IOException {
        List<Range> rows = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        try (var table = new OmniPathTable(file)) {
            int id = table.column(name), chr = table.column("chromosome"), start = table.column("start");
            int end = table.column("end"), strand = table.column("strand");
            for (String[] row; (row = table.next()) != null;) {
                String label = row[id];
                if (label.isBlank() || row[chr].isBlank() || !seen.add(label))
                    throw new IOException("Missing or duplicate " + name + " identity or missing chromosome in " + file + ": " + label);
                if (!Set.of("+", "-", "*").contains(row[strand]))
                    throw new IOException("Use GRanges strands +, - or * in " + file + " for " + label + ".");
                try {
                    int lo = Integer.parseInt(row[start]), hi = Integer.parseInt(row[end]);
                    if (hi < lo) throw new NumberFormatException();
                    rows.add(new Range(label, row[chr], lo, hi, row[strand]));
                } catch (NumberFormatException e) {
                    throw new IOException("Invalid 1-based closed " + name + " window for " + label + " in " + file, e);
                }
            }
        }
        if (rows.isEmpty()) throw new IOException("Missing " + name + " rows in " + file);
        return rows;
    }

    /** Match queryHits(findOverlaps(features, window)) including GRanges wildcard strands and input order. */
    private static final class RangeIndex {
        private final Map<String,List<Integer>> byChr = new HashMap<>();
        private final Map<String,int[]> maximumEnd = new HashMap<>();
        private final List<Range> values;

        RangeIndex(List<Range> features) {
            values = features;
            for (int i = 0; i < features.size(); i++)
                byChr.computeIfAbsent(features.get(i).chromosome, ignored -> new ArrayList<>()).add(i);
            for (var e : byChr.entrySet()) {
                List<Integer> index = e.getValue();
                index.sort(Comparator.comparingInt(i -> values.get(i).start));
                int[] max = new int[index.size()];
                int maximum = Integer.MIN_VALUE;
                for (int i = 0; i < index.size(); i++) {
                    maximum = Math.max(maximum, values.get(index.get(i)).end);
                    max[i] = maximum;
                }
                maximumEnd.put(e.getKey(), max);
            }
        }

        List<Integer> overlaps(Range w) {
            List<Integer> index = byChr.get(w.chromosome);
            if (index == null) return List.of();
            int[] ends = maximumEnd.get(w.chromosome);
            int low = 0, high = index.size();
            while (low < high) {
                int middle = (low + high) >>> 1;
                if (ends[middle] < w.start) low = middle + 1;
                else high = middle;
            }
            List<Integer> result = new ArrayList<>();
            for (int i = low; i < index.size(); i++) {
                int id = index.get(i);
                Range f = values.get(id);
                if (f.start > w.end) break;
                if (f.end >= w.start && (f.strand.equals("*") || w.strand.equals("*") || f.strand.equals(w.strand))) result.add(id);
            }
            result.sort(Integer::compare);
            return result;
        }
    }

    private static Map<String,double[]> expression(Path file, List<String> genes, List<String> cells) throws IOException {
        Map<String,Integer> cellIndex = new HashMap<>();
        for (int i = 0; i < cells.size(); i++) cellIndex.put(cells.get(i), i);
        boolean[] seen = new boolean[cells.size()];
        Map<String,double[]> result = new LinkedHashMap<>();
        try (var t = new OmniPathTable(file)) {
            int cell = t.column("cell");
            int[] columns = new int[genes.size()];
            double[][] data = new double[genes.size()][cells.size()];
            for (int i = 0; i < genes.size(); i++) {
                String gene = genes.get(i);
                columns[i] = t.column(gene);
                result.put(gene, data[i]);
            }
            for (String[] row; (row = t.next()) != null;) {
                Integer id = cellIndex.get(row[cell]);
                if (id == null || seen[id]) throw new IOException("Unknown or duplicate expression cell '" + row[cell] + "'.");
                seen[id] = true;
                for (int i = 0; i < data.length; i++) {
                    String text = row[columns[i]];
                    if (text.equals("NA") || text.equals("NaN") || text.isEmpty()) data[i][id] = Double.NaN;
                    else {
                        try {
                            data[i][id] = Double.parseDouble(text);
                            if (!Double.isFinite(data[i][id])) throw new NumberFormatException();
                        } catch (NumberFormatException e) {
                            throw new IOException("Invalid expression value for " + genes.get(i) + " at cell " + row[cell], e);
                        }
                    }
                }
            }
        }
        for (int i = 0; i < seen.length; i++)
            if (!seen[i]) throw new IOException("Missing expression row for cell '" + cells.get(i) + "'.");
        return result;
    }

    private static Path required(Map<String,String> options, String key) {
        return Path.of(FollowupSupport.required(options, key));
    }

    static void write(Map<String,String> options, Path out) throws Exception {
        List<Range> features = features(required(options,"features")), windows = ranges(required(options,"windows"),"gene");
        List<String> cells = SnapAtacMatrix.cells(required(options,"cells"));
        if (features.size() == 1 || cells.size() < 2)
            throw new IOException("Original predictGenePeakPair requires multiple input features and cells.");
        SnapAtacMatrix m = SnapAtacMatrix.read(required(options,"matrix"),features.size(),cells.size());
        for (double v : m.values)
            if (v > 1) throw new IOException("Input matrix is not binarized. Supply the original binary pmat or bmat.");
        double[] coverage = new double[features.size()];
        for (int i = 0; i < coverage.length; i++)
            for (int j = m.offsets[i]; j < m.offsets[i+1]; j++) coverage[i] += m.values[j];
        var x = expression(required(options,"expression"),windows.stream().map(Range::name).toList(),cells);
        var ranges = new RangeIndex(features);
        List<String> warnings = new ArrayList<>();
        try (var links = Files.newBufferedWriter(out.resolve("links.tsv"),StandardOpenOption.CREATE_NEW);
             var summary = Files.newBufferedWriter(out.resolve("link-summary.tsv"),StandardOpenOption.CREATE_NEW)) {
            links.write(HEADER);
            summary.write("gene\tchromosome\tstart\tend\tstrand\toverlapping_features\tpositive_coverage_features\n");
            for (Range w : windows) {
                List<Integer> overlaps = ranges.overlaps(w);
                List<Integer> positive = overlaps.stream().filter(i -> coverage[i] > 0).toList();
                if (overlaps.isEmpty() || positive.isEmpty())
                    throw new IOException(w.name + ": no peaks with positive coverage in the supplied gene window.");
                if (overlaps.size() == 1 || positive.size() == 1)
                    throw new IOException(w.name + ": the original matrix drops its only candidate column. Use a source window with multiple retained features.");
                FollowupSupport.row(summary, new String[]{w.name,w.chromosome,Integer.toString(w.start),Integer.toString(w.end),
                        w.strand,Integer.toString(overlaps.size()),Integer.toString(positive.size())});
                Design design = design(w.name, x.get(w.name), warnings);
                for (int id : positive)
                    writeFeature(m, features.get(id), id, w.name, design, true, links, warnings);
            }
        }
        if (!warnings.isEmpty()) Files.write(out.resolve("links-warning.txt"), warnings, StandardOpenOption.CREATE_NEW);
    }

    private record Pair(String gene, int feature) {}
    private record Design(double[] predictor, int[] fitted, double[] response) {}

    /** The P153 uniform analysis fits only the supplied candidate pairs, retaining the two-sided Wald p for either sign. */
    static void writePairs(Map<String,String> options, Path out) throws Exception {
        List<Range> features = features(required(options,"features"));
        List<String> cells = SnapAtacMatrix.cells(required(options,"cells"));
        SnapAtacMatrix matrix = SnapAtacMatrix.read(required(options,"matrix"),features.size(),cells.size());
        for (double value : matrix.values)
            if (value != 0 && value != 1) throw new IOException("P153 used binarized accessibility. Supply the post-binarization feature matrix.");
        Map<String,Integer> featureIds = new HashMap<>();
        for (int i = 0; i < features.size(); i++) featureIds.put(features.get(i).name, i);
        Set<String> genes = new LinkedHashSet<>();
        List<Pair> pairs = new ArrayList<>();
        try (var t = new OmniPathTable(required(options,"pairs"))) {
            int gene = t.column("gene"), feature = t.column("feature");
            for (String[] r; (r = t.next()) != null;) {
                Integer id = featureIds.get(r[feature]);
                if (id == null || r[gene].isBlank())
                    throw new IOException("Candidate gene or feature is missing: '" + r[gene] + "', '" + r[feature] + "'.");
                pairs.add(new Pair(r[gene],id));
                genes.add(r[gene]);
            }
        }
        if (pairs.isEmpty()) throw new IOException("Supply eligible P153 gene/feature pairs.");
        var expression = expression(required(options,"expression"),List.copyOf(genes),cells);
        List<String> warnings = new ArrayList<>();
        try (var links = Files.newBufferedWriter(out.resolve("links.tsv"),StandardOpenOption.CREATE_NEW)) {
            links.write(HEADER);
            // Only the active gene needs working vectors. Preserve arbitrary candidate order and duplicates.
            String previous = null;
            Design current = null;
            for (Pair p : pairs) {
                if (!p.gene.equals(previous)) {
                    current = design(p.gene,expression.get(p.gene),warnings);
                    previous = p.gene;
                }
                writeFeature(matrix, features.get(p.feature), p.feature, p.gene, current, false, links, warnings);
            }
        }
        if (!warnings.isEmpty()) Files.write(out.resolve("links-warning.txt"), warnings, StandardOpenOption.CREATE_NEW);
    }

    private static Design design(String gene, double[] expression, List<String> warnings) {
        int count = 0;
        for (double value : expression) if (!Double.isNaN(value)) count++;
        if (count == expression.length) return new Design(expression, null, new double[count]);
        int[] fitted = new int[expression.length];
        double[] x = new double[count];
        int next = 0;
        for (int i = 0; i < expression.length; i++) {
            if (Double.isNaN(expression[i])) fitted[i] = -1;
            else {
                fitted[i] = next;
                x[next++] = expression[i];
            }
        }
        warnings.add(gene + ": omitted " + (expression.length-count) + " missing expression values, as in glm's complete-case fit.");
        return new Design(x,fitted,new double[count]);
    }

    private static void writeFeature(SnapAtacMatrix matrix, Range feature, int id, String gene, Design design,
                                     boolean positiveOnly, BufferedWriter links, List<String> warnings) throws IOException {
        Arrays.fill(design.response, 0);
        for (int j = matrix.offsets[id]; j < matrix.offsets[id+1]; j++) {
            int index = matrix.indices[j];
            int cell = design.fitted == null ? index : design.fitted[index];
            if (cell >= 0) design.response[cell] = matrix.values[j];
        }
        SnapAtacBinomial.Fit fit;
        try {
            fit = SnapAtacBinomial.fit(design.predictor,design.response,positiveOnly);
        } catch (IOException | IllegalArgumentException e) {
            throw new IOException(gene + " / " + feature.name + ": " + e.getMessage(), e);
        }
        FollowupSupport.row(links, new String[]{gene,feature.name,feature.chromosome,Integer.toString(feature.start),
                Integer.toString(feature.end),feature.strand,number(fit.beta()),number(fit.se()),number(fit.z()),
                number(fit.p()),number(fit.logP())});
        for (var warning : fit.warnings()) warnings.add(gene + " / " + feature.name + ": " + warning.message);
    }

    private static String number(double value) {
        return Double.isInfinite(value) ? (value > 0 ? "Inf" : "-Inf") : Double.toString(value);
    }
}
