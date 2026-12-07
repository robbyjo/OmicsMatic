/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.ScdrsScores;
import org.jlinalg.stats.Monocle131Statistics;

/** EWCE's inclusive empirical tail and within-annotation-level multiple testing. */
final class EwceEnrichment {
    private final EwceMatrix matrix;
    private final int[] draw;
    private final double[] hit, sampled, rounding, mean, m2;
    private final int[] exceed;
    private int iterations;

    EwceEnrichment(EwceMatrix matrix, int[] hits) {
        this.matrix = matrix;
        int cells = matrix.cells().length;
        draw = new int[hits.length];
        hit = new double[cells];
        sampled = new double[cells];
        rounding = new double[cells];
        mean = new double[cells];
        m2 = new double[cells];
        exceed = new int[cells];
        matrix.sums(hits, hit, rounding);
    }

    void bootstrap(int reps, int seed, Path replay, Path savedSums) throws IOException {
        EwceSampler sampler = replay == null ? new EwceSampler(seed, matrix.rows().length, draw.length) : null;
        try (BufferedReader reader = replay == null ? null : FollowupSupport.textReader(replay);
             BufferedWriter writer = savedSums == null ? null : Files.newBufferedWriter(savedSums)) {
            if (writer != null) writer.write("replicate\t" + String.join("\t", matrix.cells()) + "\n");
            for (int r = 0; r < reps; r++) {
                if (reader == null) sampler.draw(draw);
                else readDraw(reader, r + 1);
                matrix.sums(draw, sampled, rounding);
                iterations++;
                if (writer != null) writer.write(Integer.toString(iterations));
                for (int c = 0; c < sampled.length; c++) {
                    double value = sampled[c];
                    if (value >= hit[c]) exceed[c]++;
                    double delta = value - mean[c];
                    mean[c] += delta / iterations;
                    m2[c] += delta * (value - mean[c]);
                    if (writer != null) writer.write("\t" + Double.toString(value));
                }
                if (writer != null) writer.newLine();
            }
            if (reader != null && reader.readLine() != null) throw new IllegalArgumentException("Draw file exceeds --reps");
        }
    }

    private void readDraw(BufferedReader reader, int rep) throws IOException {
        String line = reader.readLine();
        if (line == null) throw new IllegalArgumentException("Draw file ended before replicate " + rep);
        String[] genes = line.isEmpty() ? new String[0] : line.split("\t", -1);
        if (genes.length != draw.length)
            throw new IllegalArgumentException("Replicate " + rep + " must have " + draw.length + " gene fields");
        for (int i = 0; i < genes.length; i++) {
            Integer index = matrix.indices().get(genes[i]);
            if (index == null) throw new IllegalArgumentException("Unknown or ineligible gene in replicate " + rep + ": " + genes[i]);
            draw[i] = index;
        }
    }

    void write(Path directory, int level, String adjustment, boolean sort, List<String> warnings) throws IOException {
        int n = hit.length;
        double[] p = new double[n], fold = new double[n], z = new double[n], sd = new double[n];
        Integer[] order = new Integer[n];
        List<String> undefined = new ArrayList<>();
        for (int c = 0; c < n; c++) {
            order[c] = c;
            p[c] = (double) exceed[c] / iterations;
            sd[c] = iterations == 1 ? Double.NaN : Math.sqrt(m2[c] / (iterations - 1));
            fold[c] = hit[c] / mean[c];
            z[c] = (hit[c] - mean[c]) / sd[c];
            if (!Double.isFinite(z[c]) || !Double.isFinite(fold[c])) undefined.add(matrix.cells()[c]);
        }
        if (!undefined.isEmpty()) warnings.add("Undefined or infinite fold changes or standardized distances were retained for "
                + String.join(", ", undefined) + ". Inspect the observed sum and the bootstrap mean and SD in sums.tsv.");
        double[] q = switch (adjustment) {
            case "BH", "fdr" -> ScdrsScores.benjaminiHochberg(p);
            case "holm" -> Monocle131Statistics.holm(p);
            case "bonferroni" -> Arrays.stream(p).map(v -> Math.min(1, n * v)).toArray();
            case "none" -> p;
            default -> throw new IllegalArgumentException("Use --mtc BH, fdr, holm, bonferroni or none");
        };
        if (sort) Arrays.sort(order, Comparator.<Integer>comparingDouble(c -> p[c])
                .thenComparing(c -> Double.isNaN(z[c])).thenComparing((a,b) -> Double.compare(z[b], z[a])));
        try (BufferedWriter results = Files.newBufferedWriter(directory.resolve("results.tsv"));
             BufferedWriter sums = Files.newBufferedWriter(directory.resolve("sums.tsv"))) {
            results.write("CellType\tannotLevel\tp\tfold_change\tsd_from_mean\tq\n");
            sums.write("CellType\thit_sum\tbootstrap_mean\tbootstrap_sd\texceedances\treps\n");
            for (int c : order) {
                String cell = matrix.cells()[c];
                FollowupSupport.row(results, new String[]{cell, Integer.toString(level), number(p[c]), number(fold[c]), number(z[c]), number(q[c])});
                FollowupSupport.row(sums, new String[]{cell, number(hit[c]), number(mean[c]), number(sd[c]), Integer.toString(exceed[c]), Integer.toString(iterations)});
            }
        }
    }

    private static String number(double value) {
        if (value == Double.POSITIVE_INFINITY) return "Inf";
        if (value == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(value);
    }
}
