/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.mrpresso.MrPressoRandom;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;

/** HPRep stage 3 smoothing selection on the two chromosome 1 contact matrices. */
final class HpRepTuning {
    private static final int TRIALS = 10;
    private static final int MAX_WIDTH = 20;
    private static final int R_HASH_SAMPLING_THRESHOLD = 10_000_000;

    private HpRepTuning() {}

    record Width(int h, double[] trials, double mean) {}

    record Result(int h, List<Width> widths) {
        void write(Path path) throws IOException {
            try (BufferedWriter out = Files.newBufferedWriter(path, StandardCharsets.UTF_8)) {
                out.write("width\ttrial\tscc\tmean_scc\tselected\n");
                for (Width width : widths) {
                    for (int i = 0; i < width.trials().length; i++) {
                        out.write(width.h() + "\t" + (i + 1) + "\t" + width.trials()[i] + "\t"
                                + width.mean() + "\t" + (width.h() == h) + "\n");
                    }
                }
            }
        }
    }

    static Result select(double[][] first, double[][] second, int seed) {
        if (first.length < 2 || first.length != second.length) {
            throw new IllegalArgumentException("HPRep tuning requires at least two shared chromosome 1 anchor rows.");
        }
        int rows = first.length;
        int cols = first[0].length;
        if (cols < 2 || cols % 2 != 0 || (long) rows * cols > Integer.MAX_VALUE) {
            throw new IllegalArgumentException("HPRep tuning requires a representable, even number of signed-offset columns.");
        }
        int nonzero = 0;
        for (int r = 0; r < rows; r++) {
            if (first[r].length != cols || second[r].length != cols) {
                throw new IllegalArgumentException("HPRep tuning matrices must use the same rows and signed offsets.");
            }
            for (double value : first[r]) {
                if (value != 0) nonzero++;
            }
        }
        if (nonzero < 4) {
            throw new IllegalArgumentException("HPRep tuning samples one quarter of nonzero entries in the first sample. "
                    + "Fewer than four entries give an undefined stopping ratio. Check the chr1 inputs or supply --smooth.");
        }
        // R vectorizes matrices down each column. The second matrix receives exactly the same mask.
        int[] positions = new int[nonzero];
        int k = 0;
        for (int c = 0; c < cols; c++) {
            for (int r = 0; r < rows; r++) {
                if (first[r][c] != 0) positions[k++] = c * rows + r;
            }
        }

        MrPressoRandom rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        List<Width> widths = new ArrayList<>();
        double[][] left = new double[rows][cols];
        double[][] right = new double[rows][cols];
        double previous = Double.NaN;
        for (int h = 0; h <= MAX_WIDTH; h++) {
            double[] trials = new double[TRIALS];
            double sum = 0;
            for (int trial = 0; trial < TRIALS; trial++) {
                int[] picks = sampleIndices(positions.length, rng);
                for (int index : picks) {
                    int pos = positions[index];
                    left[pos % rows][pos / rows] = first[pos % rows][pos / rows];
                    right[pos % rows][pos / rows] = second[pos % rows][pos / rows];
                }
                trials[trial] = HpRepNative.correlation(HpRepNative.smooth(left, h), HpRepNative.smooth(right, h));
                sum += trials[trial];
                for (int index : picks) {
                    int pos = positions[index];
                    left[pos % rows][pos / rows] = 0;
                    right[pos % rows][pos / rows] = 0;
                }
            }
            double mean = sum / TRIALS;
            widths.add(new Width(h, trials, mean));
            if (h > 0) {
                double ratio = mean / previous;
                if (Double.isNaN(ratio)) {
                    throw new IllegalArgumentException("HPRep smoothing selection produced an undefined ratio at width "
                            + h + ". Check chromosome 1 variation, select another tuning pair, or supply --smooth.");
                }
                // The original returns h-1 both at the first ratio below 1.01 and at its loop limit.
                if (ratio < 1.01 || h == MAX_WIDTH) return new Result(h - 1, List.copyOf(widths));
            }
            previous = mean;
        }
        throw new IllegalStateException("HPRep tuning did not reach its final width.");
    }

    private static int[] sampleIndices(int population, MrPressoRandom rng) {
        int size = population / 4;
        if (population <= 2_000_000) return rng.sampleWithoutReplacement(population, size);
        int[] picks = new int[size];
        if (population > R_HASH_SAMPLING_THRESHOLD) {
            // R sample.int uses hash-based duplicate rejection for this sampling fraction on large populations.
            BitSet used = new BitSet(population);
            for (int i = 0; i < size; i++) {
                int index = rng.sampleIndex(population);
                int attempts = 1;
                while (used.get(index) && attempts++ < 100) index = rng.sampleIndex(population);
                used.set(index);
                picks[i] = index;
            }
        } else {
            int[] available = new int[population];
            for (int i = 0; i < population; i++) available[i] = i;
            for (int i = 0; i < size; i++) {
                int index = rng.sampleIndex(population - i);
                picks[i] = available[index];
                available[index] = available[population - i - 1];
            }
        }
        return picks;
    }
}
