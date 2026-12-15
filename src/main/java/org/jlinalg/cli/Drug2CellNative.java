/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.jlinalg.stats.NumpyRandomState;

/** Streaming per-cell gene-set means and expression-matched backgrounds. */
final class Drug2CellNative {
    private Drug2CellNative() {}

    /** Dense inputs use their input precision. Sparse implicit entries count as observed zero. */
    static final class GeneMeans {
        private final double[] sums;
        private final long[] missing;
        private final boolean float32, sparse;
        private long rows;

        GeneMeans(int genes, boolean float32, boolean sparse) {
            if (genes < 1) throw new IllegalArgumentException("Supply a nonempty expression feature axis");
            this.sums = new double[genes];
            this.missing = new long[genes];
            this.float32 = float32;
            this.sparse = sparse;
        }

        void add(double[] values) {
            if (sparse || values.length != sums.length)
                throw new IllegalArgumentException("Expected a dense expression row matching the feature axis");
            rows++;
            for (int i = 0; i < values.length; i++) addValue(i, values[i]);
        }

        void addSparse(int[] cols, double[] values) {
            if (!sparse) throw new IllegalArgumentException("Expected dense rows for this accumulator");
            checkSparse(cols, values, sums.length);
            rows++;
            for (int i = 0; i < cols.length; i++) addValue(cols[i], values[i]);
        }

        private void addValue(int i, double value) {
            if (float32) value = (float)value;
            if (Double.isNaN(value)) missing[i]++;
            else if (float32) sums[i] = (float)(sums[i] + value);
            else sums[i] += value;
        }

        double[] finish() {
            if (rows == 0) throw new IllegalArgumentException("No expression rows to average");
            double[] means = new double[sums.length];
            for (int g = 0; g < means.length; g++) {
                long count = rows - missing[g];
                means[g] = count == 0 ? Double.NaN : sums[g] / count;
                if (float32 && !sparse) means[g] = (float)means[g];
            }
            return means;
        }
    }

    /** Match the compressed-column sum before the original float64 division. */
    static double cscColumnMean(double[] storedValues, int totalCells, boolean float32) {
        if (totalCells < 1) throw new IllegalArgumentException("A CSC mean requires at least one cell");
        double[] nonzero = new double[storedValues.length];
        int n = 0, missing = 0;
        for (double entry : storedValues) {
            double value = float32 ? (float)entry : entry;
            if (Double.isNaN(value)) missing++;
            else if (value != 0) nonzero[n++] = value;
        }
        // np.add.reduceat seeds with the first entry and reduces the remaining entries.
        double sum = n == 0 ? 0 : add(nonzero[0], pairwise(nonzero, 1, n - 1, float32), float32);
        return sum / (totalCells - (double)missing);
    }

    private static double add(double x, double y, boolean float32) {
        return float32 ? (float)(x + y) : x + y;
    }

    private static double pairwise(double[] x, int start, int length, boolean float32) {
        if (length < 8) {
            double sum = -0.0;
            for (int i = start; i < start + length; i++) sum = add(sum, x[i], float32);
            return sum;
        }
        if (length > 128) {
            int half = (length / 2) & ~7;
            return add(pairwise(x, start, half, float32), pairwise(x, start + half, length - half, float32), float32);
        }
        double[] lanes = Arrays.copyOfRange(x, start, start + 8);
        int full = length & ~7;
        for (int i = 8; i < full; i += 8) for (int j = 0; j < 8; j++)
            lanes[j] = add(lanes[j], x[start + i + j], float32);
        double left = add(add(lanes[0], lanes[1], float32), add(lanes[2], lanes[3], float32), float32);
        double right = add(add(lanes[4], lanes[5], float32), add(lanes[6], lanes[7], float32), float32);
        double sum = add(left, right, float32);
        for (int i = full; i < length; i++) sum = add(sum, x[start + i], float32);
        return sum;
    }

    private static void checkSparse(int[] cols, double[] values, int n) {
        if (cols.length != values.length) throw new IllegalArgumentException("Sparse indices and values differ in length");
        for (int c : cols) if (c < 0 || c >= n) throw new IllegalArgumentException("Sparse expression column outside feature axis");
    }

    private record Background(int[] geneBin, int[] controlBin, int[] controlSize, double[] binValues) {}

    static Plan prepare(String[] genes, Map<String,List<String>> sets, String method, int nBins,
                        int ctrlSize, long seed, double[] geneMeans) {
        boolean controlled = switch (method) {
            case "mean" -> false;
            case "seurat" -> true;
            default -> throw new IllegalArgumentException("Use mean or seurat for gene-set scoring");
        };
        if (genes.length == 0) throw new IllegalArgumentException("Supply a nonempty expression feature axis");
        Map<String,List<Integer>> axis = new HashMap<>();
        for (int g = 0; g < genes.length; g++) {
            if (genes[g] == null || genes[g].isEmpty()) throw new IllegalArgumentException("Empty gene identifier");
            axis.computeIfAbsent(genes[g], ignored -> new ArrayList<>()).add(g);
        }
        Background background = null;
        if (controlled) {
            if (nBins < 2 || ctrlSize < 0) throw new IllegalArgumentException("Use at least two bins and a nonnegative control size");
            if (geneMeans == null || geneMeans.length != genes.length) throw new IllegalArgumentException("Supply one mean per expression feature for seurat scoring");
            background = background(geneMeans, nBins, ctrlSize, seed);
        }
        List<String> names = new ArrayList<>(), dropped = new ArrayList<>();
        List<List<String>> matched = new ArrayList<>();
        List<int[]> positions = new ArrayList<>();
        for (var entry : sets.entrySet()) {
            if (entry.getKey() == null || entry.getKey().isEmpty()) throw new IllegalArgumentException("Empty target-set name");
            BitSet selected = new BitSet();
            for (String gene : entry.getValue()) {
                var columns = axis.get(gene);
                if (columns != null) for (int c : columns) selected.set(c);
            }
            int[] indices = selected.stream().toArray();
            if (indices.length == 0) {
                dropped.add(entry.getKey());
                continue;
            }
            names.add(entry.getKey());
            positions.add(indices);
            matched.add(Arrays.stream(indices).mapToObj(i -> genes[i]).toList());
        }
        return new Plan(genes.length, names, dropped, matched, positions.toArray(int[][]::new), background);
    }

    private static Background background(double[] means, int bins, int controlSize, long seed) {
        int n = means.length;
        int groupWidth = (int)Math.rint(n / (double)(bins - 1));
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = i;
        // pandas rank(method="min") gives tied features the same one-based rank.
        Arrays.sort(order, Comparator.comparingDouble(g -> means[g] == 0 ? 0 : means[g]));
        List<Double> keys = new ArrayList<>();
        int[] assignments = new int[n];
        int rank = 0;
        for (int j = 0; j < n; j++) {
            double mean = means[order[j]];
            if (j == 0 || mean != means[order[j-1]]) rank = j + 1;
            double cut = Double.isNaN(mean) ? Double.NaN : Math.floor(rank / (double)groupWidth);
            if (keys.isEmpty() || Double.compare(cut, keys.get(keys.size()-1)) != 0) keys.add(cut);
            assignments[order[j]] = keys.size() - 1;
        }
        List<List<Integer>> candidates = new ArrayList<>();
        for (int b = 0; b < keys.size(); b++) candidates.add(new ArrayList<>());
        // A NaN bin is present, but equality with its NaN key selects no control genes.
        for (int g = 0; g < n; g++) if (!Double.isNaN(means[g])) candidates.get(assignments[g]).add(g);
        int[] controlBin = new int[n], sizes = new int[keys.size()];
        Arrays.fill(controlBin, -1);
        NumpyRandomState rng = new NumpyRandomState(seed);
        for (int b = 0; b < candidates.size(); b++) {
            List<Integer> members = candidates.get(b);
            for (int i = members.size() - 1; i > 0; i--)
                Collections.swap(members, i, HarmonyPytorchKmeans.numpyIndex(rng, i));
            sizes[b] = Math.min(controlSize, members.size());
            for (int i = 0; i < sizes[b]; i++) controlBin[members.get(i)] = b;
        }
        return new Background(assignments, controlBin, sizes, keys.stream().mapToDouble(Double::doubleValue).toArray());
    }
    static final class Plan {
        private final int geneCount;
        private final List<String> setNames, droppedSets;
        private final List<List<String>> matchedGenes;
        private final int[][] targets, binsBySet;
        private final int[] geneOffsets, memberships;
        private final Background background;

        private Plan(int geneCount, List<String> names, List<String> dropped, List<List<String>> matched,
                     int[][] targets, Background background) {
            this.geneCount = geneCount;
            this.setNames = List.copyOf(names);
            this.droppedSets = List.copyOf(dropped);
            this.matchedGenes = List.copyOf(matched);
            this.targets = targets;
            this.background = background;
            geneOffsets = new int[geneCount + 1];
            for (int[] set : targets) for (int g : set) geneOffsets[g+1]++;
            for (int g = 0; g < geneCount; g++) geneOffsets[g+1] = Math.addExact(geneOffsets[g+1], geneOffsets[g]);
            memberships = new int[geneOffsets[geneCount]];
            int[] next = geneOffsets.clone();
            binsBySet = new int[targets.length][];
            for (int s = 0; s < targets.length; s++) {
                BitSet occupied = new BitSet();
                for (int g : targets[s]) {
                    memberships[next[g]++] = s;
                    if (background != null) {
                        int b = background.geneBin()[g];
                        if (!Double.isNaN(background.binValues()[b])) occupied.set(b);
                    }
                }
                binsBySet[s] = occupied.stream().toArray();
            }
        }

        List<String> setNames() { return setNames; }
        List<String> droppedSets() { return droppedSets; }
        List<List<String>> matchedGenes() { return matchedGenes; }

        double[] score(double[] values) {
            if (values.length != geneCount) throw new IllegalArgumentException("Expression row does not match the feature axis");
            return evaluate(null, values);
        }

        double[] scoreSparse(int[] columnIndices, double[] storedValues) {
            checkSparse(columnIndices, storedValues, geneCount);
            return evaluate(columnIndices, storedValues);
        }
        private double[] evaluate(int[] columns, double[] values) {
            double[] scores = new double[targets.length];
            double[] profiles = background == null ? new double[0] : new double[background.controlSize().length];
            boolean exceptional = false;
            for (int j = 0; j < values.length; j++) {
                int g = columns == null ? j : columns[j];
                double value = values[j];
                if (!Double.isFinite(value)) exceptional = true;
                if (value == 0) continue;
                for (int pos = geneOffsets[g]; pos < geneOffsets[g+1]; pos++) {
                    int s = memberships[pos];
                    scores[s] += value * (1.0 / targets[s].length);
                }
                if (background != null) {
                    int b = background.controlBin()[g];
                    if (b >= 0) profiles[b] += value * (1.0 / background.controlSize()[b]);
                }
            }
            // Matrix products propagate each stored nonfinite value through zero weights.
            if (exceptional) {
                for (int j = 0; j < values.length; j++) if (!Double.isFinite(values[j])) {
                    int g = columns == null ? j : columns[j];
                    for (int s = 0; s < scores.length; s++)
                        if (Arrays.binarySearch(targets[s],g) < 0) scores[s] = Double.NaN;
                    for (int b = 0; b < profiles.length; b++)
                        if (b != background.controlBin()[g]) profiles[b] = Double.NaN;
                }
            }
            if (background == null) return scores;
            boolean finiteProfiles = true;
            for (int b = 0; b < profiles.length; b++) {
                if (background.controlSize()[b] == 0 && values.length > 0) profiles[b] = Double.NaN;
                if (!Double.isFinite(profiles[b])) finiteProfiles = false;
            }
            for (int s = 0; s < scores.length; s++) {
                int[] bins = binsBySet[s];
                if (bins.length == 0) { scores[s] = Double.NaN; continue; }
                double weight = 1.0 / bins.length;
                double control = 0;
                if (finiteProfiles) {
                    for (int b : bins) control += profiles[b] * weight;
                } else {
                    for (int b = 0; b < profiles.length; b++)
                        control += profiles[b] * (Arrays.binarySearch(bins, b) < 0 ? 0 : weight);
                }
                scores[s] -= control;
            }
            return scores;
        }
    }
}
