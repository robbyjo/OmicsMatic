package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.HashMap;
import java.util.Set;
import java.util.TreeMap;

/** Count-sum operation of decoupler.get_pseudobulk in the two catalogued study releases. */
final class DecouplerPseudobulk {
    private DecouplerPseudobulk() {}

    record Profile(String name, String sample, String group, int cellCount, double totalCount,
                   double[] values, double[] proportions) {}
    record Result(List<String> genes, List<Profile> profiles) {}

    // NumPy string arrays sort by Unicode code point. Java String.compareTo sorts UTF-16 units.
    private static int compareNames(String left, String right) {
        int i = 0;
        int j = 0;
        while (i < left.length() && j < right.length()) {
            int a = left.codePointAt(i);
            int b = right.codePointAt(j);
            if (a != b) return Integer.compare(a, b);
            i += Character.charCount(a);
            j += Character.charCount(b);
        }
        return Integer.compare(left.length() - i, right.length() - j);
    }

    private record Key(String sample, String group) {
        String name() { return group == null ? sample : sample + "_" + group; }
    }

    private static final Comparator<Key> PROFILE_ORDER =
            Comparator.comparing(Key::group, Comparator.nullsFirst(DecouplerPseudobulk::compareNames))
                      .thenComparing(Key::sample, DecouplerPseudobulk::compareNames);

    /** Count data are paged so an observed combination of cell/sample labels can have only a few active genes. */
    private static final class Counts {
        private static final int BLOCK_SIZE = 128;
        final Key key;
        final double[][] sums;
        final int[][] detected;
        int cells;
        double total;

        Counts(Key key, int genes) {
            this.key = key;
            int blocks = genes == 0 ? 0 : (genes - 1) / BLOCK_SIZE + 1;
            sums = new double[blocks][];
            detected = new int[blocks][];
        }

        void add(int gene, double value) {
            int block = gene / BLOCK_SIZE;
            int offset = gene % BLOCK_SIZE;
            if (sums[block] == null) {
                sums[block] = new double[BLOCK_SIZE];
                detected[block] = new int[BLOCK_SIZE];
            }
            sums[block][offset] += value;
            detected[block][offset]++;
            total += value;
        }

        double value(int gene, boolean float64) {
            double[] block = sums[gene / BLOCK_SIZE];
            double result = block == null ? 0 : block[gene % BLOCK_SIZE];
            return float64 ? result : (double)(float) result;
        }

        double proportion(int gene) {
            int[] block = detected[gene / BLOCK_SIZE];
            return block == null ? 0 : (double)block[gene % BLOCK_SIZE] / cells;
        }
    }

    static final class Accumulator {
        private final boolean absoluteCountThreshold;
        private final boolean grouped;
        private final List<String> genes;
        private final Counts[] cells;
        private final Map<Key, Counts> counts = new TreeMap<>(PROFILE_ORDER);
        private final Set<String> groups = new HashSet<>();
        private double grandTotal;
        private boolean negativeValue;

        Accumulator(String edition, List<String> genes, List<String> sampleByCell, List<String> groupByCell) {
            if (!"1.4.0".equals(edition) && !"1.5.0".equals(edition)) {
                throw new IllegalArgumentException("Supported decoupler editions are 1.4.0 and 1.5.0");
            }
            absoluteCountThreshold = "1.5.0".equals(edition);
            grouped = groupByCell != null;
            if (genes == null || sampleByCell == null ||
                    (groupByCell != null && sampleByCell.size() != groupByCell.size())) {
                throw new IllegalArgumentException("Supply one sample and, when grouped, one group for each input cell");
            }
            Set<String> names = new HashSet<>(genes);
            if (names.contains(null) || names.size() != genes.size()) {
                throw new IllegalArgumentException("Use a unique, nonmissing identifier for each input gene");
            }
            this.genes = List.copyOf(genes);
            cells = new Counts[sampleByCell.size()];
            Set<String> samples = new HashSet<>();
            for (int i = 0; i < cells.length; i++) {
                String sample = sampleByCell.get(i);
                String group = groupByCell == null ? null : groupByCell.get(i);
                if (sample == null || (groupByCell != null && group == null)) {
                    throw new IllegalArgumentException("Missing sample or group for input cell " + (i + 1));
                }
                samples.add(sample);
                groups.add(group);
                Key key = new Key(sample, group);
                Counts bucket = counts.computeIfAbsent(key, k -> new Counts(k, genes.size()));
                bucket.cells++;
                cells[i] = bucket;
            }
            if (groupByCell != null) checkProfileNames(samples, groups);
        }

        // The original assigns each sample × group name to a pandas index, including unobserved combinations.
        // Ambiguous names overwrite rows and fail its QC-vector length assignment.
        private static void checkProfileNames(Set<String> samples, Set<String> groups) {
            for (String longer : samples) {
                for (int split = longer.indexOf('_'); split >= 0; split = longer.indexOf('_', split + 1)) {
                    if (!samples.contains(longer.substring(0, split))) continue;
                    String suffix = longer.substring(split + 1) + "_";
                    for (String group : groups) {
                        if (groups.contains(suffix + group)) {
                            throw new IllegalArgumentException("Ambiguous sample_group identifier: " + longer + "_" + group);
                        }
                    }
                }
            }
        }

        /** Supply each canonical cell/gene value once. Omitted coordinates have value zero. */
        void add(int cellIndex, int geneIndex, double count) {
            if (cellIndex < 0 || cellIndex >= cells.length || geneIndex < 0 || geneIndex >= genes.size()) {
                throw new IllegalArgumentException("Count coordinate outside the cell-by-gene matrix");
            }
            if (!Double.isFinite(count)) throw new IllegalArgumentException("Count matrix contains a nonfinite value");
            if (count == 0) return;
            negativeValue |= count < 0;
            grandTotal += count;
            cells[cellIndex].add(geneIndex, count);
        }

        Result finish(double minCells, double minCounts, Double minProp, Double minSamples,
                      boolean skipChecks, boolean float64) {
            if (!skipChecks) {
                if (negativeValue) throw new IllegalArgumentException("Count matrix contains negative values");
                // The releases test the whole-matrix sum, not the integrality of each entry.
                if (!Double.isFinite(grandTotal) || Math.rint(grandTotal) != grandTotal) {
                    throw new IllegalArgumentException("Noninteger total in decoupler sum mode");
                }
            }
            minCells = Math.max(1, minCells);
            minCounts = Math.max(1, minCounts);
            List<Counts> retained = new ArrayList<>();
            boolean[] active = new boolean[genes.size()];
            for (Counts bucket : counts.values()) {
                double thresholdCount = absoluteCountThreshold ? Math.abs(bucket.total) : bucket.total;
                if (bucket.cells < minCells || thresholdCount < minCounts) continue;
                boolean nonempty = false;
                for (int gene = 0; gene < active.length; gene++) {
                    if (bucket.value(gene, float64) != 0) {
                        active[gene] = true;
                        nonempty = true;
                    }
                }
                if (nonempty) retained.add(bucket);
            }
            if (minProp != null && minSamples != null) {
                filterByProportion(active, retained, minProp, minSamples);
            }

            Integer[] order = new Integer[genes.size()];
            for (int gene = 0; gene < order.length; gene++) order[gene] = gene;
            Arrays.sort(order, (a, b) -> compareNames(genes.get(a), genes.get(b)));
            int[] retainedGenes = Arrays.stream(order).filter(g -> active[g]).mapToInt(Integer::intValue).toArray();
            if (grouped && minProp != null && minSamples != null && retainedGenes.length == 0) {
                // NumPy gives an empty group-wise union a floating index dtype. AnnData rejects that index.
                throw new IllegalArgumentException("decoupler grouped prevalence filtering returned an empty gene index "
                        + "that AnnData cannot materialize. Check the group thresholds and input coverage.");
            }
            List<String> columns = Arrays.stream(retainedGenes).mapToObj(genes::get).toList();
            List<Profile> results = new ArrayList<>();
            for (Counts bucket : retained) {
                double[] values = new double[retainedGenes.length];
                double[] props = new double[retainedGenes.length];
                for (int j = 0; j < retainedGenes.length; j++) {
                    values[j] = bucket.value(retainedGenes[j], float64);
                    props[j] = bucket.proportion(retainedGenes[j]);
                }
                Key key = bucket.key;
                results.add(new Profile(key.name(), key.sample(), key.group(), bucket.cells, bucket.total, values, props));
            }
            return new Result(columns, List.copyOf(results));
        }

        private void filterByProportion(boolean[] active, List<Counts> retained, double minProp, double minSamples) {
            double threshold = Math.max(0, Math.min(1, minProp));
            Map<String, List<Counts>> byGroup = new HashMap<>();
            for (Counts bucket : retained) {
                byGroup.computeIfAbsent(bucket.key.group(), k -> new ArrayList<>()).add(bucket);
            }
            boolean[] selected = new boolean[active.length];
            for (String group : groups) {
                List<Counts> profiles = byGroup.getOrDefault(group, List.of());
                // The original clips within each group, including groups with zero surviving profiles.
                double required = Math.max(0, Math.min(profiles.size(), minSamples));
                if (required == 0) return;
                for (int gene = 0; gene < active.length; gene++) {
                    if (!active[gene] || selected[gene]) continue;
                    int votes = 0;
                    for (Counts bucket : profiles) {
                        if (bucket.proportion(gene) >= threshold) votes++;
                    }
                    if (votes >= required) selected[gene] = true;
                }
            }
            for (int gene = 0; gene < active.length; gene++) active[gene] &= selected[gene];
        }
    }
}
