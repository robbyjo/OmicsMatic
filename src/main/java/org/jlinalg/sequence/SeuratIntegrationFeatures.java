/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.*;

/** Seurat 5.6.0 SelectIntegrationFeatures on supplied variable-feature orders, with C collation. */
public final class SeuratIntegrationFeatures {
    private SeuratIntegrationFeatures() {}

    /** Counts are numbers of datasets. A zero output rank means this feature was not selected. */
    public record Result(String feature, int measured, int variable, double medianRank, int rank) {}

    /**
     * Each map describes the full measured feature universe of one assay. Positive ranks
     * must be consecutive from one. Zero means measured but unranked. An absent key
     * disqualifies the feature, even when every other dataset ranked it highly.
     * Returns selected features in order, followed by other variable features for audit.
     */
    public static List<Result> select(List<Map<String, Integer>> datasets, int nfeatures) {
        if (datasets == null || datasets.isEmpty() || nfeatures < 1)
            throw new IllegalArgumentException("Supply at least one dataset and a positive feature count");

        Map<String, List<Integer>> ranks = new HashMap<>();
        for (Map<String, Integer> dataset : datasets) {
            if (dataset == null || dataset.isEmpty())
                throw new IllegalArgumentException("Supply the measured features of every dataset");
            BitSet used = new BitSet();
            int count = 0;
            for (var entry : dataset.entrySet()) {
                String feature = entry.getKey();
                Integer rank = entry.getValue();
                if (feature == null || feature.isBlank() || feature.codePoints().anyMatch(
                        c -> Character.isISOControl(c) || Character.getType(c) == Character.SURROGATE))
                    throw new IllegalArgumentException("Supply nonblank feature IDs without control characters");
                if (rank == null || rank < 0 || rank > dataset.size() || used.get(rank))
                    throw new IllegalArgumentException("Use zero or a unique positive rank for " + feature);
                if (rank == 0) continue;
                used.set(rank);
                count++;
                ranks.computeIfAbsent(feature, ignored -> new ArrayList<>()).add(rank);
            }
            if (count == 0 || used.length() != count + 1)
                throw new IllegalArgumentException("Supply a nonempty variable feature list ranked consecutively from 1");
        }

        // Count exact String identities even for maps with a custom key comparator.
        Map<String, Integer> measured = new HashMap<>();
        for (var dataset : datasets)
            for (String name : dataset.keySet())
                if (ranks.containsKey(name)) measured.merge(name, 1, Integer::sum);

        var shared = new ArrayList<Result>();
        var missing = new ArrayList<Result>();
        for (var entry : ranks.entrySet()) {
            String name = entry.getKey();
            int coverage = measured.get(name);
            var values = entry.getValue();
            values.sort(null);
            int n = values.size();
            double median = (values.get((n - 1) / 2).doubleValue() + values.get(n / 2)) / 2;
            (coverage == datasets.size() ? shared : missing).add(new Result(name, coverage, n, median, 0));
        }
        if (shared.isEmpty())
            throw new IllegalArgumentException("No variable feature was measured in every dataset");

        Comparator<Result> byFrequency = Comparator.comparingInt(Result::variable).reversed()
                .thenComparing(Result::feature, SeuratIntegrationFeatures::compareC);
        shared.sort(byFrequency);
        int selected = Math.min(nfeatures, shared.size());
        int cutoff = shared.get(selected - 1).variable();
        int first = selected - 1, end = selected;
        while (first > 0 && shared.get(first - 1).variable() == cutoff) first--;
        while (end < shared.size() && shared.get(end).variable() == cutoff) end++;

        // Seurat sorts ALL rows above the cutoff together, then the cutoff group.
        // Stable sorts preserve the descending frequency table's order at equal medians.
        var byMedian = Comparator.comparingDouble(Result::medianRank);
        shared.subList(0, first).sort(byMedian);
        shared.subList(first, end).sort(byMedian);
        for (int i = 0; i < selected; i++) {
            Result r = shared.get(i);
            shared.set(i, new Result(r.feature(), r.measured(), r.variable(), r.medianRank(), i + 1));
        }
        missing.sort(byFrequency);
        shared.addAll(missing);
        return List.copyOf(shared);
    }

    // Unsigned UTF-8 byte order is code point order, including supplementary characters.
    private static int compareC(String left, String right) {
        int i = 0;
        while (i < left.length() && i < right.length()) {
            int a = left.codePointAt(i), b = right.codePointAt(i);
            if (a != b) return Integer.compare(a, b);
            i += Character.charCount(a);
        }
        return Integer.compare(left.length(), right.length());
    }
}
