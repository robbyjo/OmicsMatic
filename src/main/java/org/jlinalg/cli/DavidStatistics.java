/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.Comparator;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import jdistlib.HyperGeometric;

/** Counts refer to unique genes in a single functional annotation category. */
final class DavidStatistics {
    private DavidStatistics() {}
    static final double LN10 = Math.log(10);
    record Key(String category, String term) implements Comparable<Key> {
        @Override public int compareTo(Key other) {
            int c = category.compareTo(other.category);
            return c == 0 ? term.compareTo(other.term) : c;
        }
    }

    record Margins(int count, int listTotal, int popHits, int popTotal) {
        Margins {
            if (popTotal <= 0 || listTotal <= 0 || popHits <= 0 || count < 0 ||
                    popHits > popTotal || listTotal > popTotal || count > Math.min(popHits,listTotal) ||
                    (long)listTotal-count > popTotal-popHits)
                throw new IllegalArgumentException("Invalid 2-by-2 margins (count, list_total, pop_hits, pop_total): "
                        + count + ", " + listTotal + ", " + popHits + ", " + popTotal);
        }
    }

    static final class Row {
        final Key key;
        final Margins margins;
        final BitSet queryGenes;
        final double fisherLog, easeLog, massLog, fold;
        double benjamini = Double.NaN, sidak = Double.NaN;
        Row(Key key, Margins m, BitSet queryGenes) {
            this.key = key;
            this.margins = m;
            this.queryGenes = queryGenes;
            int x = m.count, n = m.listTotal, k = m.popHits, N = m.popTotal;
            fisherLog = x == 0 ? 0 : tail(x,n,k,N);
            easeLog = x <= 1 ? 0 : tail(x-1,n-1,k,N);
            // Literal mass of the jackknifed table is a diagnostic for published historical DAVID reports.
            massLog = x == 0 ? Double.NaN : HyperGeometric.density(x-1.0,k,N-k,n-1,true);
            fold = ((double)x / n) / ((double)k / N);
        }

        private static double tail(int hits, int draws, int successes, int population) {
            return HyperGeometric.cumulative(hits-1.0,successes,population-successes,draws,false,true);
        }
    }

    /** BH step-up over unique positive-hit terms in each complete category; EASE filters are applied later. */
    static Map<String,Integer> adjust(List<Row> rows, boolean complete) {
        Map<String,List<Row>> byCategory = new TreeMap<>();
        for (Row row : rows) {
            if (row.margins.count > 0) byCategory.computeIfAbsent(row.key.category, k -> new ArrayList<>()).add(row);
        }
        Map<String,Integer> sizes = new TreeMap<>();
        for (var entry : byCategory.entrySet()) {
            var group = entry.getValue();
            int tests = group.size();
            sizes.put(entry.getKey(),tests);
            if (!complete) continue;
            group.sort(Comparator.comparingDouble(r -> r.easeLog));
            double best = 0;
            for (int i=tests-1; i>=0; i--) {
                Row row = group.get(i);
                best = Math.min(best,row.easeLog + Math.log((double)tests/(i+1)));
                row.benjamini = Math.exp(best);
                row.sidak = -Math.expm1(tests * Math.log1p(-Math.exp(row.easeLog)));
            }
        }
        return sizes;
    }

    static double groupScore(List<Row> members) {
        return -members.stream().mapToDouble(r -> r.easeLog).average().orElseThrow()/LN10;
    }
}
