/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later
 * Based on GWAS_E2G_benchmarking v1.0, Copyright (c) 2025 Engreitz Lab.
 * Original MIT terms are in META-INF/licenses/gwas-e2g-benchmarking.txt. */
package org.jlinalg.gwas;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Weeks silver-standard evaluation used in the P153 GWAS E2G benchmark. */
public final class GwasE2gGeneLinking {
    private GwasE2gGeneLinking() { }

    private record Candidate(String gene, double pops, double distance) { }
    private record ScoredGene(String gene, double score) { }
    private record Correct(String gene, double score) { }
    public record Counts(String trait, String method, boolean intersectPops, long sets,
                         long truthPairsCovered, long predictedPairs, long correct) { }
    public record Rank(String trait, String credibleSet, String gene, String method, double score,
                       int rank, boolean selected, boolean inTruth, boolean inTopPops) { }
    @FunctionalInterface
    public interface RankSink { void accept(Rank rank) throws IOException; }

    private static final class Locus {
        final List<Candidate> candidates = new ArrayList<>();
        final Set<String> truth = new LinkedHashSet<>();
        final Map<String, Double> maxima = new TreeMap<>();
    }
    private static final class Trait {
        final Map<String, Locus> loci = new LinkedHashMap<>();
        boolean intersects;
    }
    private static final class Tally {
        long covered;
        long predicted;
        long correct;
        Counts row(String trait, String method, boolean pops, int sets) {
            return new Counts(trait, method, pops, sets, covered, predicted, correct);
        }
    }

    public static final class Study {
        private final Map<String, Trait> traits = new LinkedHashMap<>();

        public void candidate(String trait, String credibleSet, String gene, boolean truth, double pops, double distance) {
            Locus locus = traits.computeIfAbsent(trait, ignored -> new Trait()).loci
                    .computeIfAbsent(credibleSet, ignored -> new Locus());
            locus.candidates.add(new Candidate(gene, pops, distance));
            if (truth) locus.truth.add(gene);
        }

        /** The original retains a zero row when a known trait intersects only ineligible loci. */
        public void intersection(String trait, String credibleSet, String gene, double score) {
            Trait group = traits.get(trait);
            if (group == null) return;
            group.intersects = true;
            Locus locus = group.loci.get(credibleSet);
            if (locus != null && !locus.truth.isEmpty()) {
                // R max() has na.rm=FALSE, so one missing contributing score propagates.
                locus.maxima.merge(gene, score, Math::max);
            }
        }

        public List<Counts> links(String method, int topPredicted, int topPops, RankSink ranks) throws IOException {
            List<Counts> result = new ArrayList<>();
            for (var traitEntry : traits.entrySet()) {
                String trait = traitEntry.getKey();
                Trait group = traitEntry.getValue();
                if (!group.intersects) continue;
                Tally all = new Tally();
                Tally pops = new Tally();
                for (var entry : group.loci.entrySet()) {
                    Locus locus = entry.getValue();
                    if (locus.maxima.isEmpty()) continue;
                    Set<String> popsGenes = new HashSet<>();
                    for (Candidate c : ordered(locus.candidates, true).subList(0, Math.min(topPops, locus.candidates.size()))) {
                        popsGenes.add(c.gene());
                    }
                    List<ScoredGene> predicted = new ArrayList<>();
                    locus.maxima.forEach((gene, score) -> predicted.add(new ScoredGene(gene, score)));
                    predicted.sort((a,b) -> descending(a.score(), b.score()));
                    int rank = 0;
                    boolean covered = false;
                    boolean coveredPops = false;
                    for (int i = 0; i < predicted.size(); i++) {
                        ScoredGene p = predicted.get(i);
                        // R rank(..., ties.method="min") gives missing values consecutive final ranks.
                        if (i == 0 || p.score() != predicted.get(i - 1).score()) rank = i + 1;
                        boolean selected = rank <= topPredicted;
                        boolean truth = locus.truth.contains(p.gene());
                        boolean inPops = popsGenes.contains(p.gene());
                        ranks.accept(new Rank(trait, entry.getKey(), p.gene(), method, p.score(), rank, selected, truth, inPops));
                        if (selected) {
                            covered = true;
                            all.predicted++;
                            if (truth) all.correct++;
                            if (inPops) {
                                coveredPops = true;
                                pops.predicted++;
                                if (truth) pops.correct++;
                            }
                        }
                    }
                    if (covered) all.covered += locus.truth.size();
                    if (coveredPops) pops.covered += locus.truth.size();
                }
                result.add(all.row(trait, method, false, group.loci.size()));
                result.add(pops.row(trait, method, true, group.loci.size()));
            }
            return result;
        }

        public List<Counts> baselines(int top, RankSink ranks) throws IOException {
            List<Counts> result = new ArrayList<>();
            for (boolean pops : List.of(true, false)) {
                String method = pops ? "PoPS" : "distanceToTSS";
                for (var traitEntry : traits.entrySet()) {
                    String trait = traitEntry.getKey();
                    Trait group = traitEntry.getValue();
                    Tally tally = new Tally();
                    for (var entry : group.loci.entrySet()) {
                        Locus locus = entry.getValue();
                        Set<String> predictions = new HashSet<>();
                        Set<Correct> correct = new HashSet<>();
                        List<Candidate> sorted = ordered(locus.candidates, pops);
                        List<Candidate> popsOrder = pops ? sorted : ordered(locus.candidates, true);
                        Set<String> topPops = new HashSet<>();
                        for (int i = 0; i < Math.min(top, popsOrder.size()); i++) topPops.add(popsOrder.get(i).gene());
                        for (int i = 0; i < sorted.size(); i++) {
                            Candidate c = sorted.get(i);
                            boolean selected = i < top;
                            boolean truth = locus.truth.contains(c.gene());
                            double score = pops ? c.pops() : c.distance();
                            ranks.accept(new Rank(trait, entry.getKey(), c.gene(), method, score, i + 1, selected, truth, topPops.contains(c.gene())));
                            if (selected) {
                                predictions.add(c.gene());
                                // The original PoPS distinct() keeps the score column; distance drops it.
                                if (truth) correct.add(new Correct(c.gene(), pops ? score : 0.0));
                            }
                        }
                        tally.predicted += predictions.size();
                        tally.correct += correct.size();
                        // An unmatched left_join produces one (credible set, missing truth) pair.
                        if (!predictions.isEmpty()) tally.covered += Math.max(1, locus.truth.size());
                    }
                    result.add(tally.row(trait, method, false, group.loci.size()));
                }
            }
            return result;
        }
    }

    private static List<Candidate> ordered(List<Candidate> original, boolean pops) {
        List<Candidate> sorted = new ArrayList<>(original);
        Comparator<Candidate> order = pops ? (a,b) -> descending(a.pops(), b.pops())
                                           : Comparator.comparingDouble(Candidate::distance);
        // Stable order matters: original row_number() resolves tied values by input row order.
        sorted.sort(order);
        return sorted;
    }

    private static int descending(double first, double second) {
        if (Double.isNaN(first)) return Double.isNaN(second) ? 0 : 1;
        if (Double.isNaN(second)) return -1;
        return first == second ? 0 : Double.compare(second, first);
    }
}
