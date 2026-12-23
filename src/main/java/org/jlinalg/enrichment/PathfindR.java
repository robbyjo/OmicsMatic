/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.enrichment;

import java.util.*;

/**
 * Statistical stages of pathfindR 1.6.4 (Ulgen, Ozisik and Sezerman, 2019).
 * A run supplies the scored subnetworks of each search iteration in file order.
 * The input processing and each of the three aggregation levels follow the
 * corresponding R functions in this version. No network search is performed here.
 */
public final class PathfindR {
    private PathfindR() {}

    public record Input(String gene, double change, double p) {
        public Input {
            identifier(gene);
            finite(change, "change");
            probability(p, "input P value");
        }
    }

    /** One alias_symbol, symbol row in the original database query order. */
    public record Alias(String alias, String symbol) {
        public Alias { identifier(alias); identifier(symbol); }
    }

    public record Gene(String original, String gene, double change, double p) {
        public Gene {
            identifier(original);
            identifier(gene);
            finite(change, "change");
            probability(p, "gene P value");
        }
    }

    /** Counts follow the input P filter, duplicate collapse, floor and PIN mapping respectively. */
    public record Processed(List<Gene> genes, int significant, int duplicate, int floored, int unmapped) {
        public Processed { genes = List.copyOf(genes); }
    }

    public record Term(String id, String description, List<String> genes) {
        public Term {
            identifier(id);
            Objects.requireNonNull(description, "term description");
            genes = checkedGenes(genes);
        }
    }

    public record Network(double score, List<String> genes) {
        public Network {
            finite(score, "network score");
            genes = checkedGenes(genes);
            if (genes.isEmpty()) throw new IllegalArgumentException("Missing subnetwork members");
        }
    }

    /** One-based source positions, score cutoff, and count of significant gene occurrences. */
    public record Filter(int iteration, int network, double score, double threshold, int hits, boolean retained) {}

    /** Passing term within a retained subnetwork, in raw P value order. */
    public record Hit(int iteration, int network, String id, double fold, double p, double adjP,
                      List<String> nonsig) {
        public Hit { nonsig = List.copyOf(nonsig); }
    }

    public record Iteration(Hit best, double support) {}

    public record Summary(String id, String description, double fold, int occurrence, double support,
                          double lowestP, double highestP, List<String> up, List<String> down,
                          List<String> nonsig) {
        public Summary {
            up = List.copyOf(up);
            down = List.copyOf(down);
            nonsig = List.copyOf(nonsig);
        }
    }

    public record Result(List<Filter> filters, List<Hit> hits, List<Iteration> iterations,
                         List<Summary> summary, int eligibleTerms) {
        public Result {
            filters = List.copyOf(filters);
            hits = List.copyOf(hits);
            iterations = List.copyOf(iterations);
            summary = List.copyOf(summary);
        }
    }

    /**
     * Match input_testing and input_processing. Supply an empty alias list for
     * convert2alias=FALSE. A nonempty list must preserve the alias query order.
     * PIN membership is case insensitive, but duplicate and alias comparisons are exact.
     */
    public static Processed process(List<Input> input, Collection<String> background,
                                    double cutoff, List<Alias> aliases) {
        probability(cutoff, "P value threshold");
        if (input.size() < 2) throw new IllegalArgumentException("Provide at least two input rows");
        Set<String> pin = universe(background);
        List<Input> selected = new ArrayList<>();
        Set<String> names = new HashSet<>();
        for (Input in : input) {
            if (in.p <= cutoff) {
                selected.add(in);
                names.add(in.gene);
            }
        }
        if (selected.isEmpty()) throw new IllegalArgumentException("No input genes passed the P value threshold");
        int significant = selected.size(), duplicate = significant - names.size();
        if (duplicate > 0) {
            // The order of missing symbols matters when aliases compete for a PIN gene.
            selected.sort(Comparator.comparingDouble(Input::p));
            names.clear();
            selected.removeIf(g -> !names.add(g.gene));
        }

        Set<String> occupied = new HashSet<>();
        for (Input in : selected) if (pin.contains(upper(in.gene))) occupied.add(in.gene);
        Map<String, Set<String>> symbols = new HashMap<>();
        List<Alias> candidates = new ArrayList<>();
        for (Alias row : aliases) {
            if (names.contains(row.alias))
                symbols.computeIfAbsent(row.alias, k -> new HashSet<>()).add(row.symbol);
            if (pin.contains(upper(row.alias))) candidates.add(row);
        }

        int floored = 0, unmapped = 0;
        List<Gene> mapped = new ArrayList<>();
        for (Input in : selected) {
            if (in.p < 1e-13) floored++;
            String name = in.gene;
            if (!pin.contains(upper(name))) {
                Set<String> matches = symbols.get(name);
                name = "NOT_FOUND";
                // The R helper selects the last available alias in the full query.
                if (matches != null) {
                    for (int i = candidates.size() - 1; i >= 0; i--) {
                        Alias candidate = candidates.get(i);
                        if (matches.contains(candidate.symbol) && occupied.add(candidate.alias)) {
                            name = candidate.alias;
                            break;
                        }
                    }
                }
            }
            if (name.equals("NOT_FOUND")) unmapped++;
            else mapped.add(new Gene(in.gene, name, in.change, Math.max(1e-13, in.p)));
        }
        mapped.sort(Comparator.comparingDouble(Gene::p));
        names.clear();
        mapped.removeIf(g -> !names.add(g.gene));
        if (mapped.size() < 2) throw new IllegalArgumentException("Fewer than two significant genes mapped to the PIN");
        return new Processed(mapped, significant, duplicate, floored, unmapped);
    }

    /**
     * Apply filterActiveSnws, enrichment_analyses, summarize_enrichment_results and
     * annotate_term_genes. Use quantile -1 to disable score filtering. Supply one
     * gene-set collection per call. minSize and maxSize apply before PIN matching.
     */
    public static Result run(Processed input, Collection<String> background, List<Term> terms,
                             List<List<Network>> runs, int minSize, int maxSize, double quantile,
                             double minSigFraction, String adjustment, double threshold) {
        if (minSize < 0 || maxSize < minSize)
            throw new IllegalArgumentException("Check minimum and maximum gene set sizes");
        if (quantile != -1) probability(quantile, "score quantile");
        probability(minSigFraction, "significant gene fraction");
        probability(threshold, "enrichment threshold");
        String method = switch (adjustment.toLowerCase(Locale.ROOT)) {
            case "bonferroni", "holm", "hochberg", "by", "none" -> adjustment.toLowerCase(Locale.ROOT);
            case "bh", "fdr" -> "bh";
            default -> throw new IllegalArgumentException("Choose bonferroni, BH, fdr, BY, holm, hochberg or none");
        };
        if (runs.isEmpty()) throw new IllegalArgumentException("Supply one list per search iteration");
        Set<String> pin = universe(background);
        Set<String> sig = new HashSet<>(), up = new HashSet<>(), down = new HashSet<>();
        for (Gene g : input.genes) {
            String name = upper(g.gene);
            if (!pin.contains(name)) throw new IllegalArgumentException("Processed gene absent from PIN: " + g.gene);
            sig.add(name);
            (g.change >= 0 ? up : down).add(name);
        }
        if (input.genes.size() < 2) throw new IllegalArgumentException("Provide at least two mapped genes");
        Index index = new Index(terms, minSize, maxSize, pin, sig, input.genes.size());
        double required = Math.max(2.0, minSigFraction * input.genes.size());
        List<Filter> filters = new ArrayList<>();
        List<Hit> hits = new ArrayList<>();
        List<Iteration> iterations = new ArrayList<>();
        for (int i = 0; i < runs.size(); i++) {
            List<Network> networks = runs.get(i);
            if (networks.isEmpty()) continue;
            double limit = scoreThreshold(networks, quantile);
            int start = hits.size(), retained = 0;
            for (int j = 0; j < networks.size(); j++) {
                Network network = networks.get(j);
                List<String> members = new ArrayList<>(network.genes.size());
                int count = 0;
                for (String gene : network.genes) {
                    String name = upper(gene);
                    members.add(name);
                    if (sig.contains(name)) count++;
                }
                boolean keep = network.score > limit && count >= required;
                filters.add(new Filter(i+1, j+1, network.score, limit, count, keep));
                if (!keep) continue;
                retained++;
                index.test(i+1, j+1, members, sig, method, threshold, hits);
            }
            if (start != hits.size()) collapse(hits.subList(start, hits.size()), retained, iterations);
        }
        return new Result(filters, hits, iterations, summarize(iterations, index.terms, up, down),
                index.terms.size());
    }

    private static double scoreThreshold(List<Network> networks, double quantile) {
        double[] scores = networks.stream().mapToDouble(Network::score).sorted().toArray();
        if (quantile == -1) return scores[0] - 1;
        // R quantile type 7 uses a one-based fractional index.
        double rank = 1 + (scores.length - 1) * quantile;
        int lo = (int) rank;
        double fraction = rank - lo;
        if (fraction == 0 || scores[lo-1] == scores[lo]) return scores[lo-1];
        return (1 - fraction) * scores[lo-1] + fraction * scores[lo];
    }

    private record Test(int term, double p) {}
    private record Margin(int size, int pool, int overlap) {}

    /** Reverse memberships and fold enrichment are shared by all subnetworks and iterations. */
    private static final class Index {
        final Map<String, Term> terms = new LinkedHashMap<>();
        final Map<String, List<Integer>> memberships = new HashMap<>();
        final Map<Margin, Double> cache = new HashMap<>();
        final String[] ids;
        final int[] pool, overlaps;
        final double[] fold;
        final int population;
        final double harmonic;

        Index(List<Term> supplied, int min, int max, Set<String> pin, Set<String> sig, int nSig) {
            population = pin.size();
            for (Term t : supplied) {
                if (t.genes.size() < min || t.genes.size() > max) continue;
                if (terms.putIfAbsent(t.id, t) != null) throw new IllegalArgumentException("Repeated term ID: " + t.id);
            }
            ids = terms.keySet().toArray(String[]::new);
            pool = new int[ids.length];
            overlaps = new int[ids.length];
            fold = new double[ids.length];
            double sum = 0, compensation = 0;
            for (int i = 0; i < ids.length; i++) {
                double y = 1.0 / (i+1) - compensation, next = sum + y;
                compensation = (next - sum) - y;
                sum = next;
                Term term = terms.get(ids[i]);
                if (term.genes.size() > population)
                    throw new IllegalArgumentException("PIN smaller than gene set " + term.id);
                Set<String> seen = new HashSet<>();
                int inSig = 0, inPin = 0;
                for (String g : term.genes) {
                    String name = upper(g);
                    boolean present = pin.contains(name);
                    if (present) pool[i]++;
                    // hyperg_test uses vector membership counts, fold uses distinct intersections.
                    if (!seen.add(name)) continue;
                    if (present) inPin++;
                    if (sig.contains(name)) inSig++;
                    memberships.computeIfAbsent(name, k -> new ArrayList<>()).add(i);
                }
                fold[i] = ((double) inSig / nSig) / ((double) inPin / population);
            }
            harmonic = sum;
        }

        void test(int iteration, int network, List<String> members, Set<String> sig,
                  String method, double threshold, List<Hit> hits) {
            if (members.size() > population) throw new IllegalArgumentException("PIN smaller than subnetwork");
            List<Integer> touched = new ArrayList<>();
            for (String gene : members) {
                List<Integer> indices = memberships.get(gene);
                if (indices == null) continue;
                for (int i : indices) if (overlaps[i]++ == 0) touched.add(i);
            }
            List<Test> tests = new ArrayList<>(touched.size());
            for (int i : touched) {
                Margin m = new Margin(members.size(), pool[i], overlaps[i]);
                if (cache.size() > 100_000) cache.clear();
                double p = cache.computeIfAbsent(m, k -> jdistlib.HyperGeometric.cumulative(
                        k.overlap - 1.0, k.pool, population - k.pool, k.size, false, false));
                probability(p, "hypergeometric probability");
                tests.add(new Test(i, p));
            }
            // Untouched terms have P=1. They contribute to every adjustment family.
            if (threshold == 1) {
                for (int i = 0; i < ids.length; i++) if (overlaps[i] == 0) tests.add(new Test(i, 1));
            }
            for (int i : touched) overlaps[i] = 0;
            tests.sort(Comparator.comparingDouble(Test::p).thenComparingInt(Test::term));
            double[] adjusted = adjust(tests, ids.length, harmonic, method);
            Map<Integer,List<String>> nonsig = new HashMap<>();
            for (int i = 0; i < tests.size(); i++) {
                if (adjusted[i] <= threshold) nonsig.put(tests.get(i).term, new ArrayList<>());
            }
            if (nonsig.isEmpty()) return;
            for (String gene : new LinkedHashSet<>(members)) {
                if (sig.contains(gene)) continue;
                List<Integer> indices = memberships.get(gene);
                if (indices == null) continue;
                for (int i : indices) {
                    List<String> list = nonsig.get(i);
                    if (list != null) list.add(gene);
                }
            }
            for (int i = 0; i < tests.size(); i++) {
                Test t = tests.get(i);
                if (adjusted[i] <= threshold)
                    hits.add(new Hit(iteration, network, ids[t.term], fold[t.term], t.p, adjusted[i], nonsig.get(t.term)));
            }
        }
    }

    /** stats::p.adjust on ascending P values, including any implicit trailing ones. */
    private static double[] adjust(List<Test> tests, int n, double harmonic, String method) {
        double[] result = new double[tests.size()];
        if (method.equals("holm") || method.equals("bonferroni") || method.equals("none")) {
            double maximum = 0;
            for (int i = 0; i < result.length; i++) {
                double p = tests.get(i).p;
                if (method.equals("holm")) p = maximum = Math.max(maximum, (n - i) * p);
                else if (method.equals("bonferroni")) p *= n;
                result[i] = Math.min(1, p);
            }
        } else {
            double minimum = 1;
            for (int i = result.length - 1; i >= 0; i--) {
                double scale = switch (method) {
                    case "hochberg" -> n - i;
                    case "by" -> harmonic * n / (i + 1);
                    default -> (double) n / (i + 1);
                };
                result[i] = minimum = Math.min(minimum, scale * tests.get(i).p);
            }
        }
        return result;
    }

    private static void collapse(List<Hit> hits, int retained, List<Iteration> output) {
        Map<String,Integer> counts = new HashMap<>();
        for (Hit hit : hits) counts.merge(hit.id, 1, Integer::sum);
        List<Hit> ordered = new ArrayList<>(hits);
        ordered.sort(Comparator.comparingDouble(Hit::adjP));
        for (Hit hit : ordered) {
            Integer count = counts.remove(hit.id);
            if (count != null) output.add(new Iteration(hit, (double) count / retained));
        }
    }

    private static List<Summary> summarize(List<Iteration> iterations, Map<String,Term> terms,
                                           Set<String> up, Set<String> down) {
        Map<String,List<Iteration>> groups = new LinkedHashMap<>();
        for (Iteration iteration : iterations)
            groups.computeIfAbsent(iteration.best.id, k -> new ArrayList<>()).add(iteration);
        List<Summary> result = new ArrayList<>();
        for (var entry : groups.entrySet()) {
            Term term = terms.get(entry.getKey());
            List<Iteration> group = entry.getValue();
            double[] support = new double[group.size()];
            double lowest = 1, highest = 0;
            for (int i = 0; i < group.size(); i++) {
                Iteration current = group.get(i);
                support[i] = current.support;
                lowest = Math.min(lowest, current.best.adjP);
                highest = Math.max(highest, current.best.adjP);
            }
            Arrays.sort(support);
            double median = (support[(support.length - 1) / 2] + support[support.length / 2]) / 2;
            List<String> positive = new ArrayList<>(), negative = new ArrayList<>();
            for (String member : term.genes) {
                String name = upper(member);
                if (up.contains(name)) positive.add(member);
                if (down.contains(name)) negative.add(member);
            }
            // R fills the group summaries before deduplication, preserving the earliest row.
            Hit first = group.get(0).best;
            result.add(new Summary(term.id, term.description, first.fold, group.size(), median,
                    lowest, highest, positive, negative, first.nonsig));
        }
        result.sort(Comparator.comparingDouble(Summary::lowestP));
        return result;
    }

    private static String upper(String gene) { return gene.toUpperCase(Locale.ROOT); }

    private static Set<String> universe(Collection<String> background) {
        Set<String> pin = new HashSet<>();
        for (String name : background) {
            identifier(name);
            pin.add(upper(name));
        }
        if (pin.isEmpty()) throw new IllegalArgumentException("Missing PIN background");
        return pin;
    }

    private static List<String> checkedGenes(List<String> genes) {
        genes.forEach(PathfindR::identifier);
        return List.copyOf(genes);
    }

    private static void identifier(String value) {
        if (value == null || value.isBlank() || value.codePoints().anyMatch(Character::isISOControl))
            throw new IllegalArgumentException("Supply nonblank identifiers without control characters");
    }

    private static void finite(double value, String field) {
        if (!Double.isFinite(value)) throw new IllegalArgumentException("Check finite " + field);
    }

    private static void probability(double p, String field) {
        if (!(p >= 0 && p <= 1)) throw new IllegalArgumentException("Check " + field + " in [0, 1]");
    }
}
