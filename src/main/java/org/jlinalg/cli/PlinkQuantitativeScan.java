/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedDataset.Variant;
import static org.jlinalg.cli.PlinkQuantitative.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Stream each target once per round, with independent samples, predictor sets and winners. */
final class PlinkQuantitativeScan {
    private PlinkQuantitativeScan() {}

    private static double call(byte[] packed, int i) {
        return switch ((packed[i/4] >>> (2*(i%4))) & 3) {
            case 0 -> 2; case 2 -> 1; case 3 -> 0; default -> Double.NaN;
        };
    }

    private record Design(List<double[]> basis, double[] y) {}

    private static final class Search {
        final int index;
        final String name;
        final int[] columns;
        final Map<String,double[]> fixed;
        final Map<String,byte[]> leads = new LinkedHashMap<>();
        final int[] rows;
        int size, tested, withheld;
        double bestLog;
        Variant best;
        Design cached;
        boolean cacheable;

        Search(Data data, int j, int[] columns, Map<String,double[]> fixed) {
            this.index = j;
            this.name = data.traits().get(j);
            this.columns = columns;
            this.fixed = fixed;
            rows = new int[data.people().size()];
            samples: for (var p : data.people()) {
                if (!Double.isFinite(p.traits()[j])) continue;
                for (double[] g : fixed.values()) if (!Double.isFinite(g[p.index()])) continue samples;
                rows[size++] = p.index();
            }
        }

        int terms() { return columns.length + fixed.size() + leads.size(); }

        void condition(Variant v, byte[] packed) {
            leads.put(v.id(), packed);
            int write = 0;
            for (int i = 0; i < size; i++)
                if (Double.isFinite(call(packed, rows[i]))) rows[write++] = rows[i];
            size = write;
        }

        long reset(long available) {
            tested = withheld = 0;
            bestLog = Double.POSITIVE_INFINITY;
            best = null;
            cached = null;
            long needed = (long) size * (terms() + 2);
            cacheable = needed <= available;
            return cacheable ? available - needed : available;
        }

        int count(double[] g) {
            int n = 0;
            for (int i = 0; i < size; i++) if (Double.isFinite(g[rows[i]])) n++;
            return n;
        }

        // Missing target calls change the nuisance subspace. Only cache the full eligible design.
        private Design design(Data data, double[] g, int n) throws IOException {
            if (n == size && cached != null) return cached;
            double[] y = new double[n];
            double[][] x = new double[terms()][n];
            int h = 0;
            for (int i = 0; i < size; i++) {
                int row = rows[i];
                if (!Double.isFinite(g[row])) continue;
                var p = data.people().get(row);
                y[h] = p.traits()[index];
                int k = 0;
                for (int column : columns) x[k++][h] = p.cov()[column];
                for (double[] fixedColumn : fixed.values()) x[k++][h] = fixedColumn[row];
                for (byte[] lead : leads.values()) x[k++][h] = call(lead, row);
                h++;
            }
            var d = new Design(PlinkStrata.basis(x, n), y);
            if (cacheable && n == size) cached = d;
            return d;
        }

        PlinkStrata.Estimate fit(Data data, double[] g, int n) throws IOException {
            if (n <= terms()+2) throw new IOException("INSUFFICIENT_DF");
            var d = design(data, g, n);
            double[] genotype = new double[n];
            int h = 0;
            for (int i = 0; i < size; i++) {
                double v = g[rows[i]];
                if (Double.isFinite(v)) genotype[h++] = v;
            }
            return PlinkStrata.linear(d.y().clone(), genotype, d.basis());
        }

        String decision(Plan plan, int round, double threshold) {
            if (tested == 0) return withheld == 0 ? "EXHAUSTED" : "NO_USABLE_TESTS";
            if (!plan.forward()) return "SCAN";
            if (bestLog >= Math.log(threshold)) return "STOP_THRESHOLD";
            return round > plan.steps() ? "STEP_LIMIT" : "ADD";
        }
    }

    static void run(Path dir, Plan plan, Data data, int[][] selected, List<Integer> active,
            Map<String,double[]> fixed, PlinkBedDataset bed, Path bim, VariantScoreAnalysis.TableWriter issues,
            List<String> warnings, Map<String,Object> manifest) throws Exception {
        var searches = new ArrayList<Search>();
        for (int j : active) {
            boolean residual = plan.rankFirst() && !plan.beforeFit();
            searches.add(new Search(data, j, residual ? new int[0] : selected[j], fixed));
        }
        long passed = 0, failed = 0, read = 0;
        String[] header = plan.batch() ? new String[]{"trait", "round", "order", "id"}
                : new String[]{"round", "order", "id"};
        try (var results = output(dir, "results.tsv", "trait", "round", "chr", "pos", "id", "a1", "a2",
                     "n", "df", "beta", "se", "t", "p", "neg_log10_p");
             var rounds = output(dir, "rounds.tsv", "trait", "round", "conditions", "eligible", "tested",
                     "withheld", "best", "best_p", "threshold", "decision");
             var terms = output(dir, "conditions.tsv", header)) {
            double[] g = new double[data.people().size()];
            for (int round = 1; !searches.isEmpty(); round++) {
                long room = 12_000_000; // double entries, not a trait count limit
                for (Search s : searches) {
                    room = s.reset(room);
                    int seq = 0;
                    for (String id : fixed.keySet()) {
                        if (plan.batch()) terms.printRecord(s.name, round, ++seq, id);
                        else terms.printRecord(round, ++seq, id);
                    }
                    for (String id : s.leads.keySet()) {
                        if (plan.batch()) terms.printRecord(s.name, round, ++seq, id);
                        else terms.printRecord(round, ++seq, id);
                    }
                }
                long ordinal = 0;
                Set<String> seen = round == 1 ? new HashSet<>() : null;
                try (var in = PlinkGlmInputs.limited(bim, 1L << 30)) {
                    for (String line; (line = PlinkGlmInputs.line(in, 16384)) != null;) {
                        if (line.isBlank()) continue;
                        String[] f = line.strip().split("[ \\t]+");
                        if (f.length != 6 || seen != null && !seen.add(f[1]))
                            throw new IOException("Check BIM format and unique variant IDs");
                        var v = new Variant(f[0], f[1], Long.parseLong(f[3]), f[4], f[5], ordinal++);
                        validate(v);
                        if (fixed.containsKey(v.id())) continue;
                        boolean decoded = false;
                        for (Search s : searches) {
                            if (s.leads.containsKey(v.id())) continue;
                            if (!decoded) {
                                byte[] packed = bed.readPackedRow(v.ordinal());
                                for (int i = 0; i < g.length; i++) g[i] = call(packed, i);
                                decoded = true;
                                read++;
                            }
                            int n = s.count(g);
                            PlinkStrata.Estimate e;
                            try {
                                e = s.fit(data, g, n);
                            } catch (IOException invalid) {
                                issues.printRecord(s.name, round, v.id(), n, invalid.getMessage());
                                s.withheld++;
                                continue;
                            }
                            s.tested++;
                            results.printRecord(s.name, round, v.chromosome(), v.position(), v.id(), v.allele1(),
                                    v.allele2(), n, n-s.terms()-2, e.beta(), e.se(), e.beta()/e.se(),
                                    probability(e.lp()), -e.lp()/Math.log(10));
                            if (e.lp() < s.bestLog) {
                                s.bestLog = e.lp();
                                s.best = v;
                            }
                        }
                    }
                }
                if (ordinal != bed.variantCount()) throw new IOException("BIM changed during analysis");
                var remaining = new ArrayList<Search>();
                for (Search s : searches) {
                    s.cached = null;
                    passed += s.tested;
                    failed += s.withheld;
                    int conditions = fixed.size() + s.leads.size();
                    double threshold = conditions == 0 ? plan.initial() : plan.conditional();
                    String decision = s.decision(plan, round, threshold);
                    rounds.printRecord(s.name, round, conditions, s.size, s.tested, s.withheld,
                            s.best == null ? "NA" : s.best.id(), s.best == null ? "NA" : probability(s.bestLog),
                            plan.forward() ? threshold : "NA", decision);
                    if (decision.equals("STEP_LIMIT") || decision.equals("NO_USABLE_TESTS"))
                        warnings.add("WARNING. Conditional search incomplete (" + decision + ") for " + s.name
                                + ". Check rounds.tsv and issues.tsv. Review rank, missing calls and --max-steps.");
                    if (decision.equals("ADD")) {
                        s.condition(s.best, bed.readPackedRow(s.best.ordinal()));
                        remaining.add(s);
                    }
                }
                searches = remaining;
            }
        }
        if (passed == 0) throw new IOException("No reportable marker. Check fixed IDs, sample count, variation and rank");
        if (failed > 0) warnings.add("WARNING. " + failed + " marker tests withheld. Check issues.tsv for exclusions before interpreting leads.");
        manifest.put("target_rows_decoded", read);
        manifest.put("reportable_tests", passed);
        manifest.put("withheld_tests", failed);
    }
}
