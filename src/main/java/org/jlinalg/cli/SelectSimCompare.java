/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R017 matched primary/metastatic runs. Keep the article and notebook rules separate. */
final class SelectSimCompare {
    private SelectSimCompare() {}

    private static final int RUNS = 10;
    private static final int FULL = (1 << RUNS) - 1;
    private static final double ALPHA = 0.25;
    private static final String NA = "NA";

    private enum Arm { P, M, null_P, null_M }

    private record Pair(String a, String b) implements Comparable<Pair> {
        static Pair of(String a, String b) throws IOException {
            if (a.equals(b) || invalid(a) || invalid(b))
                throw new IOException("Use two distinct, nonmissing SFE identifiers without surrounding whitespace");
            return a.compareTo(b) < 0 ? new Pair(a,b) : new Pair(b,a);
        }
        private static boolean invalid(String gene) {
            return gene.equals(NA) || gene.equals("NaN") || !gene.equals(gene.strip())
                    || gene.chars().anyMatch(Character::isISOControl);
        }
        @Override public int compareTo(Pair p) {
            int byFirst = a.compareTo(p.a);
            return byFirst != 0 ? byFirst : b.compareTo(p.b);
        }
    }

    private static double parse(String text, String name) throws IOException {
        if (text.equals(NA) || text.equals("NaN")) return Double.NaN;
        return number(text,name);
    }

    private static final class Series {
        final double[] effects = new double[RUNS];
        int present, scored, tested, significant;

        void add(int index, double effect, double fdr) {
            int bit = 1 << index;
            effects[index] = effect;
            present |= bit;
            if (Double.isFinite(effect)) scored |= bit;
            if (Double.isFinite(fdr)) tested |= bit;
            if (fdr <= ALPHA) significant |= bit;
        }

        boolean complete() { return scored == FULL && tested == FULL; }
        int hits() { return Integer.bitCount(significant); }
        int usableHits() { return Integer.bitCount(significant & scored); }
        double mean() throws IOException { return scored == FULL ? average(FULL) : Double.NaN; }
        double hitMean() throws IOException { return average(significant & scored); }

        private double average(int mask) throws IOException {
            if (mask == 0) return Double.NaN;
            // Traverse by run number, independent of input row order. Compensate for cancellation.
            double sum = 0, correction = 0;
            for (int i=0; i<RUNS; i++) {
                if ((mask & (1 << i)) == 0) continue;
                double v = effects[i], next = sum + v;
                correction += Math.abs(sum) >= Math.abs(v) ? (sum - next) + v : (v - next) + sum;
                sum = next;
            }
            double result = (sum + correction) / Integer.bitCount(mask);
            if (!Double.isFinite(result)) throw new IOException("wES overflow while averaging runs");
            return result;
        }
    }

    private static final class Match {
        final Series p = new Series(), m = new Series(), np = new Series(), nm = new Series();
        Series arm(Arm arm) {
            return switch (arm) { case P -> p; case M -> m; case null_P -> np; case null_M -> nm; };
        }
        boolean hit() { return p.hits() + m.hits() > 0; }
        boolean complete() { return p.complete() && m.complete(); }
        boolean mainNull() { return hit() && np.scored == FULL && nm.scored == FULL; }
        boolean notebookNull() { return np.usableHits() > 0 && nm.usableHits() > 0; }
    }

    private static double delta(double m, double p) throws IOException {
        double d = m - p;
        if (Double.isInfinite(d)) throw new IOException("Difference of wES means exceeds finite range");
        return d;
    }
    private static Object value(double d) { return Double.isFinite(d) ? d : NA; }

    static double cutoff(List<Double> absolute, boolean notebook) {
        if (absolute.isEmpty()) return Double.NaN;
        absolute.sort(Double::compare);
        int n = absolute.size();
        if (notebook) return absolute.get((int)Math.rint(0.99 * n) - 1);
        double index = 1 + 0.99 * (n - 1);
        int lower = (int)index;
        double f = index - lower;
        if (f == 0) return absolute.get(lower - 1);
        return (1 - f) * absolute.get(lower - 1) + f * absolute.get(lower);
    }

    private static String classify(int p, int m, double mp, double mm, double score, double threshold,
                                   boolean notebook) {
        if (!Double.isFinite(threshold)) return NA;
        if (Math.abs(score) <= threshold) return "selected";
        int maxOther = notebook ? 2 : 1;
        if (p >= 6 && m <= maxOther) return "P_specific";
        if (m >= 6 && p <= maxOther) return "M_specific";
        if (notebook && p >= 6 && m >= 6 && Math.signum(mp) * Math.signum(mm) == -1) return "PM_switch";
        return "PM_enriched";
    }

    static void run(Path file, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Map<Pair,Match> all = new TreeMap<>();
        int[] runs = new int[Arm.values().length];
        long rows = 0, missing = 0;
        try (var t = open(file,"arm","run","SFE_1","SFE_2","wES","nFDR2")) {
            for (var r : t) {
                String text = field(r,"arm");
                Arm arm;
                try { arm = Arm.valueOf(text); }
                catch (IllegalArgumentException e) { throw new IOException("Expected arm P, M, null_P or null_M, found " + text); }
                int run = positive(field(r,"run"),"run");
                if (run > RUNS) throw new IOException("Use run numbers 1 through 10 in each arm");
                int index = run - 1, bit = 1 << index;
                Pair pair = Pair.of(field(r,"SFE_1"),field(r,"SFE_2"));
                Series s = all.computeIfAbsent(pair,k -> new Match()).arm(arm);
                if ((s.present & bit) != 0)
                    throw new IOException("Duplicate unordered pair " + pair.a + ", " + pair.b + " in " + arm + " run " + run);
                double effect = parse(field(r,"wES"),"wES");
                double fdr = parse(field(r,"nFDR2"),"nFDR2");
                if (fdr < 0 || fdr > 1) throw new IOException("nFDR2 must be between 0 and 1 at row " + r.getRecordNumber());
                if (!Double.isFinite(effect) || !Double.isFinite(fdr)) missing++;
                s.add(index,effect,fdr);
                runs[arm.ordinal()] |= bit;
                rows++;
            }
        }
        for (Arm arm : Arm.values()) for (int i=0;i<RUNS;i++)
            if ((runs[arm.ordinal()] & (1 << i)) == 0)
                throw new IOException("Missing " + arm + " run " + (i+1) + ". Supply all ten runs per arm");

        List<Double> main = new ArrayList<>(), notebook = new ArrayList<>();
        int incompleteNull = 0, incompleteObserved = 0, candidates = 0;
        try (var t = output(dir,"background.tsv","SFE_1","SFE_2","observed_hit","complete_observed",
                "null_P_n","null_M_n","null_P_mean","null_M_mean","null_delta","main_included",
                "null_P_usable_hits","null_M_usable_hits","null_P_hit_mean","null_M_hit_mean",
                "null_distance","notebook_included")) {
            for (var entry : all.entrySet()) {
                Pair key = entry.getKey();
                Match x = entry.getValue();
                if (x.hit()) candidates++;
                if ((x.p.present | x.m.present) != 0 && !x.complete()) incompleteObserved++;
                if (x.hit() && !x.mainNull()) incompleteNull++;
                double p = x.np.mean(), m = x.nm.mean(), d = delta(m,p);
                double hp = x.np.hitMean(), hm = x.nm.hitMean(), distance = delta(hm,hp)*Math.sin(Math.PI/4);
                if (x.mainNull()) main.add(Math.abs(d));
                if (x.notebookNull()) notebook.add(Math.abs(distance));
                t.printRecord(key.a,key.b,x.hit(),x.complete(),Integer.bitCount(x.np.scored),Integer.bitCount(x.nm.scored),
                        value(p),value(m),value(d),x.mainNull(),x.np.usableHits(),x.nm.usableHits(),
                        value(hp),value(hm),value(distance),x.notebookNull());
            }
        }
        double threshold = cutoff(main,false), alternate = cutoff(notebook,true);
        try (var t = output(dir,"thresholds.tsv","analysis","statistic","n","cutoff","rule")) {
            t.printRecord("main","abs_delta",main.size(),value(threshold),"type7_0.99");
            t.printRecord("notebook_sensitivity","abs_distance",notebook.size(),value(alternate),"order_round_0.99n");
        }
        int incompleteHits = 0, boundary = 0, different = 0, switches = 0;
        try (var t = output(dir,"pairs.tsv","SFE_1","SFE_2","P_n","M_n","P_tested","M_tested",
                "P_hits","M_hits","P_mean","M_mean","delta","distance","complete_observed",
                "category","notebook_sensitivity","two_hit_boundary","different")) {
            for (var entry : all.entrySet()) {
                Match x = entry.getValue();
                if (!x.hit()) continue;
                Pair key = entry.getKey();
                int p = x.p.hits(), m = x.m.hits();
                double mp = x.p.mean(), mm = x.m.mean();
                double d = x.complete() ? delta(mm,mp) : Double.NaN;
                double distance = d * (1 / Math.sqrt(2));
                if (!x.complete()) incompleteHits++;
                String primary = x.complete() ? classify(p,m,mp,mm,d,threshold,false) : NA;
                String other = x.complete() ? classify(p,m,mp,mm,distance,alternate,true) : NA;
                boolean edge = x.complete() && ((p >= 6 && m == 2) || (m >= 6 && p == 2));
                boolean comparable = !primary.equals(NA) && !other.equals(NA);
                boolean changed = comparable && !primary.equals(other);
                if (edge) boundary++;
                if (changed) different++;
                if (other.equals("PM_switch")) switches++;
                t.printRecord(key.a,key.b,Integer.bitCount(x.p.scored),Integer.bitCount(x.m.scored),
                        Integer.bitCount(x.p.tested),Integer.bitCount(x.m.tested),p,m,value(mp),value(mm),
                        value(d),value(distance),x.complete(),primary,other,edge,comparable ? changed : NA);
            }
        }
        manifest.put("input_rows",rows);
        manifest.put("nFDR2_max",ALPHA);
        manifest.put("observed_hits",candidates);
        manifest.put("missing_rows",missing);
        manifest.put("incomplete_observed_pairs",incompleteObserved);
        manifest.put("unclassified_incomplete_hits",incompleteHits);
        manifest.put("missing_null_pairs",incompleteNull);
        manifest.put("main_background_n",main.size());
        manifest.put("notebook_background_n",notebook.size());
        manifest.put("two_hit_boundary",boundary);
        manifest.put("category_differences",different);
        manifest.put("notebook_switches",switches);
        if (candidates == 0) warnings.add("WARNING. No observed pair passed nFDR2 <= 0.25. Verify the unfiltered runs.");
        if (missing > 0 || incompleteObserved > 0 || incompleteNull > 0)
            warnings.add("WARNING. " + missing + " rows contain missing values, " + incompleteObserved
                    + " observed pairs are incomplete, " + incompleteHits + " hits cannot be classified and "
                    + incompleteNull + " hits lack full null scores. Check run coverage in background.tsv and pairs.tsv.");
        if (main.isEmpty()) warnings.add("WARNING. No eligible matched null pairs. Main categories are NA. Supply ten null scores per arm for observed hits.");
        if (notebook.isEmpty()) warnings.add("WARNING. No pair had usable significant scores in both null arms. Notebook categories are NA.");
        if (boundary > 0 || different > 0)
            warnings.add("WARNING. " + boundary + " hits meet the six-versus-exactly-two boundary. "
                    + different + " comparable classifications differ. Use category for the article and inspect notebook_sensitivity separately.");
    }
}
