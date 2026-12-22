/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** One common complete-case set for ranks, summaries and every pair in a panel. */
final class PrsPanel {
    static final String RANKS = "panel metric trait model estimate rank leader status reason";
    static final String MODELS = "panel metric model n skipped mean median mean_rank first tied_first auc_gt_055";
    static final String PAIRS = "panel metric baseline alternative n skipped wins losses ties mean_base mean_alt "
            + "mean_delta median_delta ratio_n mean_ratio ratio_of_means sd_delta t df p lower upper status reason";
    private final String panel, metric;
    private final List<String> names;
    private final Map<String,Double[]> rows = new LinkedHashMap<>();
    private final List<Double[]> complete = new ArrayList<>();

    PrsPanel(String panel,String metric,List<String> names) {
        this.panel = panel;
        this.metric = metric;
        this.names = names;
    }

    void put(String trait, int col, double value) throws IOException {
        Double[] row = rows.computeIfAbsent(trait,t -> new Double[names.size()]);
        if (row[col] != null) throw new IOException("Duplicate " + panel + " " + metric + " " + trait + " " + names.get(col));
        row[col] = value;
    }

    int count() { return complete.size(); }
    int skipped() { return rows.size()-count(); }

    void write(TableWriter ranks,TableWriter models,TableWriter pairs,List<String> warnings) throws IOException {
        int m = names.size();
        int[] first = new int[m], tied = new int[m];
        double[] rankSum = new double[m];
        for (var entry : rows.entrySet()) {
            Double[] scores = entry.getValue();
            boolean ok = true;
            for (Double x : scores) if (x == null || x.isNaN()) ok = false;
            if (ok) complete.add(scores);
            for (int i=0; i<m; i++) {
                Double x = scores[i];
                if (!ok) {
                    String why = x == null ? "MISSING_MODEL" : x.isNaN() ? "MISSING_ESTIMATE" : "INCOMPLETE_TRAIT";
                    ranks.printRecord(panel,metric,entry.getKey(),names.get(i),x == null || x.isNaN() ? "NA" : x,
                            "NA","NA","SKIP",why);
                    continue;
                }
                int higher = 0, equal = 0;
                for (double score : scores) {
                    if (score > x) higher++;
                    if (score == x) equal++;
                }
                double rank = higher + (equal+1)/2.;
                rankSum[i] += rank;
                if (higher == 0) {
                    if (equal == 1) first[i]++;
                    else tied[i]++;
                }
                ranks.printRecord(panel,metric,entry.getKey(),names.get(i),x,rank,higher == 0,"OK","OK");
            }
        }
        int n = count();
        double[] means = new double[m];
        for (int i=0; i<m; i++) {
            double[] col = new double[n];
            int above = 0;
            for (int j=0; j<n; j++) {
                col[j] = complete.get(j)[i];
                if (col[j] > .55) above++;
            }
            means[i] = Arrays.stream(col).average().orElse(0);
            models.printRecord(panel,metric,names.get(i),n,skipped(),n == 0 ? "NA" : means[i],
                    median(col),n == 0 ? "NA" : rankSum[i]/n,first[i],tied[i],metric.equals("auc") ? above : "NA");
        }
        int unavailable = 0;
        for (int i=0; i<m; i++) for (int j=i+1; j<m; j++)
            if (!contrast(pairs,means,i,j)) unavailable++;
        if (unavailable>0) warnings.add("SKIPPED " + unavailable + " paired tests in " + panel + " " + metric
                + ". Check the complete trait count and variability of differences in pairs.tsv.");
        if (complete.stream().anyMatch(r -> Arrays.asList(r).contains(0.0)))
            warnings.add("Zero estimates in " + panel + " " + metric
                    + ". Zero baselines are omitted only from individual ratios. Check ratio_n.");
    }

    private static Object median(double[] values) {
        int n = values.length;
        if (n == 0) return "NA";
        Arrays.sort(values);
        return (values[(n-1)/2]+values[n/2])/2;
    }

    private static Object finite(double d) throws IOException {
        if (!Double.isFinite(d)) throw new IOException("Numerical overflow in score comparison. Check the estimates.");
        return d;
    }

    private boolean contrast(TableWriter out, double[] means, int i, int j) throws IOException {
        int n = count(), wins = 0, losses = 0, nr = 0;
        double[] delta = new double[n];
        double ratio = 0;
        for (int r=0; r<n; r++) {
            double a = complete.get(r)[i], b = complete.get(r)[j];
            delta[r] = b-a;
            if (b>a) wins++;
            if (a>b) losses++;
            if (a>0) ratio += (b/a-ratio)/++nr;
        }
        double diff = Arrays.stream(delta).average().orElse(0);
        Object sd = "NA", t = "NA", p = "NA", lo = "NA", hi = "NA", df = "NA";
        String reason = "TOO_FEW_TRAITS";
        if (n>=2) {
            double norm = 0;
            for (double d : delta) norm = Math.hypot(norm,d-diff);
            double s = norm/Math.sqrt(n-1);
            sd = s;
            double se = s/Math.sqrt(n);
            reason = "CONSTANT_DIFFERENCE";
            if (se > 10*Math.ulp(1.)*Math.abs(diff)) {
                df = n-1;
                double stat = diff/se;
                t = finite(stat);
                p = finite(Math.min(1,2*jdistlib.T.cumulative(-Math.abs(stat),n-1,true,false)));
                double margin = jdistlib.T.quantile(.975,n-1,true,false)*se;
                lo = finite(diff-margin);
                hi = finite(diff+margin);
                reason = "OK";
            }
        }
        boolean ok = reason.equals("OK");
        out.printRecord(panel,metric,names.get(i),names.get(j),n,skipped(),wins,losses,n-wins-losses,
                n==0 ? "NA" : means[i],n==0 ? "NA" : means[j],n==0 ? "NA" : diff,median(delta),nr,
                nr==0 ? "NA" : finite(ratio),means[i]==0 ? "NA" : finite(means[j]/means[i]),
                sd,t,df,p,lo,hi,ok ? "OK" : "SKIP",reason);
        return ok;
    }
}
