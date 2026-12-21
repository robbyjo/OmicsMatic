/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.stat.regression.OLSMultipleLinearRegression;
import org.apache.commons.math3.distribution.TDistribution;
import static org.jlinalg.cli.PrsDcm.*;
import static org.jlinalg.cli.PrsDcmData.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Six joint categories in All of Us and case-only genotype effects in Amsterdam. */
final class PrsDcmContrasts {
    private PrsDcmContrasts() {}

    static void run(Map<String,String> opts, Path dir, Cohort d, TableWriter omitted,
                    List<String> warnings) throws IOException {
        boolean request = opts.containsKey("tertiles") || opts.containsKey("tertile-score")
                || opts.containsKey("carrier-adjustment");
        if (!d.aou()) {
            if (request) throw new IOException("Use tertile options only with --cohort aou");
            cases(dir,d,omitted,warnings);
            return;
        }
        if (!request) return;
        String basis = FollowupSupport.required(opts,"tertiles");
        String adjustment = FollowupSupport.required(opts,"carrier-adjustment");
        String score = FollowupSupport.required(opts,"tertile-score");
        if (!Set.of("pooled","within").contains(basis) || !Set.of("none","covariates").contains(adjustment)
                || !Set.of("gwas","mtag").contains(score))
            throw new IOException("Specify pooled or within, none or covariates, and gwas or mtag");
        int k = score.equals("gwas") ? 0 : 1;
        warnings.add("Tertile basis, adjustment and score are explicit analysis choices."
                + " Compare both noncarrier reference categories. Individuals with unknown carrier status are omitted.");
        try (var table = output(dir,"carrier.tsv","model","group","reference","carrier","tertile",
                "n","cases","controls","cut1","cut2","beta","se","p","or","low","high")) {
            int[] pooled = eligible(d, "ALL");
            for (String group : List.of("ALL","EUR")) {
                int[] index = group.equals("ALL") ? pooled : eligible(d, group);
                double[] v = d.scores()[k];
                double[] sorted = Arrays.stream(basis.equals("within") ? index : pooled)
                        .mapToDouble(i -> v[i]).sorted().toArray();
                if (sorted.length == 0) {
                    omit(omitted,warnings,d.models()[k],"carrier_"+group,0,new IOException("No eligible carrier rows"));
                    continue;
                }
                double lo = quantile(sorted, 1.0/3), hi = quantile(sorted, 2.0/3);
                for (int ref : new int[]{1,0}) {
                    int[] n = new int[6], cases = new int[6];
                    Odds[] estimates;
                    try {
                        estimates = contrast(d, v, index, lo, hi, ref, adjustment.equals("covariates"), n, cases);
                    } catch (IOException e) {
                        omit(omitted,warnings,d.models()[k],"carrier_"+group+"_T"+(ref+1),index.length,e);
                        continue;
                    }
                    for (int j=0; j<6; j++) {
                        var o = estimates[j];
                        table.printRecord(d.models()[k],group,ref+1,j/3,j%3+1,n[j],cases[j],n[j]-cases[j],lo,hi,
                                j==ref ? "0" : o.beta(), j==ref ? "NA" : o.se(), j==ref ? "NA" : o.p(),
                                j==ref ? "1" : o.or(), j==ref ? "NA" : o.low(), j==ref ? "NA" : o.high());
                    }
                }
            }
        }
    }

    private static int[] eligible(Cohort d, String group) {
        return Arrays.stream(members(d,group)).filter(i -> d.people()[i].carrier() >= 0).toArray();
    }

    private static double quantile(double[] v, double q) {
        double a = q*(v.length-1);
        int i = (int)a;
        return v[i] + (a-i)*(v[Math.min(v.length-1,i+1)]-v[i]);
    }

    private static Odds[] contrast(Cohort d, double[] v, int[] ids, double lo, double hi,
                                   int ref, boolean adjusted, int[] n, int[] cases) throws IOException {
        int width = adjusted ? width(true,true) : 1;
        double[][] x = new double[ids.length][width+5];
        double[] y = new double[ids.length];
        for (int i=0; i<ids.length; i++) {
            var p = d.people()[ids[i]];
            double z = v[ids[i]];
            int cell = 3*p.carrier() + (z<=lo ? 0 : z<=hi ? 1 : 2);
            n[cell]++;
            cases[cell] += p.outcome();
            y[i] = p.outcome();
            if (adjusted) adjust(p,x[i],true,true);
            else x[i][0] = 1;
            if (cell != ref) x[i][width+cell-(cell>ref ? 1 : 0)] = 1;
        }
        for (int i=0; i<6; i++) if (cases[i]==0 || cases[i]==n[i])
            throw new IOException("Each carrier-by-tertile group must include both outcomes");
        var fit = PrsDcmFit.fit(x,y);
        Odds[] odds = new Odds[6];
        for (int i=0; i<6; i++) if (i != ref) odds[i] = Odds.of(fit, width+i-(i>ref ? 1 : 0));
        return odds;
    }

    private static void cases(Path dir, Cohort d, TableWriter omitted, List<String> warnings) throws IOException {
        try (var table = output(dir,"case-only.tsv","model","group","n","positive","negative","beta","se","df","p")) {
            for (String group : List.of("ALL","EUR")) {
                int[] ids = Arrays.stream(eligible(d,group)).filter(i -> d.people()[i].outcome()==1).toArray();
                int n = ids.length, col = width(false,true);
                double[][] x = new double[n][col+1];
                double[] y = new double[n];
                int positive = 0;
                for (int i=0; i<n; i++) {
                    var p = d.people()[ids[i]];
                    adjust(p,x[i],false,true);
                    positive += p.carrier();
                    x[i][col] = p.carrier();
                    y[i] = d.scores()[1][ids[i]];
                }
                int df = n-col-1;
                double beta, se, p;
                try {
                    if (df <= 0 || positive == n || positive == 0)
                        throw new IllegalArgumentException("Need both carrier groups and residual degrees of freedom");
                    var fit = new OLSMultipleLinearRegression(1e-12);
                    fit.setNoIntercept(true);
                    fit.newSampleData(y,x);
                    beta = fit.estimateRegressionParameters()[col];
                    se = fit.estimateRegressionParametersStandardErrors()[col];
                    p = 2 * new TDistribution(df).cumulativeProbability(-Math.abs(beta/se));
                    if (!Double.isFinite(beta) || !(se>0) || !Double.isFinite(se) || !Double.isFinite(p))
                        throw new IllegalArgumentException("Invalid residual variance or carrier coefficient");
                } catch (IllegalArgumentException | ArithmeticException e) {
                    omit(omitted,warnings,d.models()[1],"cases_"+group,n,new IOException(e.getMessage(),e));
                    continue;
                }
                table.printRecord(d.models()[1],group,n,positive,n-positive,beta,se,df,p);
            }
        }
    }
}
