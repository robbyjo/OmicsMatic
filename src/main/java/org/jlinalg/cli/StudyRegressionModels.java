/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.distributional.*;
import org.apache.commons.math3.linear.ArrayRealVector;
import static org.jlinalg.cli.AnalysisFileSupport.number;
import static org.jlinalg.cli.StudyRegressionDesign.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class StudyRegressionModels {
    private StudyRegressionModels() {}
    private static final double Z95 = 1.959963984540054;

    static void coefficient(VariantScoreAnalysis.TableWriter out, String component, String term,
                                    double estimate, double se) throws IOException {
        if (!Double.isFinite(estimate) || !(se>0) || !Double.isFinite(se))
            throw new IOException("Unstable coefficient " + term + ". Check separation and rank");
        double z = estimate/se;
        out.printRecord(component,term,estimate,se,z,2*Normal.cumulative(Math.abs(z),0,1,false,false),
                estimate-Z95*se,estimate+Z95*se);
    }

    static void beta(Spec spec, Matrix m, Path dir, int limit, Map<String,Object> manifest,
                     Map<String,String> opts, List<String> warnings) throws Exception {
        String boundary = opts.getOrDefault("boundary","reject");
        if (!Set.of("reject","xbetax").contains(boundary)) throw new IOException("Use --boundary reject or xbetax");
        if (boundary.equals("reject") && !Collections.disjoint(opts.keySet(),List.of("rscript","library","timeout")))
            throw new IOException("External options require --boundary xbetax");
        boolean endpoints = false;
        int n = m.rows().size();
        double[] y = new double[n];
        double[][] precision = new double[n][1];
        for (int i = 0; i < n; i++) {
            Observation r = m.rows().get(i);
            y[i] = number(r.outcome(),spec.response()+" at row "+r.row());
            if (y[i]<0 || y[i]>1) throw new IOException("Response outside [0,1] at row "+r.row());
            endpoints |= y[i]==0 || y[i]==1;
            precision[i][0] = 1;
        }
        if (endpoints) {
            if (!boundary.equals("xbetax")) throw new IOException("Standard beta regression requires 0 < y < 1. "
                    + "If exact boundary values are intended, use --boundary xbetax with R betareg 3.2-6");
            StudyExtendedBeta.fit(spec,m,y,dir,opts,manifest,warnings);
            return;
        }
        var options = new BetaRegressionOptions(limit,1e-10,1000,BetaMeanLink.LOGIT,BetaPrecisionLink.IDENTITY);
        var fit = BetaRegression.fit(y,m.x(),precision,options,BackendPolicy.CPU);
        if (!fit.converged() || !Double.isFinite(fit.logLikelihood()))
            throw new IOException("Beta regression did not converge. " + fit.convergenceMessage()
                    + ". Check predictors and --maxiter");
        double[] b = fit.meanCoefficients(), se = fit.standardErrors();
        double[] mu = fit.fittedMeans(), phi = fit.fittedPrecisions();
        int min = -1, max = -1;
        try (var coefficients = output(dir,"coefficients.tsv","component","term","estimate","se","z","p","lower","upper");
             var values = output(dir,"estimates.tsv","row","id","observed","fitted","precision")) {
            for (int j = 0; j < b.length; j++) {
                Column c = m.columns().get(j);
                coefficient(coefficients,"mean",c.name(),b[j],se[j]);
                if (c.term().equals(spec.extremes())) {
                    if (min<0 || b[j]<b[min]) min = j;
                    if (max<0 || b[j]>b[max]) max = j;
                }
            }
            coefficient(coefficients,"precision","(phi)",fit.precisionCoefficients()[0],se[b.length]);
            for (int i = 0; i < n; i++) {
                Observation r = m.rows().get(i);
                values.printRecord(r.row(),r.id(),y[i],mu[i],phi[i]);
            }
        }
        if (min >= 0) {
            try (var table = output(dir,"extremes.tsv","position","term","estimate")) {
                table.printRecord("min",m.columns().get(min).name(),b[min]);
                table.printRecord("max",m.columns().get(max).name(),b[max]);
            }
        }
        manifest.put("model","beta ML with logit mean and constant identity-linked precision");
        summary(dir,n,fit.parameters(),fit.logLikelihood(),fit.iterations());
    }

    private static void summary(Path dir, int n, int parameters, double ll, int steps) throws IOException {
        try (var table = output(dir,"fit.tsv","rows","parameters","log_likelihood","aic","iterations")) {
            table.printRecord(n,parameters,ll,2*(parameters-ll),steps);
        }
    }

    static void multinomial(Spec spec, Matrix m, Map<String,String> opts, Path dir, int limit,
                            Map<String,Object> manifest, List<String> warnings) throws IOException {
        String score = FollowupSupport.required(opts,"score");
        if (!spec.terms().contains(score) || spec.factors().contains(score))
            throw new IOException("--score must name a continuous predictor in --terms");
        String baseline = FollowupSupport.required(opts,"baseline");
        var levels = new TreeSet<String>();
        for (var r : m.rows()) levels.add(r.outcome());
        if (levels.size()<2 || !levels.remove(baseline))
            throw new IOException("Supply an observed --baseline and at least two outcome categories");
        var categories = new ArrayList<>(List.of(baseline));
        categories.addAll(levels);
        var grid = new LinkedHashSet<Double>();
        for (String s : FollowupSupport.required(opts,"grid").split(",",-1)) {
            double value = number(s,"grid point");
            if (!grid.add(value == 0 ? 0.0 : value)) throw new IOException("Remove duplicate grid points");
        }
        manifest.put("model","nominal baseline-category logit");
        manifest.put("score",score);
        manifest.put("categories",categories);
        manifest.put("baseline",baseline);
        nominal(m,categories,score,grid,limit,dir,warnings);
        if (opts.containsKey("stratify")) {
            String by = opts.get("stratify");
            if (!spec.factors().contains(by)) throw new IOException("--stratify must name a factor in the pooled model");
            var groups = new TreeMap<String,List<Observation>>();
            for (var r : m.rows()) groups.computeIfAbsent(r.fields().get(by),key -> new ArrayList<>()).add(r);
            var sub = new Spec(spec.response(),spec.terms().stream().filter(s -> !s.equals(by)).toList(),
                    spec.factors().stream().filter(s -> !s.equals(by)).toList(),spec.references(),null,"custom");
            int index = 0;
            try (var table = output(dir,"strata.tsv","factor","level","directory","rows")) {
                for (var entry : groups.entrySet()) {
                    String name = "stratum-" + (++index);
                    Path dest = Files.createDirectory(dir.resolve(name));
                    table.printRecord(by,entry.getKey(),name,entry.getValue().size());
                    try {
                        var local = design(sub,entry.getValue(),dest);
                        nominal(local,categories,score,grid,limit,dest,warnings);
                    } catch (IOException ex) {
                        throw new IOException(by+"="+entry.getKey()+". "+ex.getMessage(),ex);
                    }
                }
            }
            manifest.put("stratify",by);
        }
    }

    private static void nominal(Matrix m, List<String> categories, String score, Set<Double> grid,
                                int limit, Path dir, List<String> warnings) throws IOException {
        int n = m.rows().size(), k = categories.size(), p = m.columns().size();
        int[] y = new int[n], counts = new int[k];
        int column = m.columns().indexOf(new Column(score,score,""));
        double lo = Double.POSITIVE_INFINITY, hi = Double.NEGATIVE_INFINITY;
        for (int i=0; i<n; i++) {
            y[i] = categories.indexOf(m.rows().get(i).outcome());
            counts[y[i]]++;
            lo = Math.min(lo,m.x()[i][column]);
            hi = Math.max(hi,m.x()[i][column]);
        }
        for (int count : counts) if (count==0) throw new IOException("All outcome categories must occur in each fit");
        if (Collections.min(grid)<lo || Collections.max(grid)>hi)
            warnings.add(dir.getFileName() + " extrapolates beyond the score range [" + lo + ", " + hi
                    + "]. Check the grid against this population.");
        var fit = StudyMultinom.fit(m.x(),y,k-1,limit);
        summary(dir,n,fit.beta().length,fit.ll(),fit.iterations());
        try (var out = output(dir,"coefficients.tsv","category","term","estimate","se","z","p","lower","upper");
             var predictions = output(dir,"estimates.tsv","row","id","observed","category","probability");
             var observed = output(dir,"observed.tsv","category","count","proportion");
             var marginal = output(dir,"marginal.tsv","score","category","probability","se","lower","upper")) {
            for (int a=0; a<k; a++) {
                observed.printRecord(categories.get(a),counts[a],counts[a]/(double)n);
                if (a==0) continue;
                for (int j=0; j<p; j++) {
                    int q = (a-1)*p+j;
                    coefficient(out,categories.get(a),m.columns().get(j).name(),fit.beta()[q],
                            Math.sqrt(fit.covariance().getEntry(q,q)));
                }
            }
            double[] prob = new double[k];
            for (int i=0; i<n; i++) {
                var r = m.rows().get(i);
                StudyMultinom.probabilities(fit.beta(),m.x()[i],prob,y[i]);
                for (int a=0; a<k; a++)
                    predictions.printRecord(r.row(),r.id(),r.outcome(),categories.get(a),prob[a]);
            }
            for (double value : grid) {
                double[] mean = new double[k];
                double[][] derivative = new double[k][fit.beta().length];
                // Replace only the score, then average both the probabilities and their gradients.
                for (double[] row : m.x()) {
                    double[] x = row.clone();
                    x[column] = value;
                    StudyMultinom.probabilities(fit.beta(),x,prob,0);
                    for (int a=0; a<k; a++) {
                        mean[a] += prob[a];
                        for (int b=1; b<k; b++) {
                            double factor = prob[a]*((a==b ? 1 : 0)-prob[b]);
                            for (int j=0; j<p; j++) derivative[a][(b-1)*p+j] += factor*x[j];
                        }
                    }
                }
                for (int a=0; a<k; a++) {
                    var g = new ArrayRealVector(derivative[a],false);
                    double mu = mean[a]/n;
                    double se = Math.sqrt(g.dotProduct(fit.covariance().operate(g)))/n;
                    if (!Double.isFinite(mu) || !Double.isFinite(se))
                        throw new IOException("Unstable prediction. Check score scale and model rank");
                    marginal.printRecord(value,categories.get(a),mu,se,Math.max(0,mu-Z95*se),Math.min(1,mu+Z95*se));
                }
            }
        }
    }
}
