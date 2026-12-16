/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.special.Gamma;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Log-linked NB2 regression for two gland categories and measured area. */
final class StudyRegionCounts {
    private StudyRegionCounts() {}

    private static final double EPS = 1e-8;
    private static final int LIMIT = 25;
    private record Row(double count, String group, double logArea, double adjustment) {}
    private record Fit(double[] mu, double[] beta, double[] se) {}

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest)
            throws IOException {
        String reference = opts.get("reference"), adjust = opts.get("adjust");
        if (reference == null || reference.isBlank())
            throw new IOException("Choose the baseline group with --reference");
        if (adjust != null && Set.of("group","area","count").contains(adjust))
            throw new IOException("Supply a separate numeric covariate for --adjust");
        var groups = new LinkedHashSet<String>();
        var positive = new HashSet<String>();
        var rows = new ArrayList<Row>();
        try (var table = open(path,"count","group","area")) {
            if (adjust != null && !table.getHeaderNames().contains(adjust))
                throw new IOException("Missing numeric adjustment column " + adjust);
            for (var r : table) {
                double y = number(field(r,"count"),"count");
                String group = field(r,"group");
                double area = number(field(r,"area"),"area");
                if (y < 0 || y != Math.rint(y) || y > Integer.MAX_VALUE || area <= 0)
                    throw new IOException("Use nonnegative integer counts and positive region areas");
                groups.add(group);
                if (y > 0) positive.add(group);
                rows.add(new Row(y,group,Math.log(area),adjust == null ? 0 : number(field(r,adjust),adjust)));
            }
        }
        if (groups.size() != 2 || !groups.remove(reference) || positive.size() != 2)
            throw new IOException("Require two groups including --reference and some positive counts in each");
        String contrast = groups.iterator().next();
        var terms = new ArrayList<>(List.of("(Intercept)","group"+contrast,"log(area)"));
        if (adjust != null) {
            if (terms.contains(adjust)) throw new IOException("Choose an unambiguous adjustment name");
            terms.add(adjust);
        }
        int p = terms.size(), n = rows.size();
        if (n <= p) throw new IOException("Supply more observations than coefficients");
        double[][] x = new double[n][p];
        double[] y = new double[n], initial = new double[n];
        for (int i=0; i<n; i++) {
            Row r = rows.get(i);
            x[i][0] = 1;
            x[i][1] = r.group.equals(reference) ? 0 : 1;
            x[i][2] = r.logArea;
            if (p == 4) x[i][3] = r.adjustment;
            y[i] = r.count;
            initial[i] = y[i] + 0.1;
        }
        manifest.put("reference",reference);
        manifest.put("contrast",contrast);
        manifest.put("rows",n);
        manifest.put("terms",terms);
        Fit fit = irls(x,y,initial,Double.POSITIVE_INFINITY);
        double size = theta(y,fit.mu);
        double ll = logLikelihood(y,fit.mu,size);
        for (int k=1; k<=LIMIT; k++) {
            double[] prev = fit.mu;
            fit = irls(x,y,prev,size);
            // MASS alternates the two fits, estimating theta from the preceding means.
            double old = size, before = ll;
            size = theta(y,prev);
            ll = logLikelihood(y,fit.mu,size);
            if (Math.abs(before-ll)/Math.sqrt(2.0*(n-p)) + Math.abs(size-old) <= EPS) {
                manifest.put("alternations",k);
                try (var out = VariantScoreAnalysis.output(dir,"results.tsv","term","beta","se","z","p",
                        "theta","loglik","n","reference","contrast")) {
                    for (int j=0; j<p; j++) {
                        double z = fit.beta[j]/fit.se[j];
                        if (!Double.isFinite(z) || !(fit.se[j]>0) || !Double.isFinite(fit.se[j]))
                            throw new IOException("Unstable fit. Check covariate scale and sparse groups");
                        out.printRecord(terms.get(j),fit.beta[j],fit.se[j],z,
                                2*Normal.cumulative(-Math.abs(z),0,1,true,false),size,ll,n,reference,contrast);
                    }
                }
                return;
            }
        }
        throw new IOException("Alternation limit reached. Check for extreme counts or near-Poisson dispersion");
    }

    private static Fit irls(double[][] x, double[] y, double[] mu, double size) throws IOException {
        int n = y.length, p = x[0].length;
        double previous = deviance(y,mu,size);
        for (int k=0; k<LIMIT; k++) {
            double[][] weighted = new double[n][p];
            double[] z = new double[n];
            for (int i=0; i<n; i++) {
                double w = Math.sqrt(mu[i]/(1+mu[i]/size));
                z[i] = w*(Math.log(mu[i])+(y[i]-mu[i])/mu[i]);
                for (int j=0; j<p; j++) weighted[i][j] = w*x[i][j];
            }
            var qr = new QRDecomposition(new Array2DRowRealMatrix(weighted,false),1e-11);
            var solver = qr.getSolver();
            if (!solver.isNonSingular())
                throw new IOException("Rank deficient design. Check group, log area and adjustment columns");
            double[] beta = solver.solve(new ArrayRealVector(z,false)).toArray();
            mu = new double[n];
            for (int i=0; i<n; i++) {
                double eta = 0;
                for (int j=0; j<p; j++) eta += beta[j]*x[i][j];
                mu[i] = Math.max(Math.exp(eta),Math.ulp(1.0));
            }
            double dev = deviance(y,mu,size);
            if (!Double.isFinite(dev)) throw new IOException("Fit overflow. Check input scale and counts");
            if (Math.abs(dev-previous) / (0.1+Math.abs(dev)) < EPS) {
                RealMatrix r = qr.getR().getSubMatrix(0,p-1,0,p-1);
                RealMatrix inv = new QRDecomposition(r,1e-11).getSolver().getInverse();
                double[] se = new double[p];
                for (int j=0; j<p; j++) se[j] = inv.getRowVector(j).getNorm();
                return new Fit(mu,beta,se);
            }
            previous = dev;
        }
        throw new IOException("Regression did not converge. Check counts and predictors");
    }

    private static double deviance(double[] y, double[] mu, double size) {
        double sum = 0;
        for (int i=0; i<y.length; i++) {
            if (y[i] > 0) sum += y[i]*Math.log(y[i]/mu[i]);
            sum -= Double.isInfinite(size) ? y[i]-mu[i]
                    : (size+y[i])*Math.log((size+y[i])/(size+mu[i]));
        }
        return 2*sum;
    }

    private static double logLikelihood(double[] y, double[] mu, double size) {
        double sum = 0;
        for (int i=0; i<y.length; i++)
            sum += Gamma.logGamma(size+y[i])-Gamma.logGamma(size)-Gamma.logGamma(y[i]+1)
                    + size*Math.log(size)+y[i]*Math.log(mu[i])-(size+y[i])*Math.log(size+mu[i]);
        return sum;
    }

    private static double theta(double[] y, double[] mu) throws IOException {
        double sum = 0;
        int max = 0;
        for (int i=0; i<y.length; i++) {
            double v = y[i]/mu[i]-1;
            sum += v*v;
            max = Math.max(max,(int)y[i]);
        }
        double t = y.length/sum;
        // For integer counts the digamma and trigamma differences are finite sums.
        int cap = Math.min(max,4096);
        double[] first = new double[cap+1], second = new double[cap+1];
        for (int k=1; k<LIMIT; k++) {
            t = Math.abs(t);
            if (!(t>0) || !Double.isFinite(t)) break;
            for (int j=1; j<=cap; j++) {
                double h = 1/(t+(j-1));
                first[j] = first[j-1]+h;
                second[j] = second[j-1]+h*h;
            }
            double score = 0, info = 0;
            for (int i=0; i<y.length; i++) {
                int count = (int)y[i];
                double d = count<=cap ? first[count] : Gamma.digamma(t+count)-Gamma.digamma(t);
                double a = count<=cap ? second[count] : Gamma.trigamma(t)-Gamma.trigamma(t+count);
                double total = t+mu[i];
                score += d-Math.log1p(mu[i]/t)+(mu[i]-count)/total;
                info += a-1/t+2/total-(t+count)/(total*total);
            }
            double step = score/info;
            t += step;
            if (Math.abs(step) <= 1.0/8192 && t>0 && info>0 && Double.isFinite(t)) return t;
        }
        throw new IOException("No stable positive dispersion estimate. Check overdispersion and zero counts");
    }
}
