/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Active-set least squares with a shared feature matrix and independent nonnegative fits. */
final class PracmaNnls {
    private PracmaNnls() {}
    record Fit(double[] coefficients, double[] residuals, double rss, double cosine, int iterations) {}

    private record Table(List<String> features, List<String> columns, RealMatrix values) {
        static Table read(Path path) throws IOException {
            try (var csv = open(path,"feature")) {
                var h = csv.getHeaderNames();
                if (h.size() < 2 || !"feature".equals(h.get(0)) || h.stream().anyMatch(String::isBlank))
                    throw new IOException("Start the table with feature followed by named numeric columns");
                var features = new LinkedHashSet<String>();
                var rows = new ArrayList<double[]>();
                for (var row : csv) {
                    String id = field(row,"feature");
                    if (!features.add(id)) throw new IOException("Repeated feature " + id);
                    double[] values = new double[h.size()-1];
                    for (int j=0; j<values.length; j++)
                        values[j] = number(field(row,h.get(j+1)),h.get(j+1));
                    rows.add(values);
                }
                if (rows.isEmpty()) throw new IOException("No feature rows in " + path);
                return new Table(List.copyOf(features),List.copyOf(h.subList(1,h.size())),
                        new Array2DRowRealMatrix(rows.toArray(double[][]::new),false));
            }
        }
    }

    private static double[] solve(RealMatrix a, RealVector d, BitSet passive) throws IOException {
        int[] columns = passive.stream().toArray();
        double[] x = new double[a.getColumnDimension()];
        if (columns.length == 0) return x;
        if (columns.length > a.getRowDimension()) throw new IOException("Underdetermined active columns");
        RealMatrix sub = new Array2DRowRealMatrix(a.getRowDimension(),columns.length);
        for (int j=0; j<columns.length; ++j) sub.setColumnVector(j,a.getColumnVector(columns[j]));
        var qr = new QRDecomposition(sub);
        var r = qr.getR();
        for (int j=0; j<columns.length; j++)
            if (Math.abs(r.getEntry(j,j)) <= 1e-7 * sub.getColumnVector(j).getNorm())
                throw new IOException("Rank-deficient active basis. Check duplicate or collinear columns");
        RealVector beta = qr.getSolver().solve(d);
        for (int j=0; j<columns.length; ++j) x[columns[j]] = beta.getEntry(j);
        return x;
    }

    static Fit fit(RealMatrix a, RealVector d, double tolerance) throws IOException {
        int n = a.getColumnDimension(), steps = 0, corrections = 0;
        BitSet passive = new BitSet(n);
        double[] x = new double[n];
        RealVector residual = d;
        while (true) {
            RealVector dual = a.preMultiply(residual);
            int next = -1;
            double best = tolerance;
            for (int j=0; j<n; ++j) {
                double value = dual.getEntry(j);
                if (!Double.isFinite(value)) throw new IOException("Nonfinite gradient. Check matrix scale");
                if (!passive.get(j) && value > best) {
                    next = j;
                    best = value;
                }
            }
            if (next < 0) break;
            passive.set(next);
            ++steps;
            // Move only to the first boundary crossing. Refit the reduced free set there.
            while (true) {
                double[] z = solve(a,d,passive);
                double alpha = Double.POSITIVE_INFINITY;
                for (int j=passive.nextSetBit(0); j>=0; j=passive.nextSetBit(j+1)) {
                    if (!Double.isFinite(z[j])) throw new IOException("Nonfinite fit. Check column scaling");
                    if (z[j] <= 0) {
                        if (x[j] == z[j]) throw new IOException("Degenerate NNLS step. Check column scaling");
                        alpha = Math.min(alpha,x[j]/(x[j]-z[j]));
                    }
                }
                if (alpha == Double.POSITIVE_INFINITY) {
                    x = z;
                    break;
                }
                if (++corrections > 3*n) throw new IOException("NNLS iteration limit exceeded. Check conditioning");
                for (int j=0; j<n; ++j) {
                    x[j] += alpha*(z[j]-x[j]);
                    if (Math.abs(x[j]) < tolerance) {
                        x[j] = 0;
                        passive.clear(j);
                    }
                }
            }
            residual = d.subtract(a.operate(new ArrayRealVector(x,false)));
        }
        var fitted = new ArrayRealVector(a.operate(x),false);
        double rss = residual.dotProduct(residual);
        if (!Double.isFinite(rss) || !Double.isFinite(fitted.getNorm()) || !Double.isFinite(d.getNorm()))
            throw new IOException("Nonfinite fit statistics. Check scaling");
        double cosine = fitted.getNorm() == 0 || d.getNorm() == 0 ? Double.NaN : fitted.cosine(d);
        return new Fit(x,residual.toArray(),rss,cosine,steps);
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        var left = input(opts,"basis");
        var right = input(opts,"observations");
        Table basis = Table.read(left.path()), samples = Table.read(right.path());
        left.check();
        right.check();
        if (!basis.features.equals(samples.features))
            throw new IOException("Require identical features in the same order in both inputs");
        RealMatrix a = basis.values;
        double tol = 10*Math.ulp(1.0)*new SingularValueDecomposition(a).getNorm()
                *(Math.max(a.getRowDimension(),a.getColumnDimension())+1);
        if (!Double.isFinite(tol)) throw new IOException("Rescale the basis before fitting");
        int review = 0;
        try (var coefficients = VariantScoreAnalysis.output(dir,"coefficients.tsv",
                     "sample","component","coefficient","fraction");
                var stats = VariantScoreAnalysis.output(dir,"fit.tsv",
                     "sample","residual_sum_squares","cosine","review","iterations");
                var residuals = VariantScoreAnalysis.output(dir,"residuals.tsv",
                     "sample","feature","observed","fitted","residual")) {
            for (int i=0; i<samples.columns.size(); i++) {
                String name = samples.columns.get(i);
                var d = samples.values.getColumnVector(i);
                Fit fit = fit(a,d,tol);
                double total = Arrays.stream(fit.coefficients).sum();
                for (int j=0; j<fit.coefficients.length; ++j)
                    coefficients.printRecord(name,basis.columns.get(j),fit.coefficients[j],
                            total==0 ? "NA" : fit.coefficients[j]/total);
                RealVector predicted = a.operate(new ArrayRealVector(fit.coefficients,false));
                for (int j=0; j<samples.features.size(); j++)
                    residuals.printRecord(name,samples.features.get(j),d.getEntry(j),predicted.getEntry(j),fit.residuals[j]);
                boolean undefined = Double.isNaN(fit.cosine);
                boolean flagged = undefined || fit.cosine < 0.9;
                if (flagged) ++review;
                stats.printRecord(name,fit.rss,undefined ? "NA" : fit.cosine,flagged,fit.iterations);
            }
        }
        if (review > 0) warnings.add(review+" fits have undefined cosine or cosine below 0.90. Review fit.tsv "
                + "and the supplied basis before deciding on a refit. No automatic signature selection was performed.");
        manifest.put("basis_sha256",left.sha256());
        manifest.put("observations_sha256",right.sha256());
        manifest.put("tolerance",tol);
        manifest.put("samples",samples.columns.size());
    }
}
