/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.IntStream;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.QRDecomposition;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P144 downstream analyses of normalized expression in cells passing QC. */
final class MgatkAssociations {
    private MgatkAssociations() {}

    private record Correlation(int n, double rho, double z, String status) {}
    private record Gene(String name, Correlation result) {}
    private record Fit(double beta, double se, double p, String status) {}

    static void run(Path expression, Map<String,double[]> doses, Path directory,
                    List<String> warnings) throws IOException {
        run(expression,doses,directory,warnings,false);
    }

    static void run(Path expression, Map<String,double[]> doses, Path directory,
                    List<String> warnings, boolean scriptProfile) throws IOException {
        int width = checkDoses(doses);
        double floor = scriptProfile ? 0.05 : -1;
        if (scriptProfile) warnings.add("Rank tests require h1227 > 0.05. Review the selected script profile before comparing the article Methods.");
        List<Gene> results = new ArrayList<>();
        Set<String> genes = new HashSet<>();
        Map<String,Integer> issues = new TreeMap<>();
        try (var reader = FollowupSupport.textReader(expression);
             var thresholds = output(directory, "thresholds.tsv", "gene", "threshold",
                     "lower_n", "lower_rho", "lower_z", "lower_status",
                     "upper_n", "upper_rho", "upper_z", "upper_status", "abs_delta_z");
             var adjusted = width == 4 ? output(directory, "adjusted.tsv",
                     "gene", "n", "beta", "se", "p", "status") : null) {
            String header = reader.readLine();
            String[] names = header == null ? new String[0] : header.split("\t", -1);
            if (names.length < 2 || !names[0].equals("gene"))
                throw new IOException("Start the normalized expression TSV with gene followed by cell barcodes.");
            Set<String> seen = new HashSet<>();
            int[] index = new int[names.length];
            double[][] cells = new double[doses.size()][];
            int matched = 0;
            for (int i=1; i<names.length; i++) {
                if (!identifier(names[i]) || !seen.add(names[i]))
                    throw new IOException("Supply unique nonempty expression barcodes.");
                index[i] = -1;
                if (doses.containsKey(names[i])) {
                    index[i] = matched;
                    cells[matched++] = doses.get(names[i]);
                }
            }
            if (matched != doses.size())
                throw new IOException("Include all QC-passing cells in the normalized expression header.");
            if (seen.size() > matched)
                warnings.add("Excluded " + (seen.size()-matched) + " expression columns outside the QC-passing set. Check barcode matching.");
            var ranks = new Ranks(cells);
            Model model = width == 4 ? new Model(cells) : null;
            if (model != null && model.rows.length < matched)
                warnings.add("Excluded " + (matched-model.rows.length) + " cells with missing covariates from adjusted.tsv only. Check covariate coverage.");
            double[] y = new double[matched];
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                int row = results.size()+2;
                if (fields.length != names.length || !identifier(fields[0]) || !genes.add(fields[0]))
                    throw new IOException("Check column count and unique nonempty gene identifiers at expression line " + row);
                for (int i=1; i<fields.length; i++) {
                    double value = value(fields[i], row, i+1);
                    if (index[i] >= 0) y[index[i]] = value;
                }
                ranks.expression(y);
                var all = ranks.correlate(floor, 2, 51);
                results.add(new Gene(fields[0], all));
                note(issues, "association", all.status());
                for (int j=1; j<=9; j++) {
                    double cut = scriptProfile ? j*0.1 : j/10.0;
                    var lo = ranks.correlate(floor, cut, 100);
                    var hi = ranks.correlate(scriptProfile ? Math.nextDown(cut) : cut, 2, 100);
                    note(issues, "threshold side", lo.status());
                    note(issues, "threshold side", hi.status());
                    thresholds.printRecord(fields[0], cut, lo.n(), field(lo.rho()), field(lo.z()), lo.status(),
                            hi.n(), field(hi.rho()), field(hi.z()), hi.status(), field(Math.abs(hi.z()-lo.z())));
                }
                if (model != null) {
                    Fit fit = model.fit(y);
                    note(issues, "adjusted", fit.status());
                    adjusted.printRecord(fields[0], model.rows.length, field(fit.beta()), field(fit.se()),
                            field(fit.p()), fit.status());
                }
            }
        }
        if (results.isEmpty()) throw new IOException("Supply at least one gene in the expression matrix.");
        // Descending Fisher z, including infinite limits. Undefined results follow valid results.
        results.sort(Comparator.comparingDouble((Gene g) -> -g.result().z()).thenComparing(Gene::name));
        try (var associations = output(directory, "associations.tsv", "gene", "n", "rho", "z", "status")) {
            for (Gene gene : results) {
                var r = gene.result();
                associations.printRecord(gene.name(), r.n(), field(r.rho()), field(r.z()), r.status());
            }
        }
        if (!issues.isEmpty()) warnings.add("Review expression rows by status " + issues
                + ". Check nonzero sample sizes, variation and model fit. Perfect correlations have infinite Fisher z. "
                + "NA indicates an unavailable statistic.");
    }

    private static int checkDoses(Map<String,double[]> doses) throws IOException {
        if (doses.isEmpty()) throw new IOException("No QC-passing cells for expression analysis. Check input coverage.");
        int width = 0;
        for (double[] d : doses.values()) {
            if (d == null || d.length != 1 && d.length != 4 || width != 0 && d.length != width)
                throw new IOException("Use a consistent focal-only or four-site model.");
            width = d.length;
            for (int j=0; j<width; j++) {
                if (j>0 && Double.isNaN(d[j])) continue;
                if (!(d[j] >= 0 && d[j] <= 1)) throw new IOException("Supply heteroplasmy fractions between zero and one.");
            }
        }
        return width;
    }

    private static boolean identifier(String text) {
        return !text.isBlank() && text.equals(text.strip()) && text.indexOf('\ufffd') < 0
                && text.chars().noneMatch(Character::isISOControl);
    }

    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private static double value(String s, int row, int column) throws IOException {
        if (s.equals("0")) return 0;
        if (NUMBER.matcher(s).matches()) {
            double v = Double.parseDouble(s);
            if (v > 0 && Double.isFinite(v)) return v;
            if (v == 0) {
                // Do not silently turn an underflowing nonzero value into a dropout.
                for (int i=0; i<s.length() && s.charAt(i)!='e' && s.charAt(i)!='E'; i++)
                    if (s.charAt(i)>='1' && s.charAt(i)<='9')
                        throw new IOException("Expression underflow at line " + row + ", column " + column);
                return 0;
            }
        }
        throw new IOException("Expected finite nonnegative normalized expression at line " + row + ", column " + column);
    }

    private static void note(Map<String,Integer> issues, String type, String status) {
        if (!status.equals("OK")) issues.merge(type + " " + status, 1, Integer::sum);
    }

    private static String field(double x) {
        if (Double.isNaN(x)) return "NA";
        if (Double.isInfinite(x)) return x>0 ? "Inf" : "-Inf";
        return Double.toString(x);
    }

    /** Sort once per gene and recompute midranks inside each strict subset. */
    private static final class Ranks {
        final double[] x, rx, ry;
        final int[] doseOrder, subset;
        double[] y;
        int[] expressionOrder;

        Ranks(double[][] cells) {
            x = Arrays.stream(cells).mapToDouble(c -> c[0]).toArray();
            rx = new double[x.length];
            ry = new double[x.length];
            subset = new int[x.length];
            doseOrder = order(x, false);
        }

        void expression(double[] values) {
            y = values;
            expressionOrder = order(values, true);
        }

        private static int[] order(double[] values, boolean positive) {
            return IntStream.range(0, values.length).filter(i -> !positive || values[i]>0)
                    .boxed().sorted(Comparator.comparingDouble(i -> values[i])).mapToInt(i -> i).toArray();
        }

        private void rank(int n, double[] values, double[] ranks) {
            for (int start=0, end; start<n; start=end) {
                end = start+1;
                while (end<n && values[subset[start]] == values[subset[end]]) end++;
                // Zero-based midrank minus (n-1)/2.
                double rank = 0.5*(start + (double)end - n);
                for (int i=start; i<end; i++) ranks[subset[i]] = rank;
            }
        }

        Correlation correlate(double low, double high, int minimum) {
            int n = 0;
            for (int i : expressionOrder) if (x[i]>low && x[i]<high) subset[n++] = i;
            if (n<minimum) return new Correlation(n, Double.NaN, Double.NaN, "LOW_N");
            rank(n, y, ry);
            int k = 0;
            for (int i : doseOrder) if (x[i]>low && x[i]<high && y[i]>0) subset[k++] = i;
            rank(n, x, rx);
            double xx=0, yy=0, xy=0;
            for (int j=0; j<n; j++) {
                int i = subset[j];
                xx += rx[i]*rx[i];
                yy += ry[i]*ry[i];
                xy += rx[i]*ry[i];
            }
            if (xx == 0 || yy == 0) return new Correlation(n, Double.NaN, Double.NaN, "CONSTANT");
            double rho = xy/Math.sqrt(xx*yy);
            if (Math.abs(rho)>=1)
                return new Correlation(n, Math.copySign(1, rho), Math.copySign(Double.POSITIVE_INFINITY, rho), "PERFECT");
            return new Correlation(n, rho, (Math.log1p(rho)-Math.log1p(-rho))/2, "OK");
        }
    }

    /** One complete-case QR for the shared design. Keep zeros in each response. */
    private static final class Model {
        final int[] rows;
        final double[][] x;
        final QRDecomposition qr;
        final double scale;

        Model(double[][] cells) {
            rows = IntStream.range(0, cells.length)
                    .filter(i -> Arrays.stream(cells[i]).allMatch(Double::isFinite)).toArray();
            x = new double[rows.length][5];
            for (int i=0; i<rows.length; i++) {
                x[i][0] = 1;
                System.arraycopy(cells[rows[i]], 0, x[i], 1, 4);
            }
            qr = rows.length > 5 ? new QRDecomposition(new Array2DRowRealMatrix(x, false)) : null;
            scale = qr == null ? Double.NaN : unscaledSe();
        }

        private double unscaledSe() {
            var r = qr.getR();
            double[] row = new double[5];
            // Reject a dependent column at lm's relative tolerance. Never silently change predictors.
            for (int j=0; j<5; j++) {
                double norm2 = 0;
                for (double[] sample : x) norm2 += sample[j]*sample[j];
                if (Math.abs(r.getEntry(j,j)) <= 1e-7*Math.sqrt(norm2)) return Double.NaN;
            }
            // Solve row * R = (0,1,0,0,0) for the focal coefficient's standard error factor.
            row[1] = 1/r.getEntry(1,1);
            for (int j=2; j<5; j++) {
                for (int k=1; k<j; k++) row[j] -= row[k]*r.getEntry(k,j);
                row[j] /= r.getEntry(j,j);
            }
            return Math.sqrt(Arrays.stream(row).map(v -> v*v).sum());
        }

        Fit fit(double[] y) {
            if (qr == null) return missing("INSUFFICIENT_DF");
            if (!Double.isFinite(scale)) return missing("RANK_DEFICIENT");
            double[] target = new double[rows.length];
            boolean constant = true;
            for (int i=0; i<rows.length; i++) {
                target[i] = y[rows[i]];
                if (target[i] != target[0]) constant = false;
            }
            if (constant) return missing("CONSTANT");
            double[] beta = qr.getSolver().solve(new ArrayRealVector(target, false)).toArray();
            double rss = 0, norm2 = 0;
            for (int i=0; i<rows.length; i++) {
                double d = target[i];
                for (int j=0; j<5; j++) d -= x[i][j]*beta[j];
                rss += d*d;
                norm2 += target[i]*target[i];
            }
            if (!Double.isFinite(rss) || !Double.isFinite(norm2) || norm2 == 0) return missing("NUMERIC");
            if (rss <= 1e-30*norm2) return new Fit(beta[1], Double.NaN, Double.NaN, "EXACT_FIT");
            int df = rows.length-5;
            double se = scale*Math.sqrt(rss/df);
            if (!(se>0 && Double.isFinite(se))) return missing("NUMERIC");
            double p = 2*jdistlib.T.cumulative(Math.abs(beta[1]/se), df, false, false);
            if (!(p>0 && p<=1)) return new Fit(beta[1], se, Double.NaN, p==0 ? "P_UNDERFLOW" : "NUMERIC");
            return new Fit(beta[1], se, p, "OK");
        }

        private static Fit missing(String status) {
            return new Fit(Double.NaN, Double.NaN, Double.NaN, status);
        }
    }
}
