/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.FollowupSupport.row;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.netlib.lapack.Dgeev;
import org.netlib.util.intW;

/** Principal coordinates of a distance matrix with the ape 5.6-2 / 5.8 ordination conventions. */
final class ApePcoa {
    private static final double EPS = Math.sqrt(Math.ulp(1.0));
    private static final String[] EUCLIDEAN = {"Eigenvalues","Relative_eig","Broken_stick","Cumul_eig","Cumul_br_stick"};
    private static final String[] ORIGINAL = {"Eigenvalues","Relative_eig","Rel_corr_eig","Broken_stick","Cum_corr_eig","Cumul_br_stick"};
    private static final String[] CORRECTED = {"Eigenvalues","Corr_eig","Rel_corr_eig","Broken_stick","Cum_corr_eig","Cum_br_stick"};

    private ApePcoa() {}

    record Spectrum(double[] eigen, double[][] vectors, double minimum, double trace, int positive) {}
    record Fit(String[] columns, double[][] values, Spectrum raw, Spectrum corrected, String applied, double constant) {}

    static Fit calculate(double[][] distance, String correction) {
        if (!Set.of("none", "lingoes", "cailliez").contains(correction))
            throw new IllegalArgumentException("Choose none, lingoes or cailliez for --correction");
        double[][] gram = centered(distance, "none", 0);
        Spectrum raw = decompose(gram);
        if (raw.positive == 0)
            throw new IllegalArgumentException("No positive axis exceeds the ape absolute eigenvalue tolerance " + EPS);
        if (raw.minimum > -EPS) {
            int axes = raw.positive;
            double[] eigen = Arrays.copyOf(raw.eigen, axes);
            double[] relative = divide(eigen, raw.trace);
            double[] broken = stick(axes, axes);
            return new Fit(EUCLIDEAN, new double[][]{eigen,relative,broken,cumulative(relative),cumulative(broken)},
                    raw, null, "none", 0);
        }
        int n = distance.length;
        if (correction.equals("none")) {
            double[] shifted = new double[n];
            double denominator = raw.trace - (n - 1) * raw.minimum;
            int firstZero = -1;
            for (int i = 0; i < n; i++) {
                shifted[i] = (raw.eigen[i] - raw.minimum) / denominator;
                if (firstZero < 0 && raw.eigen[i] == 0) firstZero = i;
            }
            if (firstZero >= 0) {
                System.arraycopy(shifted, firstZero + 1, shifted, firstZero, n - 1 - firstZero);
                shifted[n-1] = 0;
            }
            int positive = (int) Arrays.stream(shifted).filter(x -> x > EPS).count();
            double[] broken = stick(positive, n);
            return new Fit(ORIGINAL, new double[][]{raw.eigen,divide(raw.eigen,raw.trace),shifted,broken,
                    cumulative(shifted),cumulative(broken)}, raw, null, "none", 0);
        }
        double constant = correction.equals("lingoes") ? -raw.minimum : cailliez(gram, centered(distance, "linear", 0));
        Spectrum adjusted = decompose(centered(distance, correction, constant));
        if (adjusted.minimum <= -EPS || adjusted.positive == 0)
            throw new IllegalArgumentException("Distance correction did not produce a positive-semidefinite ordination within ape's tolerance");
        double[] relative = divide(adjusted.eigen, adjusted.trace), broken = stick(adjusted.positive, n);
        return new Fit(CORRECTED,new double[][]{raw.eigen,adjusted.eigen,relative,broken,cumulative(relative),
                cumulative(broken)}, raw, adjusted, correction, constant);
    }

    private static double[] divide(double[] a, double value) {
        return Arrays.stream(a).map(x -> x / value).toArray();
    }

    private static double[] cumulative(double[] values) {
        double[] result = new double[values.length];
        double total = 0;
        for (int i = 0; i < values.length; i++) result[i] = total += values[i];
        return result;
    }

    private static double[] stick(int axes, int rows) {
        double[] result = new double[rows];
        double sum = 0;
        for (int i = axes; i > 0; i--) {
            sum += 1.0 / i;
            result[i-1] = sum / axes;
        }
        return result;
    }

    private static double[][] centered(double[][] distance, String transform, double constant) {
        int n = distance.length;
        double[] rowMeans = new double[n], colMeans = new double[n];
        double[][] g = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double d = distance[i][j];
                double value = switch (transform) {
                    case "linear" -> -.5 * d;
                    case "lingoes" -> i == j ? 0 : -.5 * d * d - constant;
                    case "cailliez" -> i == j ? 0 : -.5 * (d + constant) * (d + constant);
                    default -> -.5 * d * d;
                };
                if (!Double.isFinite(value)) throw new IllegalArgumentException("Distance transformation exceeded finite numerical range");
                g[i][j] = value;
                rowMeans[i] += value;
                colMeans[j] += value;
            }
        }
        for (int i = 0; i < n; i++) {
            rowMeans[i] /= n;
            colMeans[i] /= n;
        }
        double grand = Arrays.stream(rowMeans).average().orElseThrow();
        // ape reflects the upper triangle of J A J, including for an asymmetric input.
        for (int i = 0; i < n; i++)
            for (int j = i; j < n; j++)
                g[j][i] = g[i][j] = g[i][j] - rowMeans[i] - colMeans[j] + grand;
        return g;
    }

    private static Spectrum decompose(double[][] g) {
        var eigen = new EigenDecomposition(new Array2DRowRealMatrix(g, false));
        double[] values = eigen.getRealEigenvalues(); // symmetric solver returns largest first
        double min = values[values.length-1], trace = 0;
        int positive = 0;
        for (int i = 0; i < values.length; i++) {
            trace += g[i][i];
            if (values[i] > EPS) positive++;
            if (Math.abs(values[i]) < EPS) values[i] = 0;
        }
        double[][] coordinates = new double[values.length][positive];
        for (int j = 0; j < positive; j++) {
            double[] v = eigen.getEigenvector(j).toArray();
            double scale = Math.sqrt(values[j]);
            for (int i = 0; i < v.length; i++) coordinates[i][j] = v[i] * scale;
        }
        return new Spectrum(values, coordinates, min, trace, positive);
    }

    private static double cailliez(double[][] gram, double[][] linear) {
        int n = gram.length, m = Math.multiplyExact(2, n);
        double[] block = new double[Math.multiplyExact(m, m)];
        for (int col = 0; col < n; col++) {
            block[col*m+n+col] = -1;
            for (int i = 0; i < n; i++) {
                block[(col+n)*m+i] = 2 * gram[i][col];
                block[(col+n)*m+n+i] = -4 * linear[i][col];
            }
        }
        double[] real = new double[m], imaginary = new double[m], unused = new double[1], request = new double[1];
        intW status = new intW(0);
        Dgeev.dgeev("N","N",m,block,0,m,real,0,imaginary,0,unused,0,1,unused,0,1,request,0,-1,status);
        if (status.val != 0) throw new IllegalArgumentException("Cannot size the Cailliez eigenvalue workspace");
        double[] work = new double[(int) request[0]];
        Dgeev.dgeev("N","N",m,block,0,m,real,0,imaginary,0,unused,0,1,unused,0,1,work,0,work.length,status);
        if (status.val != 0) throw new IllegalArgumentException("Cailliez eigensolver failed with status " + status.val);
        return Arrays.stream(real).max().orElseThrow();
    }

    static void write(ApeNative.Matrix matrix, String request, Path dir, Map<String,Object> manifest,
                      List<String> warnings) throws IOException {
        double[][] d = matrix.data();
        boolean unusual = false;
        for (int i = 0; i < d.length; i++) {
            unusual |= d[i][i] != 0;
            for (int j = 0; j < i; j++) unusual |= d[i][j] != d[j][i] || d[i][j] < 0;
        }
        if (unusual) warnings.add("Input has signed, asymmetric or nonzero-diagonal entries. As in ape, the centered upper triangle defines the original eigendecomposition. Check the distance definition.");
        Fit fit = calculate(d, request);
        try (var w = Files.newBufferedWriter(dir.resolve("values.tsv"))) {
            String[] fields = new String[fit.columns.length + 1];
            fields[0] = "axis";
            System.arraycopy(fit.columns, 0, fields, 1, fit.columns.length);
            row(w, fields);
            for (int i = 0; i < fit.values[0].length; i++) {
                fields[0] = Integer.toString(i+1);
                for (int j = 0; j < fit.columns.length; j++) fields[j+1] = Double.toString(fit.values[j][i]);
                row(w, fields);
            }
        }
        coordinates(dir.resolve("vectors.tsv"), matrix.labels(), fit.raw);
        if (fit.corrected != null) coordinates(dir.resolve("vectors-cor.tsv"), matrix.labels(), fit.corrected);
        Files.writeString(dir.resolve("pcoa.tsv"), "correction\ttrace\ttrace.cor\n" + fit.applied + "\t" + fit.raw.trace
                + "\t" + (fit.corrected == null ? "NA" : Double.toString(fit.corrected.trace)) + "\n");
        manifest.put("requested_correction", request);
        manifest.put("applied_correction", fit.applied);
        manifest.put("additive_constant", fit.constant);
        manifest.put("original_positive_axes", fit.raw.positive);
        if (fit.raw.minimum <= -EPS && fit.corrected == null)
            warnings.add("Negative eigenvalues are present. vectors.tsv contains only positive original axes. Review values.tsv or request a distance correction.");
        if (!request.equals("none") && fit.corrected == null)
            warnings.add("No negative eigenvalue required the requested correction. Only original coordinates are available.");
    }

    private static void coordinates(Path path, String[] ids, Spectrum spectrum) throws IOException {
        try (var w = Files.newBufferedWriter(path)) {
            String[] cells = new String[spectrum.positive+1];
            cells[0] = "id";
            for (int j = 0; j < spectrum.positive; j++) cells[j+1] = "Axis." + (j+1);
            row(w, cells);
            for (int i = 0; i < ids.length; i++) {
                cells[0] = ids[i];
                for (int j = 0; j < spectrum.positive; j++) cells[j+1] = Double.toString(spectrum.vectors[i][j]);
                row(w,cells);
            }
        }
    }
}
