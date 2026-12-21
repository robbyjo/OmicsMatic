/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.QRDecomposition;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** P088. Regress raw score sums on the selected PCs with an intercept, then standardize residuals. */
final class PlinkScoreAdjustment {
    private PlinkScoreAdjustment() {}

    private static final String HEADER = "FID\tIID\tALLELE_CT\tDENOM\tBETA_SUM\tZ";
    private static final double MIN_RELATIVE_SD = 1e-12;
    private record Id(String fid, String iid) {}
    private record Row(Id id, String raw, double score, double[] design) {}
    private record Fit(double[] coefficients, double[] residuals, double[] z,
                       double mean, double sd, double condition) {}

    static void adjust(Path pcs, Path dir, String standardize, Map<String,Object> manifest) throws IOException {
        if (!"sample".equals(standardize) && !"population".equals(standardize))
            throw new IOException("Select sample or population for residual standardization");
        List<Row> rows = join(pcs, dir.resolve("scores.tsv"));
        int n = rows.size(), p = rows.get(0).design.length;
        if (n <= p) throw new IOException("No residual degrees of freedom. Supply more participants than PCs plus intercept");
        Fit fit = fit(rows, p, standardize.equals("sample"));
        try (var out = Files.newBufferedWriter(dir.resolve("adjusted.tsv"), StandardOpenOption.CREATE_NEW);
             var coef = Files.newBufferedWriter(dir.resolve("coefficients.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("FID\tIID\tBETA_SUM\tRESIDUAL\tZ\n");
            for (int i = 0; i < n; i++) {
                Row r = rows.get(i);
                out.write(r.id.fid + "\t" + r.id.iid + "\t" + r.raw + "\t" + fit.residuals[i] + "\t" + fit.z[i] + "\n");
            }
            coef.write("TERM\tESTIMATE\n");
            for (int j = 0; j < p; j++)
                coef.write((j == 0 ? "(Intercept)" : "PC" + j) + "\t" + fit.coefficients[j] + "\n");
        }
        manifest.put("score_adjustment_pcs", p - 1);
        manifest.put("score_adjustment_n", n);
        manifest.put("score_adjustment_df", n - p);
        manifest.put("score_adjustment_condition", fit.condition);
        manifest.put("score_adjustment_standardize", standardize);
        manifest.put("score_residual_mean", fit.mean);
        manifest.put("score_residual_sd", fit.sd);
    }

    private static List<Row> join(Path pcs, Path scores) throws IOException {
        Map<Id,double[]> design = new HashMap<>();
        try (var in = Files.newBufferedReader(pcs)) {
            String line = in.readLine();
            String[] h = line == null ? new String[0] : line.split("\t", -1);
            if (h.length < 3 || h.length > 32 || !h[0].equals("FID") || !h[1].equals("IID"))
                throw new IOException("Expected tab-separated FID, IID and 1 to 30 consecutive PC columns");
            for (int j = 2; j < h.length; j++)
                if (!h[j].equals("PC" + (j - 1))) throw new IOException("Expected PC1 through PCk in numeric order");
            int number = 1;
            while ((line = in.readLine()) != null) {
                number++;
                String[] f = line.split("\t", -1);
                if (f.length != h.length) throw new IOException("PC row width differs at line " + number);
                double[] x = new double[h.length - 1];
                x[0] = 1;
                for (int j = 2; j < h.length; j++) x[j - 1] = finite(f[j], h[j], number);
                if (design.putIfAbsent(id(f, number), x) != null)
                    throw new IOException("Duplicate FID and IID in PC table at line " + number);
            }
        }
        var rows = new ArrayList<Row>(design.size());
        try (var in = Files.newBufferedReader(scores)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected raw scores.tsv header " + HEADER);
            for (String line; (line = in.readLine()) != null;) {
                int number = rows.size() + 2;
                String[] f = line.split("\t", -1);
                if (f.length != 6 || !"NA".equals(f[5]))
                    throw new IOException("Require raw scores with Z equal to NA at line " + number);
                Id id = id(f, number);
                double[] x = design.remove(id);
                if (x == null) throw new IOException("Duplicate score or missing PC participant at scores.tsv line " + number);
                try {
                    long observed = Long.parseLong(f[2]), denominator = Long.parseLong(f[3]);
                    if (observed < 0 || denominator <= 0 || observed > denominator) throw new NumberFormatException();
                } catch (NumberFormatException e) {
                    throw new IOException("Require positive DENOM and valid ALLELE_CT for every score. Check line " + number);
                }
                rows.add(new Row(id, f[4], finite(f[4], "BETA_SUM", number), x));
            }
        }
        if (!design.isEmpty()) throw new IOException("Extra PC participants. Match the complete score and PC FID/IID sets");
        if (rows.isEmpty()) throw new IOException("No participants for score adjustment");
        return rows;
    }

    private static Id id(String[] f, int line) throws IOException {
        for (int j = 0; j < 2; j++) {
            String s = f[j];
            if (s.isEmpty() || s.indexOf('\ufffd') >= 0 || s.codePoints().anyMatch(c ->
                    Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)))
                throw new IOException("Invalid FID or IID at line " + line);
        }
        return new Id(f[0], f[1]);
    }

    private static double finite(String token, String name, int line) throws IOException {
        try {
            for (int i = 0; i < token.length(); i++) {
                char c = token.charAt(i);
                if ((c < '0' || c > '9') && ".eE+-".indexOf(c) < 0) throw new NumberFormatException();
            }
            double x = Double.parseDouble(token);
            if (Double.isFinite(x) && (x != 0 || new BigDecimal(token).signum() == 0)) return x;
        } catch (NumberFormatException ignored) {
            // Name the offending column and source row without logging participant data.
        }
        throw new IOException("Require a finite decimal in " + name + " at line " + line);
    }

    /** Apply the same adjustment after an in-memory FID/IID join. */
    static double[] pooled(double[][] pcs, double[] scores, boolean sample) throws IOException {
        if (pcs.length != scores.length || pcs.length == 0 || pcs.length <= pcs[0].length + 1)
            throw new IOException("Need matched scores and residual degrees of freedom");
        var rows = new ArrayList<Row>(pcs.length);
        for (int i = 0; i < pcs.length; i++) {
            if (pcs[i].length != pcs[0].length) throw new IOException("Inconsistent PC count");
            double[] design = new double[pcs[i].length + 1];
            design[0] = 1;
            System.arraycopy(pcs[i], 0, design, 1, pcs[i].length);
            rows.add(new Row(null, null, scores[i], design));
        }
        return fit(rows, pcs[0].length + 1, sample).z();
    }

    private static Fit fit(List<Row> rows, int p, boolean sample) throws IOException {
        int n = rows.size();
        double[] y = new double[n];
        double[][] x = new double[n][];
        double yScale = 0;
        double[] max = new double[p], center = new double[p], rms = new double[p];
        for (int i = 0; i < n; i++) {
            Row row = rows.get(i);
            x[i] = row.design;
            y[i] = row.score;
            yScale = Math.max(yScale, Math.abs(y[i]));
            for (int j = 1; j < p; j++) max[j] = Math.max(max[j], Math.abs(x[i][j]));
        }
        if (yScale == 0) throw new IOException("Cannot standardize all-zero scores");
        for (int i = 0; i < n; i++) y[i] /= yScale;

        // Bound the magnitude before centering, then give all design columns equal norm.
        for (int j = 1; j < p; j++) {
            if (max[j] == 0) throw new IOException("Constant PC" + j);
            final int k = j;
            center[j] = Arrays.stream(x).mapToDouble(r -> r[k] / max[k]).average().orElseThrow();
            for (double[] r : x) r[j] = r[j] / max[j] - center[j];
            rms[j] = Math.sqrt(Arrays.stream(x).mapToDouble(r -> r[k] * r[k]).average().orElseThrow());
            if (rms[j] <= MIN_RELATIVE_SD) throw new IOException("Constant or numerically unstable PC" + j);
            for (double[] r : x) r[j] /= rms[j];
        }
        // R has the same singular values as the tall design. Never form an n by n projection.
        var qr = new QRDecomposition(new Array2DRowRealMatrix(x, false));
        var svd = new SingularValueDecomposition(qr.getR().getSubMatrix(0, p - 1, 0, p - 1));
        double condition = svd.getConditionNumber();
        if (svd.getRank() < p || !Double.isFinite(condition) || condition >= 1e10)
            throw new IOException("Rank-deficient or ill-conditioned PC design. Review the supplied PCs");
        double[] b = qr.getSolver().solve(new ArrayRealVector(y, false)).toArray();
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++) y[i] = Math.fma(-b[j], x[i][j], y[i]);

        // Standardize residuals across people, not by the regression residual degrees of freedom.
        double mean = Arrays.stream(y).average().orElseThrow();
        double ss = Arrays.stream(y).map(r -> (r - mean) * (r - mean)).sum();
        double sd = Math.sqrt(ss / (sample ? n - 1 : n));
        if (!(sd > MIN_RELATIVE_SD) || !(sd * yScale > 0) || !Double.isFinite(sd * yScale))
            throw new IOException("Residual SD is zero, unstable or out of range. Check scores and PC adjustment");
        double[] z = new double[n];
        for (int i = 0; i < n; i++) {
            z[i] = (y[i] - mean) / sd;
            y[i] *= yScale;
            if (!Double.isFinite(y[i]) || !Double.isFinite(z[i]))
                throw new IOException("Unrepresentable residual or standardized score");
        }
        for (int j = 1; j < p; j++) {
            double slope = b[j] / rms[j];
            if (!Double.isFinite(slope)) throw new IOException("Nonfinite fitted slope for PC" + j);
            b[0] = Math.fma(-slope, center[j], b[0]);
            b[j] = slope * (yScale / max[j]);
            if (!Double.isFinite(b[j]) || (slope != 0 && b[j] == 0))
                b[j] = BigDecimal.valueOf(slope).multiply(BigDecimal.valueOf(yScale))
                        .divide(BigDecimal.valueOf(max[j]), java.math.MathContext.DECIMAL128).doubleValue();
            if (!Double.isFinite(b[j]) || (slope != 0 && b[j] == 0))
                throw new IOException("Unrepresentable coefficient for PC" + j + ". Check units");
        }
        b[0] *= yScale;
        if (!Double.isFinite(b[0])) throw new IOException("Unrepresentable intercept. Check score and PC units");
        return new Fit(b, y, z, mean * yScale, sd * yScale, condition);
    }
}
