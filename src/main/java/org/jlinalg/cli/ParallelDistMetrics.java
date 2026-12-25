/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Numeric row metrics following parallelDist 0.2.6 and 0.2.7. */
final class ParallelDistMetrics {
    private ParallelDistMetrics() {}

    static final Set<String> BINARY = Set.of("binary", "braun-blanquet", "dice", "fager", "faith",
            "hamman", "kulczynski1", "kulczynski2", "michael", "mountford", "mozley", "ochiai",
            "phi", "russel", "simple matching", "simpson", "stiles", "tanimoto", "yule", "yule2");
    static final Set<String> OTHER = Set.of("bhjattacharyya", "bray", "canberra", "chord", "divergence",
            "dtw", "euclidean", "fJaccard", "geodesic", "hellinger", "kullback", "mahalanobis",
            "manhattan", "maximum", "minkowski", "podani", "soergel", "wave", "whittaker", "cosine", "hamming");

    @FunctionalInterface
    interface Distance {
        double between(int earlier, int later);
    }

    static Distance metric(String method, double[][] rows, Map<String,String> options,
                           double[][] covariance, boolean inverted) throws IOException {
        int width = rows[0].length;
        if (BINARY.contains(method)) return presence(method, rows);
        if (!OTHER.contains(method)) throw new IOException("Unknown distance " + method);
        if (method.equals("mahalanobis")) return mahalanobis(rows, covariance, inverted);
        if (method.equals("dtw")) {
            String step = options.getOrDefault("step-pattern", "symmetric1");
            String norm = options.getOrDefault("normalize", "none");
            int band = options.containsKey("band") ? Integer.parseInt(options.get("band")) : -1;
            if (options.containsKey("band") && band < 0) throw new IOException("Use a nonnegative DTW band");
            ParallelDistDtw.validate(step, norm, band, width);
            return (a,b) -> ParallelDistDtw.distance(rows[a], rows[b], step, norm, band);
        }
        double p = AnalysisFileSupport.number(options.getOrDefault("p", "2"), "p");
        if (p <= 0) throw new IOException("Supply a positive Minkowski p");
        // The package passes the later row first. This matters for Kullback and Fager.
        return (a,b) -> continuous(method, rows[b], rows[a], p);
    }

    private static Distance presence(String method, double[][] rows) {
        int width = rows[0].length, words = (width - 1) / 64 + 1;
        long[][] bits = new long[rows.length][words];
        int[] count = new int[rows.length];
        for (int r = 0; r < rows.length; r++) {
            for (int k = 0; k < width; k++) if (rows[r][k] != 0) {
                bits[r][k >>> 6] |= 1L << (k & 63);
                count[r]++;
            }
        }
        return (earlier,later) -> {
            int common = 0;
            for (int w = 0; w < words; w++) common += Long.bitCount(bits[earlier][w] & bits[later][w]);
            int x = count[later] - common, y = count[earlier] - common;
            return binary(method, common, x, y, width - common - x - y);
        };
    }

    // a both present, b later only, c earlier only, d neither. Products can exceed int range.
    private static double binary(String method, double a, double b, double c, double d) {
        double n = a+b+c+d, different = b+c, x = a+b, y = a+c;
        if (method.equals("binary")) return a + different == 0 ? 0 : different / (a + different);
        double similarity = switch (method) {
            case "braun-blanquet" -> a / Math.max(x, y);
            case "dice" -> 2*a / (2*a + different);
            case "fager" -> a / Math.sqrt(x*y) - Math.sqrt(y)/2;
            case "faith" -> (a + d/2) / n;
            case "hamman" -> (a+d-b-c) / n;
            case "kulczynski1" -> a / different;
            case "kulczynski2" -> (a/x + a/y) / 2;
            case "michael" -> 4*(a*d - b*c) / (sq(a+d) + sq(different));
            case "mountford" -> 2*a / (a*different + 2*b*c);
            case "mozley" -> a*n / (x*y);
            case "ochiai" -> a / Math.sqrt(x*y);
            case "phi" -> (a*d - b*c) / (Math.sqrt(x)*Math.sqrt(c+d)*Math.sqrt(y)*Math.sqrt(b+d));
            case "russel" -> a/n;
            case "simple matching" -> (a+d)/n;
            case "simpson" -> a/Math.min(x, y);
            case "stiles" -> Math.log(n) + 2*Math.log(Math.abs(a*d - b*c) - n/2)
                    - Math.log(x) - Math.log(c+d) - Math.log(y) - Math.log(b+d);
            case "tanimoto" -> (a+d) / (a+d + 2*different);
            case "yule" -> (a*d - b*c) / (a*d + b*c);
            case "yule2" -> (Math.sqrt(a*d) - Math.sqrt(b*c)) / (Math.sqrt(a*d) + Math.sqrt(b*c));
            default -> throw new IllegalArgumentException("Unknown binary distance " + method);
        };
        return 1 - Math.abs(similarity);
    }

    private static double sq(double x) { return x*x; }

    private static double podani(double[] x, double[] y) {
        long score = 0;
        for (int i = 0; i < x.length; i++) for (int j = i+1; j < x.length; j++) {
            double a = Math.signum(x[i]-x[j]), b = Math.signum(y[i]-y[j]);
            if (a != 0 && b != 0) {
                score += a == b ? 1 : -1;
            } else {
                if (a == 0 && b == 0 && ((x[i] == 0 && y[i] == 0) || (x[i] > 0 && y[i] > 0))) score++;
                int zeros = (x[i] == 0 ? 1 : 0) + (x[j] == 0 ? 1 : 0)
                        + (y[i] == 0 ? 1 : 0) + (y[j] == 0 ? 1 : 0);
                if (zeros > 0 && zeros < 4) score--;
            }
        }
        return 1 - 2.0*score / ((double)x.length * (x.length-1));
    }

    private static double continuous(String method, double[] x, double[] y, double p) {
        double total = 0, denom = 0, sx = 0, sy = 0;
        int n = x.length;
        switch (method) {
            case "euclidean":
                for (int i = 0; i < n; i++) total += sq(x[i]-y[i]);
                return Math.sqrt(total);
            case "bray":
                for (int i = 0; i < n; i++) {
                    total += Math.abs(x[i]-y[i]);
                    denom += x[i]+y[i];
                }
                return total/denom;
            case "manhattan":
                for (int i = 0; i < n; i++) total += Math.abs(x[i]-y[i]);
                return total;
            case "maximum":
                for (int i = 0; i < n; i++) total = Math.max(total, Math.abs(x[i]-y[i]));
                return total;
            case "minkowski":
                for (int i = 0; i < n; i++) total += Math.pow(Math.abs(x[i]-y[i]), p);
                return Math.pow(total, 1/p);
            case "hamming":
                for (int i = 0; i < n; i++) if (x[i] != y[i]) total++;
                return total/n;
            case "bhjattacharyya":
                for (int i = 0; i < n; i++) total += sq(Math.sqrt(x[i])-Math.sqrt(y[i]));
                return Math.sqrt(total);
            case "wave":
                for (int i = 0; i < n; i++) total += Math.abs(x[i]-y[i])/Math.max(x[i],y[i]);
                return total;
            case "fJaccard", "soergel":
                boolean fuzzy = method.equals("fJaccard");
                for (int i = 0; i < n; i++) {
                    total += fuzzy ? Math.min(x[i],y[i]) : Math.abs(x[i]-y[i]);
                    denom += Math.max(x[i],y[i]);
                }
                return fuzzy ? 1 - Math.abs(total/denom) : total/denom;
            case "canberra", "divergence":
                boolean canberra = method.equals("canberra");
                int defined = 0;
                for (int i = 0; i < n; i++) {
                    double ratio = canberra ? Math.abs(x[i]-y[i])/Math.abs(x[i]+y[i])
                            : sq(x[i]-y[i])/sq(x[i]+y[i]);
                    if (!Double.isNaN(ratio)) {
                        total += ratio;
                        defined++;
                    }
                }
                // This correction is (k+1)/k even when several coordinates are undefined.
                return canberra && defined < n ? (defined+1.0)/defined * total : total;
            case "cosine", "chord", "geodesic":
                for (int i = 0; i < n; i++) {
                    sx += sq(x[i]);
                    sy += sq(y[i]);
                    total += x[i]*y[i];
                }
                if (method.equals("cosine")) return 1 - total/(Math.sqrt(sx)*Math.sqrt(sy));
                double cos = total/Math.sqrt(sx*sy);
                return method.equals("chord") ? Math.sqrt(2*(1-cos)) : Math.acos(cos);
            case "hellinger", "whittaker", "kullback":
                for (int i = 0; i < n; i++) {
                    sx += x[i];
                    sy += y[i];
                }
                for (int i = 0; i < n; i++) {
                    double a = x[i]/sx, b = y[i]/sy;
                    total += switch (method) {
                        case "hellinger" -> sq(Math.sqrt(a)-Math.sqrt(b));
                        case "whittaker" -> Math.abs(a-b);
                        default -> a*Math.log(a/b);
                    };
                }
                if (method.equals("hellinger")) return Math.sqrt(total);
                if (method.equals("whittaker")) return total/2;
                return Double.isInfinite(total) ? Double.NaN : total;
            case "podani":
                return podani(x, y);
            default:
                throw new IllegalArgumentException("Unknown metric " + method);
        }
    }

    private static Distance mahalanobis(double[][] rows, double[][] supplied, boolean inverted) throws IOException {
        int d = rows[0].length;
        if (supplied == null && rows.length <= d)
            throw new IOException("Supply a covariance matrix or more rows than features");
        if (supplied == null) {
            supplied = new org.apache.commons.math3.stat.correlation.Covariance(rows).getCovarianceMatrix().getData();
        }
        RealMatrix matrix = new Array2DRowRealMatrix(supplied, false);
        // Whiten once. For covariance LL' use L^-1. For precision LL' use L'.
        RealMatrix transform;
        try {
            var decomposition = new CholeskyDecomposition(matrix, 1e-12, 0.0);
            transform = inverted ? decomposition.getLT()
                    : new LUDecomposition(decomposition.getL(), Double.MIN_NORMAL).getSolver().getInverse();
        } catch (IllegalArgumentException ex) {
            throw new IOException("Use a symmetric positive definite matrix with independent features", ex);
        }
        double[][] standard = new double[rows.length][];
        for (int i = 0; i < rows.length; i++) standard[i] = transform.operate(rows[i]);
        return (a,b) -> continuous("euclidean", standard[b], standard[a], 2);
    }
}
