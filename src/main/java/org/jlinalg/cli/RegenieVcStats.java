/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Gamma;
import jdistlib.Normal;
import jdistlib.math.Integrate;
import org.jlinalg.genetics.PopsEigenvalues;

/** Quantitative gene scores and omnibus tests following REGENIE 4.1.3 SKAT.cpp. */
final class RegenieVcStats {
    private RegenieVcStats() {}

    private static final double LN10 = Math.log(10);
    private static final double[] GRID = {0, .01, .04, .09, .16, .25, .5, .999};
    record Value(double logP, double chisq, String method) {}
    record Rho(double rho, double q, double mean, double sumSquares, double df, int rank, Value value) {}
    record Result(Map<String,Value> tests, List<Rho> grid, String issue) {}

    private static Value fromLog(double logP, String method) {
        if (!(logP >= 0 && Double.isFinite(logP))) throw new ArithmeticException("Invalid tail probability");
        if (logP > -Math.log10(10*Double.MIN_NORMAL)) {
            // REGENIE's equivalent one-df statistic beyond representable survival probabilities.
            double scale = logP * Math.log(100) + Math.log(2/Math.PI);
            return new Value(logP, scale - Math.log(scale), method);
        }
        double z = Normal.quantile(-logP * LN10 - Math.log(2), 0, 1, false, true);
        if (!Double.isFinite(z*z)) throw new ArithmeticException("Invalid equivalent chi-square");
        return new Value(Math.max(0, logP), z*z, method);
    }

    private static Value scalar(double chisq) {
        double logP = -(Math.log(2) + Normal.cumulative(-Math.sqrt(chisq), 0, 1, true, true)) / LN10;
        if (!Double.isFinite(logP)) throw new ArithmeticException("Invalid score variance");
        return new Value(Math.max(0, logP), chisq, "CHI1");
    }

    /** Positive -log10(P). Sum extreme positive Cauchy contributions in log space. */
    static double acatV(double[] logs, double[] weights) {
        if (logs.length == 1) return logs[0];
        double sum = Arrays.stream(weights).sum();
        double small = Double.NEGATIVE_INFINITY, ordinary = 0;
        for (int i = 0; i < logs.length; i++) {
            double fraction = weights[i] / sum;
            if (logs[i] >= 15) {
                double term = logs[i] * LN10 + Math.log(fraction) - Math.log(Math.PI);
                small = Math.max(term, small) + Math.log1p(Math.exp(-Math.abs(term-small)));
            } else {
                double p = Math.min(.999, Math.pow(10, -logs[i]));
                ordinary += fraction * Math.tan(Math.PI * (.5-p));
            }
        }
        // Negative terms are bounded below by tan(pi*(.5-.999)).
        if (small > 36)
            return (small + Math.log1p(ordinary * Math.exp(-small)) + Math.log(Math.PI)) / LN10;
        double sumT = Math.exp(small) + ordinary;
        return sumT >= 8886111 ? Math.log10(sumT) + Math.log10(Math.PI) : -Math.log10(Math.atan2(1, sumT) / Math.PI);
    }

    private static double[] eigen(double[][] k) {
        if (k.length == 1) return new double[]{k[0][0]};
        double[] values = PopsEigenvalues.values(k);
        double cutoff = Arrays.stream(values).filter(v -> v >= 0).average().orElse(0) * 1e-5;
        return Arrays.stream(values).filter(v -> v > cutoff).toArray();
    }

    private static double davies(double q, double[] lambda, int limit, double tolerance) {
        try {
            double p = SeakNativeDavies.survival(q, lambda, limit, tolerance);
            return p > 0 && p <= 1 ? p : -1;
        } catch (ArithmeticException ex) {
            return -1;
        }
    }

    private static double saddlepoint(double q, double[] lambda) {
        double low = q > Arrays.stream(lambda).sum() ? 0 : -.5 * lambda.length / q;
        double high = .5 - 1e-8, t = low;
        for (int i = 0; i < 1000; i++) {
            double derivative = 0, second = 0, cgf = 0;
            for (double v : lambda) {
                double scaled = v / (1 - 2*t*v);
                derivative += scaled;
                second += 2*scaled*scaled;
                cgf -= .5 * Math.log1p(-2*t*v);
            }
            if (Math.abs(derivative - q) < 1e-8) {
                double u = t * Math.sqrt(second);
                double w = Math.copySign(Math.sqrt(2 * (q*t-cgf)), t);
                if (Math.abs(u) < 1e-4 || !(u/w > 0)) return -1;
                return Normal.cumulative(w + Math.log(u/w) / w, 0, 1, false, false);
            }
            if (derivative > q) high = t;
            else low = t;
            double next = t - (derivative - q) / second;
            t = next > low && next < high ? next : (low + high) / 2;
        }
        return -1;
    }

    private record Tail(double p, double logP, String method) {
        Tail(double p, String method) { this(p, -Math.log10(p), method); }
    }

    private static Tail mixture(double statistic, double[] eigen) {
        if (statistic <= 0) return new Tail(1, "BOUNDARY");
        double max = eigen[eigen.length-1];
        double[] lambda = eigen.clone();
        for (int i = 0; i < lambda.length; i++) lambda[i] /= max;
        double q = statistic / max;
        double p = davies(q, lambda, 10000, 1e-6);
        if (p > 1e-5) return new Tail(p, "DAVIES");
        p = saddlepoint(q, lambda);
        if (p > 0 && p <= 1) return new Tail(p, "KUONEN");
        p = davies(q, lambda, 1000000, 1e-9);
        if (p > 0) return new Tail(p, "DAVIES_STRICT");
        // For a positive central mixture c3^2 <= c2*c4, hence the central modified Liu branch.
        double mean = 0, s2 = 0, s4 = 0;
        for (double x : lambda) { mean += x; s2 += x*x; s4 += x*x*x*x; }
        double df = s2*s2 / s4;
        double x = df + (q - mean) * Math.sqrt(df/s2);
        if (x >= 0) {
            p = Gamma.cumulative(x, df/2, 2, false, false);
            if (p > 0 && p <= 1) return new Tail(p, "LIU");
            // Fixed-rho tests can report a log tail even after ordinary survival underflows.
            if (p == 0 && Double.isFinite(x)) {
                double logP = -Gamma.cumulative(x, df/2, 2, false, true) / LN10;
                if (Double.isFinite(logP)) return new Tail(0, logP, "LIU_LOG");
            }
        }
        throw new ArithmeticException("Unresolved mixture probability");
    }

    private static Rho fixed(double[][] k, double[] sums, double total, double qs, double qb, double rho) {
        int n = sums.length;
        double[][] a = k;
        if (rho > 0) {
            // R^(1/2) = s*I + t*11'. Multiply on both sides of K.
            a = new double[n][n];
            double s = Math.sqrt(1-rho), t = (Math.sqrt(1-rho+n*rho) - s)/n;
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++)
                a[i][j] = a[j][i] = (1-rho)*k[i][j] + s*t*(sums[i]+sums[j]) + t*t*total;
        }
        double q = (1-rho)*qs + rho*qb;
        double[] eigen = eigen(a);
        if (eigen.length == 0) throw new ArithmeticException("Empty kernel spectrum");
        double mean = 0, s2 = 0, s4 = 0;
        for (double x : eigen) { mean += x; s2 += x*x; s4 += x*x*x*x; }
        Value tail;
        if (eigen.length == 1) tail = scalar(q / eigen[0]);
        else {
            var m = mixture(q, eigen);
            tail = fromLog(m.logP, m.method);
        }
        return new Rho(rho, q, mean, s2, s2*s2/s4, eigen.length, tail);
    }

    /** Conditional integration over the one-df burden direction. */
    private static Value optimal(List<Rho> grid, double[] spectrum, double g1, double g2, double g3) {
        double minP = Math.max(10*Double.MIN_NORMAL, Math.pow(10, -grid.stream()
                .mapToDouble(r -> r.value.logP).max().orElseThrow()));
        if (minP >= 1-Math.ulp(1f)) return fromLog(0, "BOUNDARY");
        double mean = Arrays.stream(spectrum).sum(), v0 = 2 * RegenieQt.dot(spectrum, spectrum);
        double ratio = g2/g1;
        double scale = Math.sqrt(v0 / (v0 + 4 * (g3/g1 - ratio*ratio)));
        int n = grid.size();
        double[] tau = new double[n], critical = new double[n];
        double upper = Double.POSITIVE_INFINITY;
        for (int j = 0; j < n; j++) {
            var r = grid.get(j);
            tau[j] = g1*r.rho + ratio*(1-r.rho);
            double quantile = Gamma.quantile(minP, r.df/2, 2, false, false);
            critical[j] = r.mean + (quantile-r.df)*Math.sqrt(r.sumSquares/r.df);
            upper = Math.min(upper, (critical[j]+(1-r.rho)*mean*(1-scale)/scale)/tau[j]);
        }
        double cap = minP*n;
        if (upper > 0 && Double.isFinite(upper)) {
            boolean[] failed = {false};
            var integral = Integrate.integrate(x -> {
                if (failed[0]) return 0;
                double cutoff = Double.POSITIVE_INFINITY;
                for (int j = 0; j < n; j++)
                    cutoff = Math.min(cutoff, (critical[j]-tau[j]*x)/(1-grid.get(j).rho));
                if (cutoff > 1e4*mean) return 0;
                try {
                    double p = mixture(mean + scale*(cutoff-mean), spectrum).p;
                    if (p == 0) failed[0] = true;
                    return p * Gamma.density(x, .5, 2, false);
                } catch (ArithmeticException ex) {
                    failed[0] = true;
                    return 0;
                }
            }, 0, upper, 1e-25, Math.pow(Math.ulp(1.0), .25), 1000);
            if (!failed[0] && integral.isSuccess() && integral.result > 0) {
                double p = integral.result + Gamma.cumulative(upper, .5, 2, false, false);
                if (p > 0 && p <= 1 && p <= cap) return fromLog(-Math.log10(p), "QUADRATURE");
                if (p > cap && cap <= 1) return fromLog(-Math.log10(cap), "BONFERRONI_CAP");
            }
        }
        if (cap <= 1) return fromLog(-Math.log10(cap), "BONFERRONI_FALLBACK");
        throw new ArithmeticException("Unresolved SKAT-O integral");
    }

    static Result test(Set<String> requested, double[][] k, double[] u, double[] variance, double[] w)
            throws IOException {
        var values = new TreeMap<String,Value>();
        var grid = new ArrayList<Rho>();
        int n = u.length;
        boolean acato = requested.contains("acato") || requested.contains("acato-full");
        boolean full = requested.contains("skato") || requested.contains("skato-acat") || requested.contains("acato-full");
        if (acato || requested.contains("acatv")) {
            double[] logs = new double[n];
            for (int j = 0; j < n; j++) logs[j] = scalar(u[j]*u[j]/variance[j]).logP;
            values.put("ACATV", fromLog(acatV(logs, w), "WEIGHTED_CAUCHY"));
        }
        if (k == null) return new Result(values, grid, null);
        double[] sums = new double[n];
        for (int i = 0; i < n; i++) sums[i] = Arrays.stream(k[i]).sum();
        double g1 = Arrays.stream(sums).sum(), g2 = RegenieQt.dot(sums, sums), g3 = 0;
        double[] conditional = null;
        if (n > 1 && (full || acato)) {
            if (!(g1 > 0)) return new Result(values, grid, "ZERO_BURDEN_VARIANCE");
            double[][] projected = new double[n][n];
            for (int i = 0; i < n; i++) {
                g3 += sums[i] * RegenieQt.dot(k[i], sums);
                for (int j = 0; j <= i; j++)
                    projected[i][j] = projected[j][i] = k[i][j] - sums[i]*sums[j]/g1;
            }
            conditional = eigen(projected);
            if (conditional.length == 0) return new Result(values, grid, "EMPTY_CONDITIONAL_SPECTRUM");
        }
        double qs = RegenieQt.dot(u, u);
        double burden = Arrays.stream(u).sum();
        double[] rhos = n == 1 ? new double[]{0} : full ? GRID : acato ? new double[]{0,.999} : new double[]{0};
        var logs = new ArrayList<Double>();
        for (double rho : rhos) {
            Rho r;
            try {
                r = fixed(k, sums, g1, qs, burden*burden, rho);
            } catch (ArithmeticException error) {
                // A bad rho invalidates dependent omnibus tests only. Keep independent results.
                return new Result(values, grid, "UNRESOLVED_RHO_" + rho);
            }
            if (rho == 0) values.put("SKAT", r.value);
            grid.add(r);
            logs.add(r.value.logP);
        }
        var skat = values.get("SKAT");
        if (requested.contains("skato-acat"))
            values.put("SKATO-ACAT", n == 1 ? skat : fromLog(RemetaAcat.combine(logs), "CAUCHY"));
        if (acato) {
            logs.add(0, values.get("ACATV").logP);
            values.put("ACATO", n == 1 ? skat : fromLog(RemetaAcat.combine(logs), "CAUCHY"));
        }
        if (requested.contains("skato")) {
            try {
                values.put("SKATO", n == 1 ? skat : optimal(grid, conditional, g1, g2, g3));
            } catch (ArithmeticException ex) {
                return new Result(values, grid, "SKATO_INTEGRATION_FAILED");
            }
        }
        return new Result(values, grid, null);
    }
}
