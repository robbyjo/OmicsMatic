/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Native one-block calculation. Each side has its own union of variant columns. */
final class GpuColoc {
    private GpuColoc() {}

    record Options(double p1, double p2, double p12, double overlap, double h4, boolean strict) {}

    static final class Signal {
        final String name;
        final Map<String,Double> bf = new LinkedHashMap<>();
        String lead;
        double max = Double.NEGATIVE_INFINITY;
        double mass;

        Signal(String name) { this.name = name; }

        void add(String variant, double logBF) throws IOException {
            if (variant.equals("null") || logBF <= -100_000 || !Double.isFinite(logBF))
                throw new IOException("Omit null columns and padding, check the log BF for " + variant);
            if (bf.putIfAbsent(variant,logBF) != null)
                throw new IOException("Duplicate variant " + variant + " in signal " + name);
            if (logBF > max) {
                lead = variant;
                max = logBF;
            }
        }

        void finish() {
            mass = bf.values().stream().mapToDouble(v -> Math.exp(v-max)).sum();
        }
    }

    record Pair(int n, double overlap1, double overlap2, double[] posterior, String status) {}

    static double abf(double beta, double se, double priorSd) throws IOException {
        if (!(se > 0)) throw new IOException("Use a positive standard error");
        double logRatio = 2 * (Math.log(priorSd) - Math.log(se));
        double shrink = 1 / (1 + Math.exp(-logRatio));
        double logPenalty = Math.max(0,logRatio) + Math.log1p(Math.exp(-Math.abs(logRatio)));
        double z = beta / se;
        double lbf = (shrink * z * z - logPenalty) / 2;
        if (!Double.isFinite(lbf)) throw new IOException("Check the units of beta and se");
        return lbf;
    }

    private static double plus(double x, double y) {
        if (x == Double.NEGATIVE_INFINITY) return y;
        if (y == Double.NEGATIVE_INFINITY) return x;
        return Math.max(x,y) + Math.log1p(Math.exp(-Math.abs(x-y)));
    }

    static Pair compare(Signal a, Signal b, Set<String> left, Set<String> right, Options opt)
            throws IOException {
        int n = 0;
        double ov1 = 0, ov2 = 0;
        for (var row : a.bf.entrySet()) {
            Double other = b.bf.get(row.getKey());
            if (other == null) continue;
            n++;
            ov1 += Math.exp(row.getValue()-a.max);
            ov2 += Math.exp(other-b.max);
        }
        ov1 = Math.min(1,ov1/a.mass);
        ov2 = Math.min(1,ov2/b.mass);
        String reason = a.name.equals(b.name) ? "same_signal" : n == 0 ? "no_shared_variants"
                : ov1 < opt.overlap || ov2 < opt.overlap ? "low_overlap" : null;
        if (reason != null) return new Pair(n,ov1,ov2,null,reason);

        // Restrict to the intersection of block columns, as in coloc_bf_bf_torch.
        // Missing cells have zero BF. Count both orders of distinct causal variants
        // incrementally to avoid subtracting almost equal large marginal products.
        double sum1 = Double.NEGATIVE_INFINITY, sum2 = sum1, shared = sum1, distinct = sum1;
        for (var row : a.bf.entrySet()) {
            String key = row.getKey();
            if (!right.contains(key)) continue;
            double x = row.getValue(), y = b.bf.getOrDefault(key,Double.NEGATIVE_INFINITY);
            distinct = plus(distinct,plus(sum1+y,sum2+x));
            shared = plus(shared,x+y);
            sum1 = plus(sum1,x);
            sum2 = plus(sum2,y);
        }
        for (var row : b.bf.entrySet()) {
            String key = row.getKey();
            if (a.bf.containsKey(key) || !left.contains(key)) continue;
            distinct = plus(distinct,sum1+row.getValue());
            sum2 = plus(sum2,row.getValue());
        }
        double log1 = Math.log(opt.p1), log2 = Math.log(opt.p2);
        double[] pp = {0, log1+sum1, log2+sum2, log1+log2+distinct, Math.log(opt.p12)+shared};
        double max = Arrays.stream(pp).max().orElseThrow();
        if (!Double.isFinite(max)) throw new IOException("Log BF overflow in " + a.name + " and " + b.name);
        double total = 0;
        for (int i=0; i<pp.length; i++) total += pp[i] = Math.exp(pp[i]-max);
        for (int i=0; i<pp.length; i++) pp[i] /= total;
        return new Pair(n,ov1,ov2,pp,(opt.strict ? pp[4] > opt.h4 : pp[4] >= opt.h4) ? "retained" : "below_h4");
    }
}
