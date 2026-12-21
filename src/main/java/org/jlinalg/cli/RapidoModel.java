/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.stream.IntStream;

/** Single-causal-variant model for RapidoPGS 2.3.0 and 2.3.2 on aligned, assigned rows. */
final class RapidoModel {
    private static final double QUANT_PI = 1e-4;

    private RapidoModel() {}

    record Input(String block, double beta, double se, double frequency, double n) {}

    /** Both posterior arrays use the original row index. Only order contains surviving indices. */
    record Result(double sdY, double initialSdY, double[] initialPpi, double[] ppi, int[] order) {}

    private static final class Sum {
        private double value, correction;

        void add(double x) {
            double y = x - correction;
            double next = value + y;
            correction = (next - value) - y;
            value = next;
        }
    }

    private static void positive(double value, String field) throws IOException {
        if (!(value > 0 && Double.isFinite(value)))
            throw new IOException("Require finite positive " + field);
    }

    private static void proportion(double value, String field) throws IOException {
        if (!(value > 0 && value <= 1)) throw new IOException("Require " + field + " in (0,1]");
    }

    /** sd.prior.est uses only SE and sample size, once per unique SNPID. */
    static double prior(List<Input> unique, double h2, double pi) throws IOException {
        if (unique.isEmpty()) throw new IOException("Provide at least one unique SNP for prior estimation");
        proportion(h2, "heritability");
        proportion(pi, "pi_i");
        Sum information = new Sum();
        for (Input row : unique) {
            positive(row.n, "N");
            positive(row.se, "SE");
            double term = 1 / (row.n * (row.se * row.se));
            positive(term, "inverse N times SE squared for prior estimation");
            information.add(term);
        }
        double sd = Math.sqrt(h2 / (pi * information.value));
        positive(sd, "estimated prior SD");
        return sd;
    }

    static Result fit(List<Input> rows, boolean quant, double sdPrior, double pi, Double filter,
                      boolean recalc, List<String> warnings) throws IOException {
        if (rows.isEmpty()) throw new IOException("No usable variants. Check LD blocks and input exclusions");
        positive(sdPrior, "prior SD");
        proportion(pi, "pi_i");
        if (filter != null && !(Double.isFinite(filter) && filter >= 0))
            throw new IOException("Supply a finite nonnegative filter");
        if (quant) {
            // The published wrapper forwards sd.prior but leaves pi_i at the helper default.
            if (pi != QUANT_PI)
                warnings.add("RapidoPGS 2.3.x ignores custom pi_i in the quantitative posterior. "
                        + "The fit uses 1e-4. Check the prior before interpreting weights.");
            pi = QUANT_PI;
            warnings.add("Quantitative sdY is estimated across assigned variants with complete data from SE, ALT_FREQ and N. "
                    + "Check those inputs and the outcome scale.");
        }
        for (Input row : rows) {
            if (row.block == null || row.block.isBlank()) throw new IOException("Missing LD block");
            if (!Double.isFinite(row.beta)) throw new IOException("Require a finite BETA");
            positive(row.se, "SE");
            if (quant) {
                if (!Double.isNaN(row.n)) positive(row.n, "N");
                if (!(row.frequency >= 0 && row.frequency <= 1))
                    throw new IOException("Require ALT_FREQ in [0,1]");
            }
        }
        int[] order = IntStream.range(0, rows.size()).toArray();
        double firstScale = quant ? estimateSdY(rows, order) : Double.NaN;
        double[] first = posterior(rows, order, quant ? firstScale * sdPrior : sdPrior, pi, warnings);
        double scale = firstScale;
        double[] last;
        if (filter == null) {
            last = first.clone();
        } else {
            order = select(rows, first, filter, quant);
            if (order.length == 0)
                throw new IOException("No variant passed the strict PPI filter. Check the cutoff and input");
            if (recalc) {
                if (quant) scale = estimateSdY(rows, order);
                last = posterior(rows, order, quant ? scale * sdPrior : sdPrior, pi, warnings);
            } else {
                last = new double[rows.size()];
                Arrays.fill(last, Double.NaN);
                for (int i : order) last[i] = first[i];
            }
        }
        return new Result(scale, firstScale, first, last, order);
    }

    private static int[] select(List<Input> rows, double[] ppi, double filter, boolean quant) throws IOException {
        if (quant || filter < 1)
            return IntStream.range(0, rows.size()).filter(i -> ppi[i] > filter).toArray();
        if (filter != Math.rint(filter) || filter > rows.size())
            throw new IOException("The case-control top count must be an integer from 1 through " + rows.size());
        // Object sort is stable, preserving input order when absolute weights tie.
        Integer[] rank = IntStream.range(0, rows.size()).boxed().toArray(Integer[]::new);
        Arrays.sort(rank, (i, j) -> Double.compare(Math.abs(rows.get(j).beta * ppi[j]),
                                                  Math.abs(rows.get(i).beta * ppi[i])));
        int[] selected = new int[(int)filter];
        for (int i = 0; i < selected.length; i++) selected[i] = rank[i];
        return selected;
    }

    // Regress 2*N*f*(1-f) on 1/SE² through zero. Scale the predictor to avoid squaring huge precisions.
    private static double estimateSdY(List<Input> rows, int[] order) throws IOException {
        double minSe = Double.POSITIVE_INFINITY;
        for (int i : order) if (!Double.isNaN(rows.get(i).n)) minSe = Math.min(minSe, rows.get(i).se);
        if (!Double.isFinite(minSe)) throw new IOException("Supply at least one nonmissing N in each fit for sdY");
        Sum xy = new Sum(), xx = new Sum();
        for (int i : order) {
            Input row = rows.get(i);
            if (Double.isNaN(row.n)) continue;
            double ratio = minSe / row.se;
            double x = ratio * ratio;
            double y = 2 * row.n * row.frequency * (1 - row.frequency);
            xy.add(x * y);
            xx.add(x * x);
        }
        double sdY = minSe * Math.sqrt(xy.value / xx.value);
        positive(sdY, "estimated sdY. Check ALT_FREQ, N and SE");
        return sdY;
    }

    private static final class Block {
        double max; // log mass of the null model is zero
        final Sum mass = new Sum();
    }

    private static double[] posterior(List<Input> rows, int[] order, double sd, double pi,
                                      List<String> warnings) throws IOException {
        double priorVariance = sd * sd;
        positive(priorVariance, "scaled prior variance");
        double logPi = Math.log(pi);
        var blocks = new HashMap<String, Block>();
        double[] values = new double[rows.size()];
        Arrays.fill(values, Double.NaN);
        int rounded = 0;
        for (int i : order) {
            Input row = rows.get(i);
            double variance = row.se * row.se;
            positive(variance, "SE squared");
            double total = priorVariance + variance;
            positive(total, "total variance");
            double r = priorVariance / total;
            double z = row.beta / row.se;
            double logMass = .5 * (Math.log(1 - r) + r * (z * z)) + logPi;
            if (r == 1 && logMass == Double.NEGATIVE_INFINITY) {
                rounded++;
            } else if (!Double.isFinite(logMass)) {
                throw new IOException("Undefined Wakefield log mass. Check BETA, SE and prior SD");
            }
            values[i] = logMass;
            Block b = blocks.computeIfAbsent(row.block, key -> new Block());
            b.max = Math.max(b.max, logMass);
        }
        if (rounded > 0)
            warnings.add("Shrinkage rounded to one for " + rounded + " variants. The source formula gives "
                    + "zero posterior mass for them. Review SE and prior SD before interpreting these weights.");
        // The null has weight one in every block. Center all terms, including the null, before summing.
        for (Block b : blocks.values()) b.mass.add(Math.exp(-b.max));
        for (int i : order) {
            Block b = blocks.get(rows.get(i).block);
            values[i] = Math.exp(values[i] - b.max);
            b.mass.add(values[i]);
        }
        for (int i : order) values[i] /= blocks.get(rows.get(i).block).mass.value;
        return values;
    }
}
