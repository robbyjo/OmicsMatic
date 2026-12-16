/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

final class SemopyBootstrap {
    private SemopyBootstrap() {}

    static void run(Map<String, String> options, SemopyPaths.Graph graph, double[][] raw,
                    List<int[]> paths, Path work, List<String> warnings) throws IOException {
        if (!options.containsKey("bootstrap") && !options.containsKey("seed")) return;
        if (!options.containsKey("bootstrap") || !options.containsKey("seed"))
            throw new IOException("Supply both --bootstrap REPLICATES and --seed LONG for case resampling.");
        int count;
        long seed;
        try {
            count = Integer.parseInt(options.get("bootstrap"));
            seed = Long.parseLong(options.get("seed"));
        } catch (NumberFormatException ex) {
            throw new IOException("Use integer values for --bootstrap and --seed.", ex);
        }
        if (count < 2) throw new IOException("At least two bootstrap replicates are required.");
        var point = SemopyRecursive.effectEstimates(graph, raw, paths);
        long cellCount = (long) count * point.size();
        Runtime runtime = Runtime.getRuntime();
        long available = runtime.maxMemory() - (runtime.totalMemory() - runtime.freeMemory());
        if (cellCount > available / (3L * Double.BYTES))
            throw new IOException("The requested bootstrap distributions exceed available heap. "
                    + "Increase the Java heap or reduce the number of replicates or effects.");

        var draws = new LinkedHashMap<SemopyRecursive.Effect, double[]>();
        for (var key : point.keySet()) draws.put(key, new double[count]);
        Random random = new Random(seed);
        double[][] sample = new double[raw.length][];
        for (int b = 0; b < count; b++) {
            for (int i = 0; i < sample.length; i++) sample[i] = raw[random.nextInt(raw.length)];
            try {
                var effects = SemopyRecursive.effectEstimates(graph, sample, paths);
                if (!effects.keySet().equals(draws.keySet()))
                    throw new IOException("The resample produced a different set of effects.");
                for (var entry : effects.entrySet()) {
                    double estimate = entry.getValue();
                    if (!Double.isFinite(estimate)) throw new IOException("Nonfinite resampled effect " + entry.getKey());
                    draws.get(entry.getKey())[b] = estimate;
                }
            } catch (IOException e) {
                throw new IOException("Bootstrap replicate " + (b + 1) + " of " + count + " failed for seed " + seed
                        + ". All bootstrap intervals are withheld. Check model rank and sampling units. " + e.getMessage(), e);
            }
        }
        try (var writer = Files.newBufferedWriter(work.resolve("bootstrap.tsv"))) {
            writer.write("source\ttarget\teffect\tpath\testimate\treplicates\tseed\tci_lower_95\tci_upper_95"
                    + "\tdraws_le_zero\tdraws_ge_zero\ttwo_sided_sign_fraction\n");
            for (var entry : draws.entrySet()) {
                var key = entry.getKey();
                double[] values = entry.getValue();
                int le = 0, ge = 0;
                for (double value : values) {
                    if (value <= 0) le++;
                    if (value >= 0) ge++;
                }
                Arrays.sort(values);
                double tail = Math.min(1.0, 2.0 * Math.min(le, ge) / count);
                writer.write(String.join("\t", key.source(), key.target(), key.effect(), key.path(),
                        Double.toString(point.get(key)), Integer.toString(count), Long.toString(seed),
                        Double.toString(quantile(values, 0.025)), Double.toString(quantile(values, 0.975)),
                        Integer.toString(le), Integer.toString(ge), Double.toString(tail)));
                writer.newLine();
            }
        }
        if (count < 1000) warnings.add("Only " + count + " case resamples were used. Tail estimates have coarse resolution.");
        warnings.add("Case bootstrap assumes independent rows. Intervals use 2.5% and 97.5% linearly interpolated "
                + "percentiles. The two-sided sign fraction doubles the smaller inclusive tail proportion and caps it "
                + "at one. A zero fraction means no sampled draw entered one tail.");
    }

    private static double quantile(double[] sorted, double probability) {
        double index = probability * (sorted.length - 1);
        int lower = (int) Math.floor(index), upper = (int) Math.ceil(index);
        double fraction = index - lower;
        return (1.0 - fraction) * sorted[lower] + fraction * sorted[upper];
    }
}
