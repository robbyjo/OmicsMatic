/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.*;
import jdistlib.Normal;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Conditional coefficient tests and supplied enrichment contrasts have different nulls. */
final class LdscAnnotations {
    private LdscAnnotations() {}

    static final String HELP = """
        ldsc-tools annotations (--input TSV | --models TSV) --test coefficient|z|coefficient-p|enrichment
          --correction bh|bonferroni [--alpha 0.05] --out NEW_DIR
        Supply family, family_size, trait and annotation columns for every planned test.
        --input adds coefficient and coefficient_se, coefficient_z,
        coefficient_p or enrichment_p respectively. Use --input for reported coefficient P.
        --models adds format (native or ldsc) and path to a tab-separated model result.
        Coefficient and z use the positive normal tail. Other modes adjust the supplied P.
        Compare adjusted P < alpha within each complete family. Log columns use natural logs.
        SKIP3: restore missing files. FAIL2: check all rows, names, test and family sizes.
        Read WARNINGS.md and retry in a new directory. See docs/literature/ldsc-annotations.md.
        """;

    record Key(String family, String trait, String annotation) {}
    record Value(double z, double p, double logP) {
        static Value normal(double z) throws IOException {
            double lp = Normal.cumulative(-z, 0, 1, true, true);
            if (!Double.isFinite(z) || !Double.isFinite(lp) || lp > 0)
                throw new IOException("Coefficient z or normal log P exceeds numeric capacity");
            return new Value(z, Math.exp(lp), lp);
        }
    }
    private record Adjusted(double p, double logP) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println(HELP);
            return 0;
        }
        Map<String,String> opts;
        try {
            opts = options(args, Set.of("input","models","test","correction","alpha","out"));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ldsc-tools annotations --help.");
            return 2;
        }
        return execute("ldsc-tools", "annotations", opts, out, err, (dir, manifest, warnings) -> {
            String test = required(opts, "test"), correction = required(opts, "correction");
            if (!Set.of("coefficient","z","coefficient-p","enrichment").contains(test))
                throw new IOException("Choose --test coefficient, z, coefficient-p or enrichment");
            if (!Set.of("bh","bonferroni").contains(correction))
                throw new IOException("Choose --correction bh or bonferroni");
            double alpha = number(opts, "alpha", 0.05);
            if (!(alpha > 0 && alpha < 1)) throw new IOException("Require 0 < alpha < 1");
            var data = LdscAnnotationInput.read(opts, test);
            Map<String,List<Key>> families = new LinkedHashMap<>();
            for (Key k : data.values().keySet())
                families.computeIfAbsent(k.family(), ignored -> new ArrayList<>()).add(k);

            Map<Key,Adjusted> adjusted = new HashMap<>();
            try (var summary = output(dir,"families.tsv","family","family_size","test","correction","alpha","significant")) {
                for (var entry : families.entrySet()) {
                    List<Key> keys = entry.getValue();
                    adjust(keys, data.values(), correction.equals("bh"), adjusted);
                    long hits = keys.stream().filter(k -> adjusted.get(k).p() < alpha).count();
                    summary.printRecord(entry.getKey(), keys.size(), test, correction, alpha, hits);
                }
            }
            int underflow = 0;
            try (var table = output(dir,"tests.tsv","family","family_size","trait","annotation","test",
                    "correction","alpha","z","p","log_p","adjusted_p","log_adjusted_p","significant")) {
                for (var entry : data.values().entrySet()) {
                    Key k = entry.getKey();
                    Value v = entry.getValue();
                    Adjusted a = adjusted.get(k);
                    if (v.p() == 0 || a.p() == 0) underflow++;
                    table.printRecord(k.family(), families.get(k.family()).size(), k.trait(), k.annotation(),
                            test, correction, alpha, Double.isNaN(v.z()) ? "NA" : v.z(),
                            v.p(), v.logP(), a.p(), a.logP(), a.p() < alpha);
                }
            }
            if (underflow > 0)
                warnings.add("WARNING. " + underflow + " rows have probability underflow. Use log_p and log_adjusted_p. A displayed zero is not an exact zero.");
            data.verify(manifest);
            manifest.put("test", test);
            manifest.put("correction", correction);
            manifest.put("alpha", alpha);
            manifest.put("families", families.size());
            manifest.put("hypotheses", data.values().size());
        });
    }

    // Descending BH step-up minima give tied hypotheses the same adjustment.
    // Keep the log path for underflow and avoid exp(log(p)) at strict decimal cutoffs.
    private static void adjust(List<Key> keys, Map<Key,Value> values, boolean bh, Map<Key,Adjusted> result) {
        keys.sort(Comparator.comparingDouble((Key k) -> values.get(k).logP())
                .thenComparingDouble(k -> values.get(k).p()));
        double logM = Math.log(keys.size());
        BigDecimal m = BigDecimal.valueOf(keys.size());
        Adjusted best = new Adjusted(1, 0);
        for (int i = keys.size() - 1; i >= 0; i--) {
            Key key = keys.get(i);
            Value v = values.get(key);
            int rank = bh ? i + 1 : 1;
            double lp = Math.min(0, v.logP() + (logM - Math.log(rank)));
            double p = v.p() < Double.MIN_NORMAL ? Math.exp(lp)
                    : Math.min(1, BigDecimal.valueOf(v.p()).multiply(m)
                        .divide(BigDecimal.valueOf(rank), MathContext.DECIMAL128).doubleValue());
            if (!bh || p < best.p() || (p == best.p() && lp < best.logP()))
                best = new Adjusted(p, lp);
            result.put(key, best);
        }
    }
}
