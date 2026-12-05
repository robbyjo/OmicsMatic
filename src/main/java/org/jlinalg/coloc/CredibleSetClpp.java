/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.coloc;

import java.math.BigDecimal;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** P181's sum of posterior products for pairs of supplied credible sets. */
public final class CredibleSetClpp {
    private CredibleSetClpp() { }

    public static final BigDecimal STUDY_THRESHOLD = new BigDecimal("0.01");

    /** xQTL tissue/phenotype/set or FinnGen trait/region/set. */
    public record Signal(String dataset, String feature, String setId) {
        public Signal {
            if (dataset == null || dataset.isBlank() || feature == null || feature.isBlank()
                    || setId == null || setId.isBlank())
                throw new IllegalArgumentException("Missing credible-set identity");
        }
    }

    /** Only the literal 'chr' prefix is harmonized, as in the original study. */
    public record Variant(String chromosome, long position, String reference, String alternate) {
        public Variant {
            if (chromosome != null && chromosome.startsWith("chr"))
                chromosome = chromosome.substring(3);
            if (chromosome == null || chromosome.isBlank() || position < 1
                    || reference == null || reference.isBlank() || alternate == null || alternate.isBlank())
                throw new IllegalArgumentException("Expected chromosome, positive position and ordered REF/ALT");
        }
    }

    /** One side of an allele-specific join. A variant may belong to several independent sets. */
    public static final class Memberships {
        private final Map<Variant, Map<Signal, BigDecimal>> byVariant = new HashMap<>();

        public void add(Signal signal, Variant variant, BigDecimal pip) {
            if (signal == null || variant == null || pip == null || pip.signum() < 0 || pip.compareTo(BigDecimal.ONE) > 0)
                throw new IllegalArgumentException("Expected a signal, variant and probability in [0,1]");
            Map<Signal, BigDecimal> probabilities = byVariant.computeIfAbsent(variant, key -> new HashMap<>());
            if (probabilities.putIfAbsent(signal, pip) != null)
                throw new IllegalArgumentException("Duplicate variant within credible set " + signal + ": " + variant);
        }
    }

    public record Result(Signal xqtl, Signal finngen, long sharedVariants, BigDecimal clpp) {
        public boolean passesStudyThreshold() {
            return clpp.compareTo(STUDY_THRESHOLD) > 0;
        }
    }

    private record Pair(Signal xqtl, Signal finngen) { }
    private static final class Sum {
        long shared;
        BigDecimal probability = BigDecimal.ZERO;
    }

    /** Match all four variant fields and report every set pair sharing at least one member. */
    public static List<Result> compare(Memberships xqtl, Memberships finngen) {
        Map<Pair, Sum> sums = new HashMap<>();
        for (var variant : xqtl.byVariant.entrySet()) {
            var matches = finngen.byVariant.get(variant.getKey());
            if (matches == null) continue;
            for (var left : variant.getValue().entrySet()) {
                for (var right : matches.entrySet()) {
                    var pair = new Pair(left.getKey(), right.getKey());
                    var sum = sums.computeIfAbsent(pair, key -> new Sum());
                    sum.probability = sum.probability.add(left.getValue().multiply(right.getValue()));
                    sum.shared++;
                }
            }
        }
        List<Result> result = new ArrayList<>(sums.size());
        sums.forEach((pair, sum) -> result.add(new Result(pair.xqtl(), pair.finngen(), sum.shared, sum.probability)));
        Comparator<Signal> signals = Comparator.comparing(Signal::dataset)
                .thenComparing(Signal::feature).thenComparing(Signal::setId);
        result.sort(Comparator.comparing(Result::clpp).reversed()
                .thenComparing(Result::xqtl, signals).thenComparing(Result::finngen, signals));
        return List.copyOf(result);
    }
}
