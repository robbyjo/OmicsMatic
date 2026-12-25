/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.util.Map;
import org.jlinalg.cli.PlinkQcPipeline.Settings;
import org.jlinalg.cli.PlinkQcReports.Frequency;
import org.jlinalg.cli.PlinkQcReports.Missing;

/** Native-only, independently selectable missingness, MAF and HWE bounds. */
final class PlinkQcThresholds {
    private final Settings settings;
    private final UpperBound maximumMaf, sampleMissing, variantMissing;

    private record UpperBound(boolean strict, BigDecimal limit) {
        boolean accepts(long numerator, long denominator) {
            int cmp = BigDecimal.valueOf(numerator).compareTo(limit.multiply(BigDecimal.valueOf(denominator)));
            return strict ? cmp < 0 : cmp <= 0;
        }

        String operator() { return strict ? "lt" : "le"; }
    }
    private final boolean strictMaf, strictHwe;
    private final BigDecimal maf, hwe;

    PlinkQcThresholds(Settings settings, Map<String,String> options) {
        this.settings = settings;
        strictMaf = strict(options, "maf-comparison", true);
        strictHwe = strict(options, "hwe-comparison", true);
        maf = options.containsKey("maf-comparison") || options.containsKey("maximum-maf")
                ? decimal(options, "minimum-maf", new BigDecimal("0.5")) : null;
        hwe = options.containsKey("hwe-comparison") ? decimal(options, "hwe-p", BigDecimal.ONE) : null;
        maximumMaf = upper(options, "maximum-maf-comparison", "maximum-maf", new BigDecimal("0.5"));
        sampleMissing = upper(options, "sample-missing-comparison", "maximum-sample-missing", BigDecimal.ONE);
        variantMissing = upper(options, "variant-missing-comparison", "maximum-variant-missing", BigDecimal.ONE);
        if (maximumMaf != null && maximumMaf.limit().compareTo(maf) < 0)
            throw new IllegalArgumentException("--maximum-maf must be at least --minimum-maf");
    }

    private UpperBound upper(Map<String,String> options, String key, String value, BigDecimal max) {
        if (!options.containsKey(key) && !(value.equals("maximum-maf") && options.containsKey(value))) return null;
        if (!options.containsKey(value))
            throw new IllegalArgumentException("--" + key + " requires --" + value);
        if (!settings.engine().equals("native"))
            throw new IllegalArgumentException("--" + value + " comparison requires --engine native");
        return new UpperBound(strict(options, key, false), decimal(options, value, max));
    }

    private boolean strict(Map<String,String> options, String key, boolean lower) {
        if (!options.containsKey(key)) return false;
        if (!settings.engine().equals("native"))
            throw new IllegalArgumentException("--" + key + " requires --engine native");
        String inclusive = lower ? "ge" : "le", exclusive = lower ? "gt" : "lt";
        if (inclusive.equals(options.get(key))) return false;
        if (exclusive.equals(options.get(key))) return true;
        throw new IllegalArgumentException("--" + key + " must be " + inclusive + " or " + exclusive);
    }

    private static BigDecimal decimal(Map<String,String> options, String value, BigDecimal max) {
        String text = options.get(value);
        try {
            if (text != null && text.length() <= 128) {
                BigDecimal x = new BigDecimal(text);
                if (x.scale() >= -400 && x.scale() <= 400 && x.signum() >= 0 && x.compareTo(max) <= 0)
                    return x;
            }
        } catch (NumberFormatException ignored) {
            // Reject double-only syntax and unbounded exponents before any multiplication.
        }
        throw new IllegalArgumentException("Check --" + value
                + " range. Explicit comparisons require a decimal of at most 128 characters and scale -400 to 400");
    }

    void describe(Map<String,Object> session) {
        session.put("sample_missing_comparison", sampleMissing == null ? "le" : sampleMissing.operator());
        session.put("variant_missing_comparison", variantMissing == null ? "le" : variantMissing.operator());
        session.put("maximum_maf_comparison", maximumMaf == null ? "off" : maximumMaf.operator());
        session.put("maf_comparison", strictMaf ? "gt" : "ge");
        session.put("maf_arithmetic", maf == null ? "binary64" : "counts vs decimal");
        if (!settings.hweMode().equals("off")) {
            session.put("hwe_comparison", strictHwe ? "gt" : "ge");
            session.put("hwe_arithmetic", hwe == null ? "binary64 or log P"
                    : settings.hweK() == 0 ? "log P with exact conditional weights near cutoff" : "scaled log P");
        }
    }

    boolean passSample(Missing count) {
        return sampleMissing == null ? count.fraction() <= settings.mind()
                : sampleMissing.accepts(count.missing(), count.opportunities());
    }

    boolean passVariant(Missing count) {
        return variantMissing == null ? count.fraction() <= settings.geno()
                : variantMissing.accepts(count.missing(), count.opportunities());
    }

    boolean passFrequency(Frequency freq) {
        if (freq.minorCount() < settings.mac()) return false;
        if (maf == null) return settings.maf() == 0 || freq.minorFrequency() >= settings.maf();
        if (freq.observations() == 0) return maximumMaf == null && !strictMaf && maf.signum() == 0;
        if (maximumMaf != null && !maximumMaf.accepts(freq.minorCount(), freq.observations())) return false;
        int cmp = BigDecimal.valueOf(freq.minorCount()).compareTo(maf.multiply(BigDecimal.valueOf(freq.observations())));
        return strictMaf ? cmp > 0 : cmp >= 0;
    }

    boolean passHwe(String marker, int aa, int ab, int bb, PlinkQcHwe.Result result, double logThreshold) throws IOException {
        if (hwe == null)
            return settings.hweK() == 0 && result.p() >= Double.MIN_NORMAL
                    ? result.p() >= settings.hweP() : result.logP() >= logThreshold;
        if (settings.hweK() != 0) return strictHwe ? result.logP() > logThreshold : result.logP() >= logThreshold;
        // The logarithmic calculation can put a true tie on either side of a cutoff.
        // The guard triggers a recomputation only. It never treats two p-values as equal.
        double delta = result.logP() - logThreshold;
        if (Math.abs(delta) > 1e-10 && settings.hweP() >= Double.MIN_NORMAL) return delta > 0;
        if (settings.hweP() < Double.MIN_NORMAL && Math.abs(delta) > 1) return delta > 0;
        long n = (long) aa + ab + bb;
        long rare = 2L * Math.min(aa, bb) + ab;
        if (rare > 4096)
            throw new IOException("Marker " + marker + " HWE P is too close to the cutoff for a reliable comparison with "
                    + rare + " minor alleles. Verify this marker independently before filtering. No genotypes published.");
        int cmp = compareConditional(n, (int) rare, ab, settings.hweMode().equals("midp"), hwe);
        return strictHwe ? cmp > 0 : cmp >= 0;
    }

    // Among 2n allele slots, count assignments with h heterozygotes and (rare-h)/2
    // rare homozygotes. Double the weights to represent half of every mid-P tie.
    private static int compareConditional(long n, int rare, int observed, boolean midp, BigDecimal cutoff) {
        int first = rare & 1;
        BigInteger weight = assignments(n, rare, first);
        BigInteger target = observed == first ? weight : assignments(n, rare, observed);
        BigInteger total = BigInteger.ZERO, tail = BigInteger.ZERO;
        for (int h = first; ; h += 2) {
            total = total.add(weight);
            int order = weight.compareTo(target);
            if (order <= 0) tail = tail.add(midp && order == 0 ? weight : weight.shiftLeft(1));
            if (h == rare) break;
            weight = weight.multiply(BigInteger.valueOf((rare - h) * (2 * n - rare - h)))
                    .divide(BigInteger.valueOf((h + 1L) * (h + 2L)));
        }
        return new BigDecimal(tail).compareTo(cutoff.multiply(new BigDecimal(total.shiftLeft(1))));
    }

    private static BigInteger assignments(long n, int rare, int h) {
        return choose(n, h).shiftLeft(h).multiply(choose(n - h, (rare - h) / 2));
    }

    private static BigInteger choose(long n, int k) {
        BigInteger value = BigInteger.ONE;
        for (int i = 1; i <= k; i++)
            value = value.multiply(BigInteger.valueOf(n - i + 1)).divide(BigInteger.valueOf(i));
        return value;
    }
}
