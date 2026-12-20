/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.*;
import java.nio.file.*;
import java.util.List;
import java.util.Locale;

/** Aggregate expired SNP pairs in report order, as in deCODE read_haps 763b74e. */
final class ReadHapsSummary {
    private static final String HEADER = "SNP_PAIRS\tERROR_PAIRS\tDOUBLE_ERROR_PAIR_COUNT\tDOUBLE_ERROR_FRACTION"
            + "\tREL_ERROR_FRACTION\tNONSENSE_FRACTION\tPASS_FAIL\tREASON\n";
    private int pairs, mixed, doubled, other;
    private long tail;
    private float errors;

    void add(ReadHapsPairs.Pair row) {
        if (!row.included()) {
            tail++;
            return;
        }
        int p = row.parity(), n = row.nonparity(), e = row.error();
        int total = Math.addExact(Math.addExact(p,n),e);
        if (p<0 || n<0 || e<0 || total==0) throw new IllegalArgumentException("Invalid marker-pair counts");
        pairs = Math.incrementExact(pairs);
        if (p>0 && n>0) mixed++;
        if (p>1 && n>1) doubled++;
        if (e>0) other++;
        // The reference accumulates double-precision terms into a single-precision sum.
        errors = (float)(errors + (double)e / total);
    }

    int included() { return pairs; }
    long tail() { return tail; }

    void study(Path report, String value, List<String> warnings) throws IOException {
        if (!value.matches("[0-9]{1,3}(\\.[0-9]+)?"))
            throw new IOException("Supply --freemix-percent as a percentage from 0 to 100, e.g. 1.3");
        BigDecimal percent = new BigDecimal(value);
        if (percent.compareTo(BigDecimal.valueOf(100))>0)
            throw new IOException("Check --freemix-percent (0 to 100)");
        int one = percent.compareTo(BigDecimal.ONE);
        String status;
        if (one<0) status = "BELOW_1_PERCENT";
        else if (one==0) {
            status = "REVIEW_BOUNDARY";
            warnings.add("REVIEW. At exactly 1% FREEMIX the study overview and main methods differ on inclusion.");
        } else if (percent.compareTo(BigDecimal.valueOf(5))>=0) status = "HIGH_FREEMIX";
        else if (pairs==0) status = "NO_RESULT";
        else status = 500L*doubled < pairs ? "BELOW_0.2_PERCENT" : "AT_OR_ABOVE_0.2_PERCENT";
        Files.writeString(report, "freemix_percent\tdouble_error_pairs\tincluded_pairs\tR047_contamination_check\n"
                + value + "\t" + doubled + "\t" + pairs + "\t" + status + "\n", StandardOpenOption.CREATE_NEW);
        warnings.add("R047. " + status + ". The study's contamination check alone cannot establish sample eligibility."
                + " Review coverage, identity and upstream QC separately.");
    }

    String write(Path path, int minimum, float limit, List<String> warnings) throws IOException {
        float fraction = (float)((double)doubled / pairs);
        float relative = (float)((double)errors / pairs);
        float nonsense = (float)((double)other / pairs);
        // Preserve the original branch even for 0/0. The enclosing status disallows interpretation.
        String reason = fraction < limit ? (pairs > minimum ? "-" : "READ_PAIR_COUNT") : "CONTAMINATION";
        String verdict = reason.equals("-") ? "PASS" : "FAIL";
        Files.writeString(path, HEADER + pairs + "\t" + mixed + "\t" + doubled + "\t" + display(fraction)
                + "\t" + display(relative) + "\t" + display(nonsense) + "\t" + verdict + "\t" + reason + "\n",
                StandardOpenOption.CREATE_NEW);
        if (tail>0) warnings.add("TAIL. The original algorithm omits " + tail
                + " unexpired marker pairs at chromosome ends from its summary. See included=false in pairs.tsv.");
        if (pairs==0) {
            warnings.add(0,"NO_RESULT. No marker pairs entered the denominator. Disregard the upstream FAIL CONTAMINATION"
                    + " row produced by undefined fractions. Check coverage, alignment filters, chromosome names,"
                    + " marker overlap and tail rows.");
            return "no_result";
        }
        if (reason.equals("READ_PAIR_COUNT"))
            warnings.add(0,"QC FAIL. READ_PAIR_COUNT. Only " + pairs + " pairs entered the summary. More than "
                    + minimum + " are required. Check coverage and the marker panel.");
        if (reason.equals("CONTAMINATION"))
            warnings.add(0,"QC FAIL. CONTAMINATION. The double-error fraction reached the configured limit."
                    + " Review marker quality, depth and independent measurements before excluding a sample.");
        return "completed";
    }

    // Six significant digits with the original defaultfloat notation and rounding.
    static String display(float value) {
        if (Float.isNaN(value)) return "NaN";
        if (value==0) return "0";
        var rounded = new BigDecimal((double)value, new MathContext(6,RoundingMode.HALF_EVEN)).stripTrailingZeros();
        int power = rounded.precision() - rounded.scale() - 1;
        if (power>=-4 && power<6) return rounded.toPlainString();
        return rounded.scaleByPowerOfTen(-power).toPlainString() + String.format(Locale.ROOT,"e%+03d",power);
    }
}
