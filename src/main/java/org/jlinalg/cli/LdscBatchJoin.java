/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.Collections;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

/** Aligns the second trait to the first. Reference alleles check compatibility only. */
final class LdscBatchJoin {
    record Result(double[] z1, double[] z2, double[] ld, double[] weights, double[] n1, double[] n2,
                  Map<String,Integer> counts, String alignedSha256) { }

    private enum Decision {
        MISSING_BOTH, MISSING_LEFT, MISSING_RIGHT, INVALID, AMBIGUOUS, MISMATCH,
        REFERENCE_MISMATCH, CHI_SQUARE_EXCLUDED,
        MATCHED(1), SWAPPED(-1), COMPLEMENT(1), SWAPPED_COMPLEMENT(-1);

        final String key = name().toLowerCase(Locale.ROOT);
        final byte sign;
        Decision() { this(0); }
        Decision(int sign) { this.sign = (byte) sign; }
    }

    private static final String[] ALLELES = {".", "AA", "AC", "AG", "AT", "CA", "CC", "CG", "CT",
            "GA", "GC", "GG", "GT", "TA", "TC", "TG", "TT"};

    static final class NonfiniteProduct extends IOException {
        private static final long serialVersionUID = 1L;
        NonfiniteProduct(String snp) { super("Nonfinite LDSC chi-square product for " + snp + ". Check both Z scores."); }
    }

    private LdscBatchJoin() { }

    /** The caller owns the audit writer. Every reference row contributes to exactly one count. */
    static Result join(LdscBatchTables.Reference ref, LdscBatchTables.Trait first, LdscBatchTables.Trait second,
                       Double chiMax, BufferedWriter audit) throws IOException {
        int size = ref.snps().length;
        if (ref.ld().length != size || ref.weights().length != size || ref.alleles().length != size
                || !aligned(first, size) || !aligned(second, size))
            throw new IOException("LDSC trait and reference lengths differ. Supply reference-ordered arrays.");
        double limit = chiMax == null ? 0 : chiMax * chiMax;
        if (chiMax != null && (!(chiMax > 0) || !(limit > 0) || !Double.isFinite(limit)))
            throw new IOException("Supply a positive LDSC chi-square cutoff with a finite positive square.");

        if (audit != null)
            audit.write("snp\treference_alleles\tleft_snp\tleft_alleles\tleft_z\tright_snp\tright_alleles\tright_z"
                    + "\treason\tz2_sign\tz1\tz2\n");
        Decision[] decisions = Decision.values();
        int[] totals = new int[decisions.length];
        byte[] signs = new byte[size];
        int kept = 0;
        for (int i = 0; i < size; i++) {
            String snp = ref.snps()[i];
            int left = first.alleles()[i], right = second.alleles()[i], reference = ref.alleles()[i];
            double z1 = first.z()[i], z2 = second.z()[i];
            Decision reason = classify(left, right, reference);
            if (reason.sign != 0) {
                if (!Double.isFinite(z1) || !Double.isFinite(z2) || !Double.isFinite(ref.ld()[i])
                        || !Double.isFinite(ref.weights()[i]) || !positive(first.n()[i]) || !positive(second.n()[i]))
                    throw new IOException("LDSC requires finite Z and LD values and positive finite N for " + snp);
                if (chiMax != null) {
                    // CBIIT/ldsc sumstats.py _rg uses a strict product mask on the two chi-squares.
                    double product = (z1 * z1) * (z2 * z2);
                    if (!Double.isFinite(product))
                        throw new NonfiniteProduct(snp);
                    if (!(product < limit)) reason = Decision.CHI_SQUARE_EXCLUDED;
                }
            }
            totals[reason.ordinal()]++;
            signs[i] = reason.sign;
            if (reason.sign != 0) kept++;
            if (audit != null) writeAudit(audit, snp, reference, left, right, z1, z2, reason);
        }
        var counts = new LinkedHashMap<String,Integer>();
        for (Decision decision : decisions) counts.put(decision.key, totals[decision.ordinal()]);

        double[] z1 = new double[kept], z2 = new double[kept], ld = new double[kept], weights = new double[kept];
        double[] n1 = new double[kept], n2 = new double[kept];
        MessageDigest sha;
        try { sha = MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException e) { throw new IOException("LDSC alignment needs SHA-256", e); }
        // Frame each retained row as big-endian uint32 ID byte count, UTF-8 ID, then six big-endian doubles.
        var frame = ByteBuffer.allocate(6 * Double.BYTES);
        for (int i = 0, k = 0; i < size; i++) {
            if (signs[i] == 0) continue;
            z1[k] = first.z()[i];
            z2[k] = signs[i] * second.z()[i];
            ld[k] = ref.ld()[i];
            weights[k] = ref.weights()[i];
            n1[k] = first.n()[i];
            n2[k] = second.n()[i];
            byte[] id = ref.snps()[i].getBytes(StandardCharsets.UTF_8);
            frame.clear().putInt(id.length).flip();
            sha.update(frame);
            sha.update(id);
            frame.clear().putDouble(z1[k]).putDouble(z2[k]).putDouble(ld[k]).putDouble(weights[k])
                    .putDouble(n1[k]).putDouble(n2[k]).flip();
            sha.update(frame);
            k++;
        }
        return new Result(z1, z2, ld, weights, n1, n2, Collections.unmodifiableMap(counts),
                HexFormat.of().formatHex(sha.digest()));
    }

    private static boolean aligned(LdscBatchTables.Trait trait, int size) {
        return trait.z().length == size && trait.n().length == size && trait.alleles().length == size;
    }

    private static boolean positive(double value) { return value > 0 && Double.isFinite(value); }

    private static Decision classify(int left, int right, int reference) {
        if (left == 0) return right == 0 ? Decision.MISSING_BOTH : Decision.MISSING_LEFT;
        if (right == 0) return Decision.MISSING_RIGHT;
        if (invalid(left) || invalid(right)) return Decision.INVALID;
        if (ambiguous(left) || ambiguous(right)) return Decision.AMBIGUOUS;
        Decision outcome = orientation(left, right);
        if (outcome == Decision.MISMATCH) return outcome;
        if (reference != 0 && (invalid(reference) || ambiguous(reference)
                || orientation(left, reference) == Decision.MISMATCH)) return Decision.REFERENCE_MISMATCH;
        return outcome;
    }

    private static boolean invalid(int code) {
        return code < 1 || code > 16 || (code - 1) / 4 == (code - 1) % 4;
    }

    private static boolean ambiguous(int code) {
        return (code - 1) / 4 + (code - 1) % 4 == 3;
    }

    // For 1 + 4*a + b, complementing both bases maps the code to 17 - code.
    private static Decision orientation(int left, int right) {
        if (right == left) return Decision.MATCHED;
        int swapped = 1 + 4 * ((left - 1) % 4) + (left - 1) / 4;
        if (right == swapped) return Decision.SWAPPED;
        if (right == 17 - left) return Decision.COMPLEMENT;
        if (right == 17 - swapped) return Decision.SWAPPED_COMPLEMENT;
        return Decision.MISMATCH;
    }

    private static String label(int code) {
        return code >= 0 && code < ALLELES.length ? ALLELES[code] : "INVALID";
    }

    private static void writeAudit(BufferedWriter out, String snp, int ref, int left, int right,
                                   double z1, double z2, Decision reason) throws IOException {
        out.write(snp); out.write('\t'); out.write(label(ref));
        out.write('\t'); out.write(left == 0 ? "." : snp);
        out.write('\t'); out.write(label(left));
        out.write('\t'); out.write(left == 0 ? "." : Double.toString(z1));
        out.write('\t'); out.write(right == 0 ? "." : snp);
        out.write('\t'); out.write(label(right));
        out.write('\t'); out.write(right == 0 ? "." : Double.toString(z2));
        out.write('\t'); out.write(reason.key);
        if (reason.sign == 0) out.write("\t.\t.\t.\n");
        else {
            out.write(reason.sign > 0 ? "\t1\t" : "\t-1\t");
            out.write(Double.toString(z1)); out.write('\t');
            out.write(Double.toString(reason.sign * z2)); out.write('\n');
        }
    }
}
