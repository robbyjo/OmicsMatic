/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.DecimalFormat;
import java.text.DecimalFormatSymbols;
import java.util.Locale;

/**
 * Streaming counterpart of the deterministic emmax-kin calculations in beta-07Mar2010.
 * Source: Michigan EMMAX download, emmax-beta-src.tar.gz, emmax-kin.c
 * (SHA-256 7dbef8289683dc0db496432c6bf49892cd3e75de69c4d495191cf85a4c12b41e).
 */
final class EmmaxKinship {
    enum Method { BN, IBS }
    private final Method method;
    private final double[][] lower;
    private final long[][] omitted;
    private final double[][] scores = new double[4][4];
    long markers, monomorphic, uncalled, missingCalls;

    EmmaxKinship(int samples, Method method, boolean pairwise) throws IOException {
        this.method = method;
        long pairs = (long) samples * (samples + 1L) / 2;
        int bytesPerPair = pairwise ? 16 : 8;
        Runtime runtime = Runtime.getRuntime();
        long free = runtime.maxMemory() - (runtime.totalMemory() - runtime.freeMemory());
        if (pairs > free / bytesPerPair)
            throw new VariantScoreAnalysis.Unavailable("The sample matrix exceeds the available Java heap. "
                    + "Increase the JVM -Xmx limit for " + samples + " samples and " + pairs + " sample pairs");
        lower = new double[samples][];
        omitted = pairwise ? new long[samples][] : null;
        try {
            for (int i = 0; i < samples; i++) {
                lower[i] = new double[i + 1];
                if (pairwise) omitted[i] = new long[i + 1];
            }
        } catch (OutOfMemoryError insufficientHeap) {
            throw new VariantScoreAnalysis.Unavailable("Insufficient Java heap to allocate the kinship matrix. "
                    + "Increase JVM -Xmx for " + samples + " samples");
        }
    }

    /** The original compares atoi(chromosome) to zero and 22, including signed integer prefixes. */
    static boolean sourceAutosome(String chromosome) {
        int i = 0;
        boolean negative = chromosome.charAt(0) == '-';
        if (negative || chromosome.charAt(0) == '+') i++;
        int value = 0;
        while (i < chromosome.length()) {
            char c = chromosome.charAt(i++);
            if (c < '0' || c > '9') break;
            value = Math.min(23, 10 * value + c - '0');
        }
        return value != 0 && (negative || value <= 22);
    }

    void add(byte[] calls) {
        markers++;
        long allele2 = 0;
        int observed = 0;
        for (byte call : calls) {
            if (call != EmmaxTped.MISSING) {
                allele2 += call;
                observed++;
            }
        }
        missingCalls += calls.length - observed;
        if (observed == 0) uncalled++;
        else if (allele2 == 0 || allele2 == 2L * observed) monomorphic++;
        double mean = (double) allele2 / observed;
        if (method == Method.BN) {
            // The beta release keeps constant and all-missing loci in the final denominator,
            // even under -h, but does not update pair-specific omissions for them.
            if (allele2 == 0 || allele2 == 2L * observed) return;
            double denominator = 2 * mean * (1 - mean / 2);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    scores[i][j] = (i - mean) * (j - mean) / denominator;
        } else {
            // Average over missing diploid draws using the beta executable's IBS expression.
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) scores[i][j] = (2 - Math.abs(i - j)) / 2.0;
            scores[0][3] = scores[3][0] = (2 - mean) / 2;
            scores[1][3] = scores[3][1] = (1 + mean - 0.5 * mean * mean) / 2;
            scores[2][3] = scores[3][2] = mean / 2;
            scores[3][3] = (2 - 2 * mean * (1 - mean / 2) * (mean * mean / 4 - mean / 2 + 1)) / 2;
        }
        for (int i = 0; i < calls.length; i++) {
            double[] row = lower[i];
            double[] score = scores[calls[i]];
            if (omitted == null || observed == calls.length) {
                for (int j = 0; j <= i; j++) row[j] += score[calls[j]];
            } else {
                long[] excluded = omitted[i];
                for (int j = 0; j <= i; j++) {
                    if (calls[i] == EmmaxTped.MISSING || calls[j] == EmmaxTped.MISSING) excluded[j]++;
                    else row[j] += score[calls[j]];
                }
            }
        }
    }

    /** Write a stock-readable, unlabeled symmetric matrix and count undefined cells. */
    long write(Path file, int digits) throws IOException {
        var format = new DecimalFormat("0", DecimalFormatSymbols.getInstance(Locale.ROOT));
        format.setGroupingUsed(false);
        format.setMinimumFractionDigits(digits);
        format.setMaximumFractionDigits(digits);
        long undefined = 0;
        try (var writer = Files.newBufferedWriter(file)) {
            for (int i = 0; i < lower.length; i++) {
                for (int j = 0; j < lower.length; j++) {
                    int hi = Math.max(i,j), lo = Math.min(i,j);
                    long denominator = markers - (omitted == null ? 0 : omitted[hi][lo]);
                    double value = lower[hi][lo] / denominator;
                    if (j > 0) writer.write('\t');
                    if (Double.isNaN(value)) { writer.write("nan"); undefined++; }
                    else writer.write(format.format(value));
                }
                writer.write('\n');
            }
        }
        return undefined;
    }
}
