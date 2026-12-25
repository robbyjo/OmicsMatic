/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.HashSet;
import java.util.regex.Pattern;

/** Decode selected VCF samples to BED hard calls with ALT as BIM A1. */
final class PlinkImportCalls {
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.]*");
    private static final int ALT = 0, MISSING = 1, HET = 2, REF = 3;

    private final String halfCall;
    private final int minDp, maxDp, minGq;
    private int fields, dp, gq;
    private long masked, halfCalls, phased;

    PlinkImportCalls(String halfCall, int minDp, int maxDp, int minGq) {
        if (!"error".equals(halfCall) && !"missing".equals(halfCall)
                && !"reference".equals(halfCall) && !"haploid".equals(halfCall))
            throw new IllegalArgumentException("Choose error, missing, reference or haploid for VCF half-calls");
        if (minDp < -1 || maxDp < -1 || minGq < -1 || (maxDp >= 0 && minDp > maxDp))
            throw new IllegalArgumentException("Use nonnegative DP/GQ limits or -1 to disable. Minimum DP must not exceed maximum DP");
        this.halfCall = halfCall;
        this.minDp = minDp;
        this.maxDp = maxDp;
        this.minGq = minGq;
    }

    void format(String format) throws IOException {
        fields = 0;
        dp = gq = -1;
        if (format == null || !(format.equals("GT") || format.startsWith("GT:")))
            throw new IOException("VCF FORMAT must begin with GT");
        String[] keys = format.split(":", -1);
        var seen = new HashSet<String>();
        for (int i = 0; i < keys.length; i++) {
            String key = keys[i];
            if (!KEY.matcher(key).matches() || !seen.add(key))
                throw new IOException("VCF FORMAT requires unique, nonempty field names");
            if (key.equals("DP")) dp = i;
            if (key.equals("GQ")) gq = i;
        }
        fields = keys.length;
    }

    /** Count a call only after validating the entire cell, even when a filter fails. */
    int code(String sample) throws IOException {
        if (fields == 0) throw new IOException("Read a valid VCF FORMAT before decoding samples");
        if (sample == null || sample.isEmpty()) throw new IOException("Missing VCF sample field. Use . for missing GT");
        int n = sample.length();
        int end = sample.indexOf(':');
        if (end < 0) end = n;
        int result;
        boolean half = false, pipe = false;
        if (end == 1 && sample.charAt(0) == '.') {
            result = MISSING;
        } else {
            if (end != 3) throw invalidGt();
            char a = sample.charAt(0), sep = sample.charAt(1), b = sample.charAt(2);
            pipe = sep == '|';
            if ((!pipe && sep != '/') || !allele(a) || !allele(b)) throw invalidGt();
            if (a == '.' && b == '.') {
                result = MISSING;
            } else if (a == '.' || b == '.') {
                half = true;
                char known = a == '.' ? b : a;
                result = switch (halfCall) {
                    case "missing" -> MISSING;
                    case "reference" -> known == '1' ? HET : REF;
                    case "haploid" -> known == '1' ? ALT : REF;
                    default -> throw new IOException("VCF GT half-call encountered. Choose a half-call policy or fix incomplete calls");
                };
            } else {
                result = a != b ? HET : a == '1' ? ALT : REF;
            }
        }

        // A missing DP/GQ, including an omitted trailing field, never masks the call.
        boolean filter = false;
        for (int i = 1; end < n; i++) {
            if (i >= fields) throw new IOException("VCF sample has more fields than FORMAT");
            int start = end + 1;
            end = sample.indexOf(':', start);
            if (end < 0) end = n;
            if (start == end) throw new IOException("Empty VCF sample subfield. Use . for missing values");
            if (end - start == 1 && sample.charAt(start) == '.') continue;
            if (i == dp || i == gq) {
                int value = quality(sample, start, end, i == dp ? "DP" : "GQ");
                filter |= i == dp ? value < minDp || (maxDp >= 0 && value > maxDp) : value < minGq;
            } else {
                for (int j = start; j < end; j++) {
                    char c = sample.charAt(j);
                    if (Character.isWhitespace(c) || Character.isISOControl(c))
                        throw new IOException("Whitespace or control character in a VCF sample subfield");
                }
            }
        }
        if (half) halfCalls++;
        if (pipe) phased++;
        if (filter && result != MISSING) {
            masked++;
            return MISSING;
        }
        return result;
    }

    private static boolean allele(char c) {
        return c == '0' || c == '1' || c == '.';
    }

    private static IOException invalidGt() {
        return new IOException("Expected diploid biallelic VCF GT with alleles 0, 1 or . and separator / or |, or a single missing dot");
    }

    private static int quality(String sample, int start, int end, String key) throws IOException {
        int value = 0;
        for (int i = start; i < end; i++) {
            int digit = sample.charAt(i) - '0';
            if (digit < 0 || digit > 9 || value > (Integer.MAX_VALUE - digit) / 10)
                throw new IOException("Expected a nonnegative 32-bit integer or . for VCF FORMAT/" + key);
            value = value * 10 + digit;
        }
        return value;
    }

    long masked() { return masked; }
    long halfCalls() { return halfCalls; }
    long phased() { return phased; }
}
