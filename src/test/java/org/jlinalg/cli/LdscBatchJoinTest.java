/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.io.StringWriter;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.Arrays;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LdscBatchJoinTest {
    private static final List<String> KEYS = List.of("missing_both", "missing_left", "missing_right", "invalid",
            "ambiguous", "mismatch", "reference_mismatch", "chi_square_excluded", "matched", "swapped",
            "complement", "swapped_complement");
    private static final String[] PAIRS = {"AA","AC","AG","AT","CA","CC","CG","CT",
            "GA","GC","GG","GT","TA","TC","TG","TT"};

    private static LdscBatchTables.Reference reference(byte... alleles) {
        int size = alleles.length;
        String[] snps = new String[size];
        double[] ld = new double[size], weights = new double[size];
        var index = new LinkedHashMap<String,Integer>();
        for (int i = 0; i < size; i++) {
            snps[i] = "rs" + (size - i);
            index.put(snps[i], i);
            ld[i] = 10 + i;
            weights[i] = 20 + i;
        }
        return new LdscBatchTables.Reference(snps, ld, weights, alleles, index);
    }

    private static LdscBatchTables.Trait trait(byte[] alleles, double... z) {
        var n = new double[alleles.length];
        for (int i = 0; i < n.length; i++) n[i] = 300 + i;
        return new LdscBatchTables.Trait(z, n, alleles, 0);
    }

    // Enumerate strand/swap partners as literal strings, independently of the numeric codec.
    private static String expected(String a, String b) {
        if (a.charAt(0) == a.charAt(1) || b.charAt(0) == b.charAt(1)) return "invalid";
        var palindromes = List.of("AT", "TA", "CG", "GC");
        if (palindromes.contains(a) || palindromes.contains(b)) return "ambiguous";
        String[] partners = switch (a) {
            case "AC" -> new String[]{"AC","CA","TG","GT"};
            case "CA" -> new String[]{"CA","AC","GT","TG"};
            case "GT" -> new String[]{"GT","TG","CA","AC"};
            case "TG" -> new String[]{"TG","GT","AC","CA"};
            case "AG" -> new String[]{"AG","GA","TC","CT"};
            case "GA" -> new String[]{"GA","AG","CT","TC"};
            case "TC" -> new String[]{"TC","CT","AG","GA"};
            case "CT" -> new String[]{"CT","TC","GA","AG"};
            default -> throw new AssertionError(a);
        };
        int index = Arrays.asList(partners).indexOf(b);
        return index == -1 ? "mismatch" : KEYS.get(index + 8);
    }

    @Test void checksEveryOrderedPairOfAlleleCodes() throws IOException {
        var ref = reference((byte) 0);
        for (byte a = 1; a <= 16; a++) for (byte b = 1; b <= 16; b++) {
            String label = PAIRS[a - 1] + "/" + PAIRS[b - 1];
            String expected = expected(PAIRS[a - 1], PAIRS[b - 1]);
            var result = LdscBatchJoin.join(ref, trait(new byte[]{a}, -5), trait(new byte[]{b}, 6), null, null);
            assertEquals(KEYS, List.copyOf(result.counts().keySet()));
            for (String key : KEYS) assertEquals(key.equals(expected) ? 1 : 0, result.counts().get(key).intValue(), label);
            if (KEYS.indexOf(expected) >= 8) {
                assertArrayEquals(new double[]{-5}, result.z1(), label);
                assertArrayEquals(new double[]{expected.startsWith("swapped") ? -6 : 6}, result.z2(), label);
            } else assertEquals(0, result.z1().length, label);
        }
    }

    @Test void reportsEveryReasonInReferenceOrderAndUsesStrictProductMask() throws Exception {
        var ref = reference(new byte[]{0,0,0,0,0,2,3,2,12,15,5,0});
        var first = trait(new byte[]{0,0,-1,-1,4,2,2,2,2,2,2,2}, 0,0,1,1,1,1,5,3,4,1,1,1);
        var second = trait(new byte[]{0,-1,0,4,2,3,2,2,2,5,15,12}, 0,1,0,1,1,1,5,-3,2,3,1,-2);
        for (int i = 0; i < second.n().length; i++) second.n()[i] += 100;
        var text = new StringWriter();
        var audit = new BufferedWriter(text);
        var result = LdscBatchJoin.join(ref, first, second, 9.0, audit);
        audit.flush();
        var rows = text.toString().lines().toList();
        assertEquals("snp\treference_alleles\tleft_snp\tleft_alleles\tleft_z\tright_snp\tright_alleles\tright_z"
                + "\treason\tz2_sign\tz1\tz2", rows.get(0));
        assertEquals(KEYS.size() + 1, rows.size());
        for (int i = 0; i < KEYS.size(); i++) {
            String[] fields = rows.get(i + 1).split("\t", -1);
            assertEquals(12, fields.length);
            assertEquals(ref.snps()[i], fields[0]);
            assertEquals(KEYS.get(i), fields[8]);
            assertEquals(1, result.counts().get(fields[8]).intValue());
            if (i < 8) assertArrayEquals(new String[]{".",".","."}, Arrays.copyOfRange(fields, 9, 12));
            else {
                assertEquals(i % 2 == 0 ? "1" : "-1", fields[9]);
                assertEquals(result.z1()[i - 8], Double.parseDouble(fields[10]));
                assertEquals(result.z2()[i - 8], Double.parseDouble(fields[11]));
            }
        }
        assertEquals("rs11\t.\t.\t.\t.\trs11\tINVALID\t1.0\tmissing_left\t.\t.\t.", rows.get(2));
        assertEquals("rs3\tTG\trs3\tAC\t1.0\trs3\tCA\t3.0\tswapped\t-1\t1.0\t-3.0", rows.get(10));
        // 3² * (-3)² == 9² is excluded. 4² * 2² < 9² remains, despite the left chi-square exceeding 9.
        assertArrayEquals(new double[]{4,1,1,1}, result.z1());
        assertArrayEquals(new double[]{2,-3,1,2}, result.z2());
        assertArrayEquals(new double[]{18,19,20,21}, result.ld());
        assertArrayEquals(new double[]{28,29,30,31}, result.weights());
        assertArrayEquals(new double[]{308,309,310,311}, result.n1());
        assertArrayEquals(new double[]{408,409,410,411}, result.n2());
        assertEquals(3, second.z()[9]);
        assertEquals(result.alignedSha256(), LdscBatchJoin.join(ref, first, second, 9.0, null).alignedSha256());
        assertEquals(5, LdscBatchJoin.join(ref, first, second, null, null).z1().length);
    }

    @Test void bindsRetainedIdsAndAllAlignedNumbersToTheDigest() throws Exception {
        var ref = reference(new byte[]{0,0});
        ref.snps()[0] = "rs\u03b1";
        var a = trait(new byte[]{2,4}, 1.25,9);
        var b = trait(new byte[]{5,2}, 2.5,8);
        b.n()[0] = 450;
        var data = new ByteArrayOutputStream();
        try (var out = new DataOutputStream(data)) {
            byte[] id = "rs\u03b1".getBytes(StandardCharsets.UTF_8);
            out.writeInt(id.length);
            out.write(id);
            for (double value : new double[]{1.25, -2.5, 10, 20, 300, 450}) out.writeDouble(value);
        }
        String expected = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data.toByteArray()));
        assertEquals(expected, LdscBatchJoin.join(ref, a, b, null, null).alignedSha256());
        b.z()[1] = -55;
        assertEquals(expected, LdscBatchJoin.join(ref, a, b, null, null).alignedSha256());
        ref.snps()[0] = "rsA";
        assertNotEquals(expected, LdscBatchJoin.join(ref, a, b, null, null).alignedSha256());
    }

    @Test void rejectsInvalidOrAmbiguousReferenceAllelesAndReturnsAnEmptyResult() throws IOException {
        var ref = reference(new byte[]{-1, 4, 3, 6});
        var a = trait(new byte[]{2,2,2,2}, 1,1,1,1);
        var result = LdscBatchJoin.join(ref, a, a, null, null);
        assertEquals(4, result.counts().get("reference_mismatch").intValue());
        for (double[] values : List.of(result.z1(), result.z2(), result.ld(), result.weights(), result.n1(), result.n2()))
            assertEquals(0, values.length);
        assertEquals("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855", result.alignedSha256());
    }

    @Test void excludesAboveTheProductCutoffAndRejectsArithmeticFailures() throws IOException {
        var ref = reference((byte) 0);
        var a = trait(new byte[]{2}, 4);
        assertEquals(1, LdscBatchJoin.join(ref, a, a, 9.0, null).counts().get("chi_square_excluded").intValue());
        for (double bad : new double[]{-1, 0, Double.NaN, Double.POSITIVE_INFINITY, Double.MAX_VALUE, Double.MIN_VALUE})
            assertThrows(IOException.class, () -> LdscBatchJoin.join(ref, a, a, bad, null));
        var huge = trait(new byte[]{2}, 1e100);
        assertThrows(IOException.class, () -> LdscBatchJoin.join(ref, huge, huge, 9.0, null));
        assertThrows(IOException.class, () -> LdscBatchJoin.join(ref, a, trait(new byte[]{2}, Double.NaN), null, null));
        assertThrows(IOException.class, () -> LdscBatchJoin.join(ref, a, trait(new byte[0]), null, null));
    }
}
