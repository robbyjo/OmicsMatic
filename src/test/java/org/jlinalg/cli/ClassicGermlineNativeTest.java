/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ClassicGermlineNativeTest {
    @TempDir Path temp;

    private void panel(String a0, String a1, String b0, String b1) throws IOException {
        int markers = a0.length();
        var map = new StringBuilder();
        var ped = new StringBuilder();
        for (int i = 0; i < markers; i++) map.append("2 r").append(i).append(" ").append(i + 1).append(" ").append(1001 + i).append("\n");
        for (int person = 0; person < 2; person++) {
            ped.append("fam" + person + " p" + person + " 0 0 0 -9");
            for (int i = 0; i < markers; i++) {
                char first = (person == 0 ? a0 : b0).charAt(i), second = (person == 0 ? a1 : b1).charAt(i);
                ped.append(" ").append(first == '0' ? 'A' : 'G').append(" ").append(second == '0' ? 'A' : 'G');
            }
            ped.append("\n");
        }
        Files.writeString(temp.resolve("panel.map"), map);
        Files.writeString(temp.resolve("panel.ped"), ped);
    }

    private int run(String name, String... extra) {
        var args = new ArrayList<>(List.of("call", "--ped", temp.resolve("panel.ped").toString(),
                "--map", temp.resolve("panel.map").toString(), "--bits", "4", "--out", temp.resolve(name).toString()));
        args.addAll(List.of(extra));
        try (var stream = new PrintStream(OutputStream.nullOutputStream())) {
            return ClassicGermlineCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    private List<String> rows(String name) throws IOException {
        var lines = Files.readAllLines(temp.resolve(name + "/segments.tsv"));
        assertEquals(ClassicGermlineOriginal.HEADER, lines.remove(0));
        return lines;
    }

    @Test void exactSeedAndDistinctExtensionModes() throws Exception {
        panel("0000000000000000", "1111111111111111", "0101000001010101", "1010111110101010");
        assertEquals(0, run("hap", "--err-hom", "0"));
        assertEquals(List.of("fam0\tp0\tfam1\tp1\t2\t1005\t1008\tr4\tr7\t4\t3.000\tcM\t0\t0\t0"), rows("hap"));
        assertEquals(0, run("geno", "--extension", "genotype", "--err-hom", "0"));
        assertEquals(List.of("fam0\tp0\tfam1\tp1\t2\t1001\t1015\tr0\tr14\t15\t14.000\tcM\t0\t0\t0"), rows("geno"));
    }

    @Test void paddedTerminalSliceCanInflateReportedMarkerCount() throws Exception {
        panel("000000000", "000000000", "000000000", "000000000");
        assertEquals(0, run("padded"));
        assertEquals(List.of("fam0\tp0\tfam1\tp1\t2\t1001\t1009\tr0\tr8\t11\t8.000\tcM\t0\t1\t1"), rows("padded"));
        assertTrue(Files.readString(temp.resolve("padded/WARNINGS.md")).contains("include padding"));
    }

    @Test void finalSliceCannotSeedEvenWhenItIsComplete() throws Exception {
        panel("00000000", "11111111", "01010000", "10101111");
        assertEquals(0, run("no", "--min-length", "0", "--extension", "genotype"));
        assertTrue(rows("no").isEmpty());
        assertTrue(Files.readString(temp.resolve("no/WARNINGS.md")).contains("final slice"));
    }

    @Test void homozygosityFlagsUseLastMatchedSlice() throws Exception {
        panel("000000000000", "111100000000", "000000000000", "111100000000");
        assertEquals(0, run("change"));
        assertTrue(rows("change").get(0).endsWith("\t0\t1\t1"));
    }

    @Test void oppositeHomozygoteCutoffAndReportedMismatch() throws Exception {
        panel("0000000000000000", "1010111110101111", "0101000001010101", "0110111101101010");
        assertEquals(0, run("strict", "--extension", "genotype", "--err-hom", "0", "--err-het", "0"));
        assertEquals(0, run("relaxed", "--extension", "genotype", "--err-hom", "0", "--err-het", "1"));
        assertEquals("r4", rows("strict").get(0).split("\t")[7]);
        String[] joined = rows("relaxed").get(0).split("\t");
        assertEquals("r0", joined[7]);
        assertEquals("2", joined[12]);
    }

    @Test void separateHaplotypesAndPhysicalLengthFallback() throws Exception {
        panel("0000000000", "1111111111", "0000000000", "1010101010");
        var map = new StringBuilder();
        for (int i = 0; i < 10; i++) map.append("2 r" + i + " 0 " + (1 + 1_000_000 * i) + "\n");
        Files.writeString(temp.resolve("panel.map"), map);
        assertEquals(0, run("h", "--haploid", "true", "--err-hom", "0"));
        assertEquals(List.of("fam0\tp0.0\tfam1\tp1.0\t2\t1\t9000001\tr0\tr9\t11\t9.000\tMB\t0\t1\t1"), rows("h"));
    }

    @Test void mapFillsNearestOriginalPositiveKnotWithinStrictRadius() throws Exception {
        panel("00000", "11111", "00000", "11111");
        Files.writeString(temp.resolve("panel.map"), "2 a 0 1\n2 b 1 100001\n2 c 0 150001\n2 d 3 200001\n2 e 0 300001\n");
        var input = ClassicGermlineInput.read(temp.resolve("panel.ped"),temp.resolve("panel.map"));
        assertEquals(List.of(-1f,1f,3f,3f,-1f), input.markers.stream().map(ClassicGermlineInput.Marker::cm).toList());
    }

    @Test void missingAndMalformedInputsHaveDistinctActionableResults() throws Exception {
        assertEquals(3, run("missing"));
        assertTrue(Files.readString(temp.resolve("missing/WARNINGS.md")).contains("Restore"));
        panel("00000", "11111", "00000", "11111");
        Files.writeString(temp.resolve("panel.ped"), "F A 0 0 0 -9 A G A G 0 G A G A G\n");
        assertEquals(2, run("invalid"));
        assertFalse(Files.exists(temp.resolve("invalid/segments.tsv")));
        assertEquals(2, run("bad-mode", "--extension", "unknown"));
    }
}
