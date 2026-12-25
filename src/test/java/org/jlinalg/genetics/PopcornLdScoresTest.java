/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.genetics.PopcornLdScores.*;

class PopcornLdScoresTest {
    @TempDir Path tmp;

    private Path panel(String prefix, String... rows) throws IOException {
        Path base = tmp.resolve(prefix);
        int n = rows[0].split(" ")[4].length();
        StringBuilder fam = new StringBuilder(), bim = new StringBuilder(), weights = new StringBuilder();
        for (int i = 0; i < n; i++) fam.append("F i").append(i).append(" 0 0 0 -9\n");
        try (var bed = Files.newOutputStream(Path.of(base + ".bed"))) {
            bed.write(new byte[]{108, 27, 1});
            for (String row : rows) {
                String[] f = row.split(" ");
                bim.append("1\t").append(f[1]).append("\t0\t").append(f[0]).append("\t")
                        .append(f[2]).append("\t").append(f[3]).append("\n");
                weights.append(f[1]).append('\t').append(f.length == 6 ? f[5] : "1").append('\n');
                assertEquals(n, f[4].length());
                byte[] bits = new byte[(n + 3) / 4];
                for (int i = 0; i < n; i++) bits[i / 4] = (byte)(bits[i / 4] | ("0.12".indexOf(f[4].charAt(i)) << (2 * (i % 4))));
                bed.write(bits);
            }
        }
        Files.writeString(Path.of(base + ".fam"), fam);
        Files.writeString(Path.of(base + ".bim"), bim);
        Files.writeString(Path.of(base + ".h2weight"), weights);
        return base;
    }

    private Options impact(boolean raw) {
        return new Options(Model.IMPACT, Window.KBP, 1, .01, raw, null, null, 10000);
    }

    @Test void inclusivePhysicalWindowsAndSignedAlleleChanges() throws Exception {
        Path a = panel("a", "1 x A C 0012", "1001 y A C 0012", "2002 z A C 0012");
        Path b = panel("b", "1 x T G 0012", "1001 y C A 0012", "2002 z G T 0012");
        var r = compute(a, b, null, impact(false));
        assertEquals(2, r.reversed());
        assertEquals(1, r.pairs());
        assertEquals(.375, r.scores().get(0).af2());
        assertEquals(.625, r.scores().get(1).af2());
        assertEquals(2, r.scores().get(0).score1());
        assertEquals(0, r.scores().get(0).scoreX());
        assertEquals(1, r.scores().get(2).scoreX());
    }

    @Test void zeroLDHasNoCrossCorrectionButNegativeWithinCorrection() throws Exception {
        Path p = panel("p", "1 a A C 0022", "2 b A G 0202");
        var result = compute(p, p, null, impact(false));
        assertEquals(1, result.zeroProducts());
        assertEquals(.5, result.scores().get(0).signSensitivity());
        assertEquals(.5, result.scores().get(0).score1());
        assertEquals(1, result.scores().get(0).scoreX());
        assertEquals(1, compute(p, p, null, impact(true)).scores().get(0).score1());
    }

    @Test void missingGenotypesHaveSourceSpecificDiagonalAndScale() throws Exception {
        Path a = panel("a", "1 a A C 012.", "2 b A C 012.", "2000 c A C 012.");
        Path b = panel("b", "1 a A C 012..", "2 b A C 012..", "2000 c A C 012..");
        var r = compute(a, b, null, impact(true));
        assertEquals(2, r.firstBlock());
        assertEquals(3, r.missingSites());
        assertEquals(.9, r.scores().get(0).scoreX(), 1e-14);
        assertEquals(2, r.scores().get(0).score1(), 1e-14);
        assertEquals(1, r.scores().get(2).scoreX());
        assertEquals(.9 - 1.1 / Math.sqrt(6), compute(a, b, null, impact(false)).scores().get(0).scoreX(), 1e-14);
    }

    @Test void filtersPrecedeSnpWindowAndPalindromesCanCancel() throws Exception {
        Path a = panel("a", "1 a A T 0001", "2 b C G 0012", "3 c A T 0121", "4 d A CC 0012", "2001 e G T 0012");
        Path b = panel("b", "1 a T A 2221", "2 b C G 0012", "3 c A T 0121", "4 d A CC 0012", "2001 e G T 0012");
        var r = compute(a, b, null, new Options(Model.IMPACT, Window.SNP, 1, .05, false, null, null, 100));
        assertEquals(List.of("a", "b", "e"), r.scores().stream().map(Score::id).toList());
        assertEquals(2, r.pairs());
        assertEquals(1, r.reversed());
    }

    @Test void strictMafAndTruncatedRange() throws Exception {
        String rare = "0".repeat(49) + "1", common = "01221".repeat(10);
        Path p = panel("p", "10 a A C " + rare, "20 b A C " + common, "30 c A C " + common,
                "40 d A C " + common, "50 e A C " + common);
        assertEquals(4, compute(p, p, null, impact(true)).scores().size());
        var o = new Options(Model.EFFECT, Window.SNP, 2, 0, true, 10, 45, 10);
        assertEquals(List.of("b", "c"), compute(p, p, null, o).scores().stream().map(Score::id).toList());
        Path list = Files.writeString(tmp.resolve("extract"), "e\nc\n");
        assertEquals(List.of("c", "e"), compute(p, p, list, impact(true)).scores().stream().map(Score::id).toList());
    }

    @Test void neighborWeightsAndOmittedWeightRows() throws Exception {
        Path p = panel("p", "1 a A C 0012 1", "2 b C A 0012 NA", "3 c A G 0012 2", "4 d A G 0012 3");
        var o = new Options(Model.H2_WEIGHTED_IMPACT, Window.SNP, 1, .01, true, null, null, 20);
        var r = compute(p, p, null, o);
        assertEquals(3, r.scores().size());
        assertEquals(1.5, r.scores().get(0).scoreX());
        assertEquals(3, r.scores().get(1).score2());
        assertEquals(2.5, r.scores().get(2).score1());
        Files.writeString(Path.of(p + ".h2weight"), "c\t0\n");
        assertThrows(IOException.class, () -> compute(p, p, null, o));
    }

    @Test void rejectMismatchedCoordinatesConstantWithMissingAndPartialBed() throws Exception {
        Path a = panel("a", "1 a A C 0012", "2 b C A 0012");
        Path b = panel("b", "1 a A C 0012", "3 b C A 0012");
        assertThrows(IOException.class, () -> compute(a, b, null, impact(false)));
        Path bad = panel("bad", "1 a A C 111.", "2 b C A 0012");
        assertThrows(IOException.class, () -> compute(a, bad, null, impact(false)));
        Files.write(Path.of(a + ".bed"), new byte[]{108, 27, 1});
        assertThrows(IOException.class, () -> compute(a, a, null, impact(false)));
    }

    @Test void bitPlanesAgreeWithExplicitMeanImputationAcrossWordBoundaries() throws Exception {
        Random rng = new Random(547);
        for (int n : new int[]{63, 64, 65, 501, 1001}) {
            for (int round = 0; round < 30; round++) {
                double[][] values = new double[2][n];
                PopcornPanel.Calls[] columns = new PopcornPanel.Calls[2];
                for (int j = 0; j < 2; j++) {
                    byte[] packed = new byte[(n + 3) / 4];
                    for (int i = 0; i < n; i++) {
                        int code = rng.nextInt(4);
                        packed[i / 4] = (byte)(packed[i / 4] | (code << (2 * (i % 4))));
                        values[j][i] = new double[]{0, Double.NaN, 1, 2}[code];
                    }
                    columns[j] = new PopcornPanel.Calls(packed, n);
                    double mean = Arrays.stream(values[j]).filter(Double::isFinite).average().orElseThrow();
                    for (int i = 0; i < n; i++) values[j][i] = Double.isNaN(values[j][i]) ? 0 : values[j][i] - mean;
                }
                double xy = 0, xx = 0, yy = 0;
                for (int i = 0; i < n; i++) {
                    xy += values[0][i] * values[1][i];
                    xx += values[0][i] * values[0][i];
                    yy += values[1][i] * values[1][i];
                }
                assertEquals(xy / Math.sqrt(xx * yy), columns[0].correlation(columns[1]), 1e-13);
            }
        }
    }
}
