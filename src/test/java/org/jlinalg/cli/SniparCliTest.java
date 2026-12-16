/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.jlinalg.stats.NumpyRandomState;

final class SniparCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();

    private int run(String destination, String... options) {
        var args = new ArrayList<>(List.of("ibd","--bed",dir.resolve("panel").toString(),
                "--king",dir.resolve("pairs.tsv").toString(),"--out",dir.resolve(destination).toString()));
        args.addAll(List.of(options));
        return SniparCli.run(args.toArray(String[]::new),new PrintStream(new ByteArrayOutputStream()),new PrintStream(err));
    }

    private void fixture() throws Exception {
        Files.writeString(dir.resolve("pairs.tsv"),"""
                ID1 ID2 InfType
                A B FS
                C D FS
                E F FS
                A C FS
                X Y FS
                C E PO
                """);
        StringBuilder fam = new StringBuilder(), bim = new StringBuilder();
        for (String id : List.of("A","B","C","D","E","F")) fam.append("f ").append(id).append(" 0 0 0 -9\n");
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{108,27,1});
        for (int chr = 1; chr <= 2; chr++) {
            for (int i = 0; i < 16; i++) {
                bim.append(chr).append(" rs").append(chr).append('_').append(i)
                        .append(" ").append(i*chr).append(" ").append(100+5*i).append(" A G\n");
                // A and B switch from opposite homozygotes to identical homozygotes.
                bed.write(chr == 1 ? 0xf3 : 0x3f);
                bed.write(0);
            }
        }
        Files.writeString(dir.resolve("panel.fam"),fam);
        Files.writeString(dir.resolve("panel.bim"),bim);
        Files.write(dir.resolve("panel.bed"),bed.toByteArray());
    }

    @Test void matchingPairMultiplicityChromosomeResetAndLengthWeighting() throws Exception {
        fixture();
        assertEquals(0,run("ok","--states","yes"),err.toString());
        assertTrue(err.toString().contains("Excluded 1 incomplete"));
        assertTrue(err.toString().contains("2 of 22"));
        Path result = dir.resolve("ok");
        assertEquals(129,Files.readAllLines(result.resolve("states.tsv")).size());
        var qc = Files.readAllLines(result.resolve("qc.tsv"));
        assertEquals("1\t0\t0\t16\t4\t6\t8\t8",qc.get(1));
        var markers = Files.readAllLines(result.resolve("markers.tsv"));
        assertEquals(0.375,Double.parseDouble(markers.get(1).split("\t")[4]));
        assertEquals(1.0,Double.parseDouble(markers.get(1).split("\t")[5]));
        var summary = Files.readAllLines(result.resolve("sharing.tsv"));
        assertEquals(13,summary.size());
        String[] combined = summary.get(9).split("\t");
        assertEquals("ALL",combined[2]);
        assertEquals(2.0/3,Double.parseDouble(combined[11]),1e-14);
        assertEquals(0.5,Double.parseDouble(combined[17]),1e-14);
    }

    @Test void mapAndMissingFilesSkipWithoutProducts() throws Exception {
        assertEquals(3,run("missing"));
        assertTrue(err.toString().contains("SKIP3"));
        fixture();
        Path bim = dir.resolve("panel.bim");
        Files.writeString(bim,Files.readString(bim).replaceAll("(rs\\S+) \\d+ ", "$1 0 "));
        assertEquals(3,run("missingMap"));
        assertTrue(Files.readString(dir.resolve("missingMap/WARNINGS.md")).contains("BIM column 3"));
        assertFalse(Files.exists(dir.resolve("missingMap/sharing.tsv")));
    }

    @Test void malformedRowsAndLateErrorsSuppressProducts() throws Exception {
        fixture();
        Path bim = dir.resolve("panel.bim");
        Files.writeString(bim,Files.readString(bim).replace("rs2_15 30","rs2_15 2"));
        assertEquals(2,run("badOrder"));
        assertTrue(err.toString().contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("badOrder/segments.tsv")));
        Files.writeString(dir.resolve("pairs.tsv"),"ID1 ID2 InfType\nA B FS\nB A FS\n");
        assertEquals(2,run("duplicates"));
        assertTrue(Files.readString(dir.resolve("duplicates/WARNINGS.md")).contains("duplicate"));
        assertEquals(2,run("prob","--p-error","NaN"));
    }

    @Test void emissionsNormalizeAndMissingCallsAreNeutral() {
        double[] logs = SniparModel.emissions(0.36,0.00045,1);
        for (int s = 0; s < 3; s++) {
            double total = 0;
            for (int i = s; i < 27; i+=3) total += Math.exp(logs[i]);
            assertEquals(1,total,1e-14);
        }
        var markers = List.of(marker(0),marker(1));
        var input = new SniparModel.Chromosome(markers,new int[]{0,1},0.00045);
        var path = input.infer(0,1,0.01);
        assertEquals(0,path.observed());
        assertArrayEquals(new byte[]{1,1},path.raw());
        assertThrows(IllegalArgumentException.class,
                () -> SniparModel.adjustedR2(markers.get(0),markers.get(1),new int[]{0,1}));
    }

    private static SniparModel.Marker marker(int i) {
        return new SniparModel.Marker("rs"+i,i+1,i,new byte[]{-1,1},0.5);
    }

    @Test void sourceTerminalSmoothingAndSeededDraw() {
        var markers = java.util.stream.IntStream.range(0,7).mapToObj(SniparCliTest::marker).toList();
        byte[] raw = {0,0,0,1,0,2,2};
        assertArrayEquals(new byte[]{0,0,0,0,0,0,2},SniparModel.smooth(raw,markers,1.5));
        assertArrayEquals(new int[]{5,3,4,0,1,3},
                SniparModel.sample(new int[]{0,1,2,3,4,5},new NumpyRandomState(1)));
    }
}
