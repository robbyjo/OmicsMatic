/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PlinkLdDecayTest {
    @TempDir Path dir;
    private static final String INDEX = "panel\tbfile\tkeep\textract\n";
    // The last genotype belongs to a nonfounder. The first six drive all expectations.
    private static final String X = "0002220", REVERSE = "2220000", ORTHOGONAL = "0120122";
    private record Site(int chr, int bp, String calls) {}
    private record Bin(String panel, int number, int start, int end, long pairs, long defined,
                       long undefined, String mean) {}

    private String file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text).toString();
    }

    private void panel(Site... sites) throws IOException {
        var fam = new StringBuilder();
        for (int i = 1; i <= 6; i++) fam.append("F s").append(i).append(" 0 0 ").append(i % 2 + 1).append(" -9\n");
        file("panel.fam", fam + "F child s2 s1 1 -9\n");
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (int i = 0; i < sites.length; i++) {
            Site site = sites[i];
            bim.append(site.chr).append(" v").append(i).append(" 0 ").append(site.bp).append(" A G\n");
            assertEquals(7, site.calls.length());
            int packed = 0;
            for (int j = 0; j < 7; j++) {
                int code = switch (site.calls.charAt(j)) {
                    case '2' -> 0;
                    case '.' -> 1;
                    case '1' -> 2;
                    case '0' -> 3;
                    default -> throw new AssertionError();
                };
                packed |= code << (2 * j);
            }
            bed.write(packed);
            bed.write(packed >>> 8);
        }
        file("panel.bim", bim.toString());
        Files.write(dir.resolve("panel.bed"), bed.toByteArray());
    }

    private List<Bin> run(int expected, String name, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--task", "ld", "--format", "decay", "--ld-window-kb", "70",
                "--out", out.toString(), "--no-log", "--no-config"));
        var extra = List.of(options);
        if (!extra.contains("--decay-panels")) args.addAll(List.of("--bfile", dir.resolve("panel").toString()));
        if (!extra.contains("--bin-bp")) args.addAll(List.of("--bin-bp", "1000"));
        args.addAll(extra);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        Path results = out.resolve("decay.tsv");
        if (expected != 0) {
            assertFalse(log.toString().isBlank());
            assertFalse(Files.exists(results));
            return List.of();
        }
        var rows = Files.readAllLines(results);
        assertEquals(List.of("PANEL", "BIN", "START_BP", "END_BP", "PAIRS", "DEFINED", "UNDEFINED", "MEAN_R2"),
                Arrays.asList(rows.get(0).split("\t")).subList(0, 8));
        var bins = new ArrayList<Bin>();
        for (String line : rows.subList(1, rows.size())) {
            String[] f = line.split("\t", -1);
            var b = new Bin(f[0], Integer.parseInt(f[1]), Integer.parseInt(f[2]), Integer.parseInt(f[3]),
                    Long.parseLong(f[4]), Long.parseLong(f[5]), Long.parseLong(f[6]), f[7]);
            assertEquals(b.pairs, b.defined + b.undefined);
            if (b.defined == 0) assertEquals("NA", b.mean);
            bins.add(b);
        }
        return bins;
    }

    private static void check(Bin b, int number, int start, int end, long pairs, long defined, double mean) {
        assertEquals(number, b.number);
        assertEquals(start, b.start);
        assertEquals(end, b.end);
        assertEquals(pairs, b.pairs);
        assertEquals(defined, b.defined);
        if (defined > 0) assertEquals(mean, Double.parseDouble(b.mean), 1e-12);
    }

    private void boundaries() throws IOException {
        // A single pair per chromosome isolates each distance without introducing other within-window pairs.
        int[] gaps = {0, 1, 999, 1000, 1001, 68999, 69000, 69999, 70000, 70001};
        Site[] sites = new Site[2 * gaps.length];
        for (int i = 0; i < gaps.length; i++) {
            sites[2 * i] = new Site(i + 1, 100, X);
            sites[2 * i + 1] = new Site(i + 1, 100 + gaps[i], gaps[i] == 1000 ? ORTHOGONAL : REVERSE);
        }
        panel(sites);
    }

    @Test void rightClosedBinsRetainZeroCorrelationExcludeSamePositionAndIncludeExactMaximum() throws IOException {
        boundaries();
        var rows = run(0, "right");
        assertEquals(70, rows.size());
        assertEquals(8, rows.stream().mapToLong(Bin::pairs).sum());
        check(rows.get(0), 1, 1, 1000, 3, 3, 2.0 / 3);
        check(rows.get(1), 2, 1001, 2000, 1, 1, 1);
        check(rows.get(2), 3, 2001, 3000, 0, 0, Double.NaN);
        check(rows.get(68), 69, 68001, 69000, 2, 2, 1);
        check(rows.get(69), 70, 69001, 70000, 2, 2, 1);
    }

    @Test void leftClosedBinsIncludeOptionalZeroAndKeepMaximumInLastBin() throws IOException {
        boundaries();
        var rows = run(0, "left", "--bin-rule", "left", "--zero-distance", "include");
        assertEquals(70, rows.size());
        assertEquals(9, rows.stream().mapToLong(Bin::pairs).sum());
        check(rows.get(0), 1, 0, 999, 3, 3, 1);
        check(rows.get(1), 2, 1000, 1999, 2, 2, .5);
        check(rows.get(68), 69, 68000, 68999, 1, 1, 1);
        check(rows.get(69), 70, 69000, 70000, 3, 3, 1);
    }

    @Test void unlimitedDefaultRankAndExplicitExclusiveRankGap() throws IOException {
        Site[] sites = new Site[13];
        for (int i = 0; i < sites.length; i++) sites[i] = new Site(1, 100 + i, X);
        panel(sites);
        check(run(0, "all").get(0), 1, 1, 1000, 78, 78, 1);
        check(run(0, "direct", "--ld-window", "2").get(0), 1, 1, 1000, 12, 12, 1);
        check(run(0, "next", "--ld-window", "3").get(0), 1, 1, 1000, 23, 23, 1);
    }

    @Test void pairwiseFoundersExcludeUndefinedPairsFromTheMeanOnly() throws IOException {
        panel(new Site(1, 1, X), new Site(1, 2, ".000112"), new Site(1, 3, "2222220"),
                new Site(2, 1, X), new Site(2, 1002, "......2"),
                new Site(3, 1, X), new Site(3, 2002, ORTHOGONAL));
        var rows = run(0, "founders");
        check(rows.get(0), 1, 1, 1000, 3, 1, 4.0 / 9);
        check(rows.get(1), 2, 1001, 2000, 1, 0, Double.NaN);
        check(rows.get(2), 3, 2001, 3000, 1, 1, 0);
    }

    @Test void panelIndexResolvesSelectionsRelativeToItselfAndKeepsPanelsSeparate() throws IOException {
        panel(new Site(1, 10, X), new Site(1, 20, ORTHOGONAL), new Site(1, 30, REVERSE));
        file("keep.txt", "F s1\nF s2\nF s5\nF s6\nF child\n");
        file("ids.txt", "v1\nv0\n");
        String index = file("panels.tsv", INDEX + "full\tpanel\tNA\tNA\nsmall\tpanel\tkeep.txt\tids.txt\n");
        var rows = run(0, "multi", "--decay-panels", index);
        assertEquals(140, rows.size());
        var full = rows.stream().filter(b -> b.panel.equals("full")).toList();
        var small = rows.stream().filter(b -> b.panel.equals("small")).toList();
        assertEquals(70, full.size());
        assertEquals(70, small.size());
        check(full.get(0), 1, 1, 1000, 3, 3, 1.0 / 3);
        check(small.get(0), 1, 1, 1000, 1, 1, .5);
    }

    @Test void sparseCoordinatesNearIntegerLimitRetainTheLastPair() throws IOException {
        panel(new Site(1, 1, X), new Site(1, Integer.MAX_VALUE - 70000, X),
                new Site(1, Integer.MAX_VALUE, REVERSE));
        var rows = run(0, "wide");
        assertEquals(1, rows.stream().mapToLong(Bin::pairs).sum());
        check(rows.get(69), 70, 69001, 70000, 1, 1, 1);
    }

    @Test void invalidDecayOptionsCannotPublishResults() throws IOException {
        panel(new Site(1, 1, X), new Site(1, 2, REVERSE));
        run(2, "width", "--bin-bp", "0");
        run(2, "negative", "--bin-bp", "-1");
        run(2, "rule", "--bin-rule", "both");
        run(2, "zero", "--zero-distance", "auto");
        run(2, "rank", "--ld-window", "1");
        run(2, "signed", "--stat", "r");
        run(2, "encoding", "--encoding", "bin");
    }

    @Test void malformedOrAmbiguousIndicesAndUnavailablePanelsLeaveNoPartialResults() throws IOException {
        panel(new Site(1, 1, X), new Site(1, 2, REVERSE));
        String row = "study\tpanel\tNA\tNA\n";
        run(2, "header", "--decay-panels", file("header.tsv", "panel\tbfile\textract\tkeep\n" + row));
        run(2, "duplicate", "--decay-panels", file("dup.tsv", INDEX + row + row));
        run(2, "short", "--decay-panels", file("short.tsv", INDEX + "study\tpanel\tNA\n"));
        run(2, "ambiguous", "--decay-panels", file("ok.tsv", INDEX + row), "--bfile", dir.resolve("panel").toString());
        run(3, "absent", "--decay-panels", file("missing.tsv", INDEX + row + "other\tmissing\tNA\tNA\n"));
    }
}
