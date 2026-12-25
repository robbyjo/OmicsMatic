/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Set;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class PlinkLdRegionsTest {
    @TempDir Path dir;
    private static final String REGIONS = "region\tchr\tstart\tend\n";
    private static final String PANELS = "panel\tbfile\tkeep\textract\n";
    private static final String FULL = "whole\t1\t1\t100\n";
    private static final String X = "0000022222", Y = "2222200000";
    private record Site(String id, int pos, String alleles, String calls) {}

    private String file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text).toString();
    }

    private void panel(String prefix, Site... sites) throws IOException {
        var fam = new StringBuilder();
        for (int i = 1; i <= 10; i++) fam.append("F s").append(i).append(" 0 0 1 -9\n");
        file(prefix + ".fam", fam + "F child s1 s2 2 -9\n");
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (var site : sites) {
            bim.append("1 ").append(site.id).append(" 0 ").append(site.pos).append(' ').append(site.alleles).append('\n');
            assertEquals(10, site.calls.length());
            // An extra child with two A1 copies would change the MAF boundary and missingness.
            String calls = site.calls + "2";
            int packed = 0;
            for (int j = 0; j < calls.length(); j++) {
                int code = switch (calls.charAt(j)) {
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
            bed.write(packed >>> 16);
        }
        file(prefix + ".bim", bim.toString());
        Files.write(dir.resolve(prefix + ".bed"), bed.toByteArray());
    }

    private Path run(int expected, String name, String regions, String maf, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--task", "ld", "--format", "regions",
                "--out", out.toString(), "--no-log", "--no-config"));
        if (regions != null) args.addAll(List.of("--regions", file(name + ".tsv", REGIONS + regions)));
        if (maf != null) args.addAll(List.of("--maf-gt", maf));
        if (!List.of(options).contains("--ld-panels"))
            args.addAll(List.of("--bfile", dir.resolve("panel").toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertFalse(log.toString().isBlank());
            if (Files.exists(out)) try (var files = Files.walk(out)) {
                var outputs = Set.of("regions.tsv", "filters.tsv", "markers.tsv", "paired-n.tsv", "plink.ld", "plink.ld.bin");
                assertEquals(List.of(), files.filter(p -> outputs.contains(p.getFileName().toString())).toList());
            }
        }
        return out;
    }

    private static List<String[]> rows(Path path, String header) throws IOException {
        var lines = Files.readAllLines(path);
        assertEquals(header, lines.get(0));
        return lines.stream().skip(1).map(s -> s.split("\t", -1)).toList();
    }

    private static List<String[]> filters(Path out) throws IOException {
        return rows(out.resolve("filters.tsv"), "PANEL\tCHR\tBP\tSNP\tCALLED\tMAC\tMAF\tSTATUS");
    }

    private static String[] region(Path out, String panel, String name) throws IOException {
        var matches = rows(out.resolve("regions.tsv"),
                "PANEL\tREGION\tCHR\tSTART\tEND\tFOUNDERS\tCANDIDATES\tRETAINED\tUNDEFINED\tMATRIX_DIR")
                .stream().filter(r -> r[0].equals(panel) && r[1].equals(name)).toList();
        assertEquals(1, matches.size());
        return matches.get(0);
    }

    private static Path matrix(Path out, String panel, String name) throws IOException {
        String folder = region(out, panel, name)[9];
        assertNotEquals("NA", folder);
        assertFalse(Path.of(folder).isAbsolute());
        Path path = out.resolve(folder).normalize();
        assertTrue(path.startsWith(out));
        assertTrue(Files.isRegularFile(path.resolve("markers.tsv")));
        return path;
    }

    private static List<String[]> markers(Path matrix) throws IOException {
        return rows(matrix.resolve("markers.tsv"), "INDEX\tCHR\tBP\tSNP\tA1\tA2\tCOUNTED_ALLELE\tCALLED\tCOUNTED_FREQ");
    }

    private static double cell(Path path, int i, int j) throws IOException {
        return Double.parseDouble(Files.readAllLines(path).get(i).strip().split("\\s+")[j]);
    }

    @Test void strictFounderMafUsesObservedChromosomesAndMinorCopyCount() throws IOException {
        panel("panel", new Site("equal", 1, "A G", "1000000000"), new Site("major", 3, "A G", "1222222222"),
                new Site("partial", 4, "A G", "100000000."), new Site("absent", 5, "A G", ".........."),
                new Site("index", 7, "C T", X));
        Path out = run(0, "strict", FULL, "0.05");
        var f = filters(out);
        assertEquals(List.of("MAF", "MAF", "PASS", "NO_CALLS", "PASS"), f.stream().map(r -> r[7]).toList());
        for (int i = 0; i < 3; i++) {
            assertEquals(i == 2 ? "9" : "10", f.get(i)[4]);
            assertEquals("1", f.get(i)[5]);
            assertEquals(i == 2 ? 1.0 / 18 : .05, Double.parseDouble(f.get(i)[6]), 1e-12);
        }
        assertEquals("0", f.get(3)[4]);
        assertEquals(List.of("10", "5", "2"), Arrays.asList(region(out, "all", "whole")).subList(5, 8));
        Path m = matrix(out, "all", "whole");
        assertEquals(List.of("partial", "index"), markers(m).stream().map(r -> r[3]).toList());
        assertEquals(9, cell(m.resolve("paired-n.tsv"), 0, 1));
    }

    @Test void overlappingInclusiveIntervalsShareMarkersButDoNotDuplicateTheFilterAudit() throws IOException {
        panel("panel", new Site("a", 1, "A G", X), new Site("b", 50, "C T", Y),
                new Site("c", 100, "A G", X), new Site("outside", 101, "A G", X));
        Path out = run(0, "overlap", "right\t1\t50\t100\nleft\t1\t1\t50\ngap\t1\t51\t99\nother\t2\t1\t100\n", ".05");
        assertEquals(List.of("a", "b", "c"), filters(out).stream().map(r -> r[3]).toList());
        Path left = matrix(out, "all", "left"), right = matrix(out, "all", "right");
        assertNotEquals(left, right);
        assertEquals(List.of("a", "b"), markers(left).stream().map(r -> r[3]).toList());
        assertEquals(List.of("b", "c"), markers(right).stream().map(r -> r[3]).toList());
        assertEquals(-1, cell(right.resolve("plink.ld"), 1, 0));
        for (String name : List.of("gap", "other")) {
            String[] r = region(out, "all", name);
            assertEquals("0", r[6]);
            assertEquals("0", r[7]);
            assertEquals("NA", r[9]);
        }
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void excludesNonSnpsAndSharedPositionsEvenIfExtractHidesAnotherAllele() throws IOException {
        panel("panel", new Site("a", 2, "A G", X), new Site("b", 2, "A T", X),
                new Site("indel", 4, "TC T", Y), new Site("unknown", 6, "0 C", X),
                new Site("c", 8, "T C", Y), new Site("d", 9, "G A", X));
        Path out = run(0, "snps", FULL, ".05", "--extract", file("ids.txt", "d\nunknown\nindel\na\nc\n"));
        var f = filters(out);
        assertEquals(List.of("a", "indel", "unknown", "c", "d"), f.stream().map(r -> r[3]).toList());
        assertEquals(List.of("SHARED_POSITION", "NOT_SNP", "NOT_SNP", "PASS", "PASS"),
                f.stream().map(r -> r[7]).toList());
        assertEquals(List.of("c", "d"), markers(matrix(out, "all", "whole")).stream().map(r -> r[3]).toList());
    }

    @Test void panelSelectionsChangeMafIndependentlyAndKeepBimOrder() throws IOException {
        panel("panel", new Site("rare", 1, "A G", "1000000000"), new Site("b", 2, "C T", X),
                new Site("c", 3, "T G", Y));
        file("subset.keep", "F s1\nF s2\nF s6\nF s7\nF child\n");
        file("selected.txt", "b\nrare\n");
        String panels = file("panels.tsv", PANELS + "full\tpanel\tNA\tNA\nsmall\tpanel\tsubset.keep\tselected.txt\n");
        Path out = run(0, "selections", FULL, ".05", "--ld-panels", panels);
        assertEquals(List.of("10", "3", "2"), Arrays.asList(region(out, "full", "whole")).subList(5, 8));
        assertEquals(List.of("4", "2", "2"), Arrays.asList(region(out, "small", "whole")).subList(5, 8));
        assertEquals(List.of("b", "c"), markers(matrix(out, "full", "whole")).stream().map(r -> r[3]).toList());
        Path small = matrix(out, "small", "whole");
        assertEquals(List.of("rare", "b"), markers(small).stream().map(r -> r[3]).toList());
        assertEquals(4, cell(small.resolve("paired-n.tsv"), 0, 1));
    }

    @Test void firstRetainedPanelFixesSignsEvenWhenFirstListedPanelFailedMaf() throws IOException {
        var common = new Site("second", 90, "G T", X);
        panel("panel", new Site("first", 2, "A C", "0000000000"), common);
        panel("reference", new Site("first", 2, "C A", X), common);
        panel("other", new Site("first", 2, "A C", Y), common);
        String panels = file("flip.tsv", PANELS + "base\tpanel\tNA\tNA\nref\treference\tNA\tNA\nrev\tother\tNA\tNA\n");
        Path bim = run(0, "bim", FULL, ".05", "--ld-panels", panels);
        Path aligned = run(0, "aligned", FULL, ".05", "--ld-panels", panels, "--allele-order", "first");
        assertEquals(-1, cell(matrix(bim, "rev", "whole").resolve("plink.ld"), 0, 1));
        for (String p : List.of("ref", "rev")) {
            Path m = matrix(aligned, p, "whole");
            assertEquals(1, cell(m.resolve("plink.ld"), 0, 1));
            assertEquals("C", markers(m).get(0)[6]);
        }
    }

    @Test void minorAndLittleEndianSquaredMatricesRetainPairCounts() throws IOException {
        panel("panel", new Site("first", 10, "G A", "2222222000"), new Site("second", 20, "C T", X));
        Path minor = matrix(run(0, "minor", FULL, ".05", "--allele-order", "minor"), "all", "whole");
        assertEquals("A", markers(minor).get(0)[6]);
        assertEquals("C", markers(minor).get(1)[6]);
        assertEquals(Math.sqrt(3.0 / 7), cell(minor.resolve("plink.ld"), 0, 1), 1e-12);
        Path bin = matrix(run(0, "bin", FULL, ".05", "--stat", "r2", "--encoding", "bin"), "all", "whole");
        assertEquals(-1L, Files.mismatch(minor.resolve("paired-n.tsv"), bin.resolve("paired-n.tsv")));
        var buf = ByteBuffer.wrap(Files.readAllBytes(bin.resolve("plink.ld.bin"))).order(ByteOrder.LITTLE_ENDIAN);
        assertEquals(4 * Double.BYTES, buf.remaining());
        for (double expected : new double[]{1, 3.0 / 7, 3.0 / 7, 1}) assertEquals(expected, buf.getDouble(), 1e-12);
        assertFalse(Files.exists(bin.resolve("plink.ld")));
    }

    @Test void disjointObservedSetsKeepUndefinedCellsAndZeroCounts() throws IOException {
        panel("panel", new Site("a", 10, "G A", "00022....."), new Site("b", 20, "C T", ".....00022"));
        Path out = run(0, "disjoint", FULL, ".05");
        Path m = matrix(out, "all", "whole");
        assertEquals(0, cell(m.resolve("paired-n.tsv"), 0, 1));
        assertTrue(Double.isNaN(cell(m.resolve("plink.ld"), 0, 1)));
        assertTrue(Double.isNaN(cell(m.resolve("plink.ld"), 1, 0)));
        assertEquals("2", region(out, "all", "whole")[8]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT).contains("undefined"));
    }

    @Test void inconsistentSharedMarkersFailWithoutPublishingEarlierMatrices() throws IOException {
        var common = new Site("second", 90, "G T", X);
        panel("panel", new Site("first", 2, "A C", X), common);
        panel("shifted", new Site("first", 3, "A C", Y), common);
        panel("mismatch", new Site("first", 2, "A T", Y), common);
        for (String other : List.of("shifted", "mismatch")) {
            String panels = file(other + ".panels", PANELS + "ref\tpanel\tNA\tNA\nalt\t" + other + "\tNA\tNA\n");
            run(2, "bad-" + other, FULL, ".05", "--ld-panels", panels, "--allele-order", "first");
        }
    }

    @Test void invalidRegionsAndIncompatibleOptionsFailAndAbsentInputsSkip() throws IOException {
        panel("panel", new Site("a", 2, "A C", X), new Site("b", 90, "G T", Y));
        run(2, "zero", "a\t1\t0\t1\n", ".05");
        run(2, "reverse", "a\t1\t100\t50\n", ".05");
        run(2, "duplicate", FULL + FULL, ".05");
        run(2, "nonauto", "a\t23\t1\t100\n", ".05");
        run(2, "missing-list", null, ".05");
        run(2, "missing-maf", FULL, null);
        run(2, "range", FULL, ".51");
        run(2, "table", FULL, ".05", "--ld-window-r2", "0.01");
        run(2, "decay", FULL, ".05", "--bin-bp", "1000");
        String index = file("later.tsv", PANELS + "ref\tpanel\tNA\tNA\nsecond\tmissing\tNA\tNA\n");
        run(2, "ambiguous", FULL, ".05", "--ld-panels", index, "--bfile", dir.resolve("panel").toString());
        Path missing = run(3, "absent", FULL, ".05", "--ld-panels", index);
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
