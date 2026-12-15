/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class VcftoolsFstWindowsTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\n";
    private static final String FIXED_DIFFERENCE = "0/0\t0/0\t1/1\t1/1";
    private static final String SHARED = "0/0\t1/1\t0/0\t1/1";
    private static final String INVARIANT = "0/0\t0/0\t0/0\t0/0";

    private static String site(String chrom, int position, String calls) {
        return chrom + "\t" + position + "\t.\tA\tC\t.\tPASS\t.\tGT\t" + calls + "\n";
    }

    private int run(String name, String records, String... options) throws Exception {
        Path input = Files.writeString(root.resolve("control.vcf"), HEADER + records);
        Path a = Files.writeString(root.resolve("west"), "A\nB\n");
        Path b = Files.writeString(root.resolve("east"), "C\nD\n");
        var args = new ArrayList<>(List.of("fst-windows", "--input", input.toString(), "--pop1", a.toString(),
                "--pop2", b.toString(), "--out", root.resolve(name).toString()));
        args.addAll(List.of(options));
        var stream = new PrintStream(messages);
        return VcftoolsCli.run(args.toArray(String[]::new), stream, stream);
    }

    @Test void usesDefinedSiteCountsAndRatiosOfSumsAcrossOverlappingWindows() throws Exception {
        String records = site("1", 1, FIXED_DIFFERENCE) + site("1", 5, INVARIANT)
                + site("1", 10, SHARED) + site("1", 11, FIXED_DIFFERENCE)
                + site("1", 15, INVARIANT) + site("2", 1, SHARED);
        assertEquals(0, run("windows", records, "--window", "10", "--step", "5"), messages.toString());
        var lines = Files.readAllLines(root.resolve("windows/windows.tsv"));
        assertEquals("CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tWEIGHTED_FST\tMEAN_FST", lines.get(0));
        assertEquals(5, lines.size());
        for (int i = 1; i <= 2; i++) {
            var cells = lines.get(i).split("\t");
            assertArrayEquals(new String[]{"1", i == 1 ? "1" : "6", i == 1 ? "10" : "15", "2"},
                    java.util.Arrays.copyOf(cells, 4));
            assertEquals(1.0 / 3, Double.parseDouble(cells[4]), 1e-14);
            assertEquals(0, Double.parseDouble(cells[5]), 1e-14);
        }
        assertEquals("1\t11\t20\t1\t1.0\t1.0", lines.get(3));
        assertEquals("2\t1\t10\t1\t-1.0\t-1.0", lines.get(4));
        assertEquals(0, run("filtered", records, "--window", "10", "--step", "5", "--min-sites", "2"));
        assertEquals(lines.subList(0, 3), Files.readAllLines(root.resolve("filtered/windows.tsv")));
        assertEquals(Files.readString(root.resolve("windows/summary.tsv")), Files.readString(root.resolve("filtered/summary.tsv")));
    }

    @Test void handlesDistantSitesAndNormalizesOversizedStep() throws Exception {
        String records = site("1", 1, FIXED_DIFFERENCE) + site("1", Integer.MAX_VALUE, FIXED_DIFFERENCE);
        assertEquals(0, run("distant", records, "--window", "10", "--step", "50"));
        var rows = Files.readAllLines(root.resolve("distant/windows.tsv"));
        assertEquals(3, rows.size());
        assertTrue(rows.get(2).startsWith("1\t2147483641\t2147483650\t1\t"));
    }

    @Test void warnsWhenNoWindowIsEligibleAndRejectsUnsortedRecords() throws Exception {
        assertEquals(0, run("empty", site("1", 1, INVARIANT), "--window", "10"));
        assertEquals(1, Files.readAllLines(root.resolve("empty/windows.tsv")).size());
        assertTrue(Files.readString(root.resolve("empty/WARNINGS.md")).contains("No FST windows passed"));
        assertEquals(2, run("unsorted", site("1", 10, FIXED_DIFFERENCE) + site("1", 1, SHARED), "--window", "5"));
        assertFalse(Files.exists(root.resolve("unsorted/windows.tsv")));
        assertEquals(2, run("repeated", site("1", 1, SHARED) + site("2", 1, SHARED) + site("1", 2, SHARED), "--window", "5"));
        assertFalse(Files.exists(root.resolve("repeated/windows.tsv")));
    }
}
