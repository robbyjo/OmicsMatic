/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class GlandDensityTest {
    @TempDir Path dir;
    private int runNumber;
    private static final String HEADER = "image\tgland\tgroup\tarea_um2\tphenotype\tcount\n";
    private static final String DATA = """
            A\tc1\tcontrol\t1\tX\t1
            A\tc2\tcontrol\t3\tX\t9
            A\tm1\tMUC6+\t2\tX\t0
            A\tm2\tMUC6+\t1\tX\t2
            B\tc1\tcontrol\t2\tX\t12
            B\tm1\tMUC6+\t3\tX\t6
            C\tc1\tcontrol\t1\tX\t4
            C\tc2\tcontrol\t1\tX\t6
            C\tc3\tcontrol\t1\tX\t8
            C\tm1\tMUC6+\t1\tX\t6
            C\tm2\tMUC6+\t1\tX\t8
            """;

    private Path invoke(int expected, String rows, String... options) throws IOException {
        Path input = dir.resolve("data" + ++runNumber + ".tsv"), out = dir.resolve("out" + runNumber);
        if (rows != null) Files.writeString(input, HEADER + rows);
        var args = new ArrayList<>(List.of("density", "--format", "tsv", "--input", input.toString(),
                "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            int code = GlandRoiCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString());
        }
        if (expected != 0) {
            String label = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(label));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(label));
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    private Map<String,Map<String,String>> results(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("results.tsv"));
        String[] header = lines.get(0).split("\t");
        var table = new TreeMap<String,Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var values = line.split("\t", -1);
            assertEquals(header.length, values.length);
            var row = new HashMap<String,String>();
            for (int j=0; j<header.length; j++) row.put(header[j], values[j]);
            String key = String.join("/", row.get("scope"), row.get("image"), row.get("phenotype"), row.get("method"));
            assertNull(table.put(key, row), key);
        }
        return table;
    }

    private void check(Map<String,String> row, String field, double value) {
        assertEquals("ok", row.get("status"));
        assertEquals(value, Double.parseDouble(row.get(field)), 1e-10, field);
    }

    private void skipped(Map<String,String> row) {
        assertEquals("skipped", row.get("status"));
        assertEquals("NA", row.get("p"));
    }

    @Test void welchUsesEachGlandAndPairedMeansGiveEachImageOneVote() throws IOException {
        var out = invoke(0, DATA, "--exclude-image", "C");
        var rows = results(out);
        assertEquals(7, rows.size());
        var all = rows.get("all/ALL/X/welch");
        check(all, "n_control", 6);
        check(all, "n_muc6", 5);
        check(all, "mean_control", 14.0/3);
        check(all, "mean_muc6", 18.0/5);
        double a = 47.0/45, b = 54.0/25;
        check(all, "se", Math.sqrt(a+b));
        check(all, "df", (a+b)*(a+b)/(a*a/5 + b*b/4));
        check(rows.get("by_image/A/X/welch"), "p", 1-1/Math.sqrt(5));
        skipped(rows.get("by_image/B/X/welch"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());

        // Image differences are 1, 4 and -1, including the singleton pair in B.
        var paired = rows.get("all/ALL/X/paired");
        check(paired, "n_control", 3);
        check(paired, "n_muc6", 3);
        check(paired, "difference", 4.0/3);
        check(paired, "df", 2);
        check(paired, "t", 4/Math.sqrt(19));
        check(paired, "p", 1-4/Math.sqrt(54));
        check(rows.get("excluded/C/X/paired"), "p", 2*Math.atan(0.6)/Math.PI);
        check(rows.get("excluded/C/X/welch"), "n_control", 3);
    }

    @Test void pairedResultsMatchByImageEvenWithDifferentGroupOrders() throws IOException {
        var lines = new ArrayList<>(DATA.lines().toList());
        Collections.shuffle(lines, new Random(71));
        var rows = results(invoke(0, String.join("\n", lines) + "\n"));
        check(rows.get("all/ALL/X/paired"), "p", 1-4/Math.sqrt(54));
    }

    @Test void unmatchedImageDoesNotSilentlyDropFromPairing() throws IOException {
        var rows = results(invoke(0, DATA + "D\tc1\tcontrol\t1\tX\t7\n", "--exclude-image", "D"));
        skipped(rows.get("all/ALL/X/paired"));
        check(rows.get("all/ALL/X/welch"), "n_control", 7);
        check(rows.get("excluded/D/X/paired"), "df", 2);
    }

    @Test void constantPhenotypeIsSkippedIndependently() throws IOException {
        String constant = DATA.replaceAll("\tX\t[0-9]+", "\tY\t0");
        var rows = results(invoke(0, DATA + constant));
        skipped(rows.get("all/ALL/Y/welch"));
        skipped(rows.get("all/ALL/Y/paired"));
        check(rows.get("all/ALL/X/paired"), "df", 2);
    }

    @Test void missingInput() throws IOException { invoke(3, null); }
    @Test void unknownExclusion() throws IOException { invoke(2, DATA, "--exclude-image", "absent"); }
    @Test void duplicateGlandMeasurement() throws IOException { invoke(2, DATA + DATA.lines().findFirst().orElseThrow() + "\n"); }
    @Test void incompletePhenotypeGrid() throws IOException { invoke(2, DATA + "B\tc1\tcontrol\t2\tY\t0\n"); }

    @ParameterizedTest @ValueSource(strings={"MUC6+\t2", "control\t3"})
    void inconsistentGlandMetadata(String replacement) throws IOException {
        String other = DATA.replace("\tX\t", "\tY\t").replace("B\tc1\tcontrol\t2", "B\tc1\t" + replacement);
        invoke(2, DATA + other);
    }

    @ParameterizedTest @ValueSource(strings={"control\t0\tX\t1", "control\tNaN\tX\t1",
            "control\t1\tX\t-1", "control\t1\tX\t1.5", "unknown\t1\tX\t1"})
    void malformedMeasurement(String value) throws IOException {
        invoke(2, DATA + "A\tbad\t" + value + "\n");
    }
}
