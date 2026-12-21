/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class BaktaCountsTest {
    @TempDir Path dir;

    private static final String HEADER = """
            # Annotated with Bakta
            # Software: v1.8.1
            # Database: v5.0, full
            # DOI: 10.1099/mgen.0.000685
            # URL: github.com/oschwengers/bakta
            #Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs
            """;
    private static final String SUMMARY = """
            tRNAs: 2
            tmRNAs: 0
            rRNAs: 1
            ncRNAs: 0
            ncRNA regions: 1
            Software: v1.8.1
            Database: v5.0, full
            """;
    private static final String TABLE = "bin\tCompleteness_CheckM2\tContamination_CheckM2\tbakta_tRNA_all"
            + "\tbakta_tRNA_uniq\tbakta_16S\tbakta_23S\tbakta_5S\tbarrnap_16S\tbarrnap_23S\tbarrnap_5S"
            + "\tuniq_trna_arc\tMAG_status\tgtdb_classification\n";

    private Path file(String name, String data) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var zip = new GZIPOutputStream(Files.newOutputStream(path))) { zip.write(data.getBytes(UTF_8)); }
        } else Files.writeString(path, data);
        return path;
    }

    private Path run(int expected, String op, Path input, String... extra) throws IOException {
        Path out = Files.createTempDirectory(dir, "case").resolve("output");
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, Checkm2Cli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(UTF_8));
        }
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertFalse(warnings.isBlank());
        if (expected != 0) {
            assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
            for (String name : List.of("counts.tsv", "screens.tsv", "summary.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static String feature(String type, String product) {
        return "X\t" + type + "\t1\t2\t+\t\t\t" + product + "\t\n";
    }

    @Test void gzipCountsExactTypesIncludingRepeatedAndPseudoRows() throws IOException {
        String row = feature("tRNA", "(pseudo) label");
        var input = file("features.tsv.gz", HEADER + row + row + feature("rRNA", "")
                + feature("ncRNA-region", "rRNA") + feature("cds", "tmRNA"));
        Path out = run(0, "bakta-counts", input, "--summary", file("counts.txt", SUMMARY).toString());
        assertEquals(List.of("type\tobserved\treported\tmatch", "tRNA\t2\t2\ttrue", "tmRNA\t0\t0\ttrue",
                "rRNA\t1\t1\ttrue", "ncRNA\t0\t0\ttrue", "ncRNA-region\t1\t1\ttrue"),
                Files.readAllLines(out.resolve("counts.tsv")));
    }

    @Test void absentSummaryDoesNotImplyAgreement() throws IOException {
        var input = file("data.tsv", HEADER + feature("tmRNA", "tRNA") + feature("ncRNA", ""));
        Path out = run(0, "bakta-counts", input);
        assertEquals(List.of("type\tobserved\treported\tmatch", "tRNA\t0\tNA\tNA", "tmRNA\t1\tNA\tNA",
                "rRNA\t0\tNA\tNA", "ncRNA\t1\tNA\tNA", "ncRNA-region\t0\tNA\tNA"),
                Files.readAllLines(out.resolve("counts.tsv")));
    }

    @Test void rejectInvalidVersionShapeAndConflictingTotals() throws IOException {
        String data = HEADER + feature("tRNA", "").repeat(2) + feature("rRNA", "") + feature("ncRNA-region", "");
        for (String bad : List.of(data.replace("v1.8.1", "v1.8.10"), data.replace("full", "light"), data + "X\ttRNA\n"))
            run(2, "bakta-counts", file("bad.tsv", bad));
        var input = file("data.tsv", data);
        for (String bad : List.of(SUMMARY.replace("regions: 1", "regions: 0"), SUMMARY + "rRNAs: 1\n",
                SUMMARY.replace("tRNAs: 2", "tRNAs: -2"), SUMMARY.replace("v5.0", "v5.1")))
            run(2, "bakta-counts", input, "--summary", file("bad.txt", bad).toString());
        run(3, "bakta-counts", input, "--summary", dir.resolve("missing.txt").toString());
        run(3, "p054-quality", dir.resolve("missing.tsv"));
    }

    private static String example(String id, String scores) {
        return id + "\t" + scores + "\t30\t18\t1\t1\t1\t0\t0\t0\t0\tMQ\td__Bacteria;p__X\n";
    }

    @Test void strictHighAndInclusiveMediumBoundariesKeepReportedStatus() throws IOException {
        String data = TABLE + example("A", "90\t4.99") + example("B", "90.01\t5")
                + example("C", "90.01\t4.99") + example("D", "50\t9.99")
                + example("E", "49.99\t0") + example("F", "99\t10");
        Path out = run(0, "p054-quality", file("table.tsv.gz", data));
        assertTrue(Files.size(out.resolve("summary.tsv")) > 0);
        try (var table = IntogenTables.open(out.resolve("screens.tsv"), List.of("bin", "named_screen", "reported"))) {
            var rows = table.getRecords();
            assertEquals(List.of("MQ", "MQ", "HQ", "MQ", "BELOW", "BELOW"),
                    rows.stream().map(row -> row.get("named_screen")).toList());
            assertTrue(rows.stream().allMatch(row -> row.get("reported").equals("MQ")));
        }
    }

    @Test void unionUsesEachMarkerButNeverBorrowsTheOtherUniqueCount() throws IOException {
        String data = TABLE
                + "A\t95\t1\t40\t21\t1\t0\t1\t0\t1\t0\t0\tHQ\td__Bacteria;p__X\n"
                + "B\t95\t1\t40\t17\t1\t1\t1\t1\t1\t1\t21\tMQ\td__Bacteria;p__X\n"
                + "C\t95\t1\t40\t0\t0\t0\t0\t1\t1\t1\t18\tHQ\td__Archaea;p__X\n"
                + "D\t95\t1\t40\t21\t1\t1\t1\t1\t1\t1\t17\tMQ\td__Archaea;p__X\n";
        Path out = run(0, "p054-quality", file("table.tsv", data));
        try (var table = IntogenTables.open(out.resolve("screens.tsv"), List.of("bin", "named_screen",
                "union_screen", "noncanonical_unique"))) {
            var rows = table.getRecords();
            assertEquals(List.of("MQ", "MQ", "HQ", "MQ"), rows.stream().map(r -> r.get("named_screen")).toList());
            assertEquals(List.of("HQ", "MQ", "HQ", "MQ"), rows.stream().map(r -> r.get("union_screen")).toList());
            assertEquals(List.of("true", "false", "false", "false"),
                    rows.stream().map(r -> r.get("noncanonical_unique")).toList());
        }
    }

    @Test void rejectLateInvalidGroupDuplicateBinOrInvalidCounts() throws IOException {
        String first = example("A", "92\t1"), next = example("B", "92\t1");
        for (String bad : List.of(first, next.replace("Bacteria", "Unknown"), next.replace("MQ", "guess"),
                next.replace("18", "-1"), next.replace("18", "2.5"), example("B", "NaN\t1")))
            run(2, "p054-quality", file("bad.tsv", TABLE + first + bad));
    }
}
