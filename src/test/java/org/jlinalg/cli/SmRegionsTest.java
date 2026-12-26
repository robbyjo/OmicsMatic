/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SmRegionsTest {
    @TempDir Path root;
    private static final String HEADER = "CHROMOSOME\tSTART\tEND\tELEMENT_ID\tSYMBOL\n";
    private static final String RESULT = "smregions.tsv.gz";

    @BeforeEach void inputs() throws IOException {
        Files.writeString(root.resolve("ref.fa"), ">chr1\n" + "A".repeat(24) + "\n");
        Files.writeString(root.resolve("e.tsv"), HEADER + "1\t5\t15\tgene\tGENE\n");
        Files.writeString(root.resolve("r.tsv"), HEADER + "1\t5\t7\thot\tGENE\n"
                + "1\t15\t17\tend\tGENE\n1\t5\t15\tall\tGENE\n1\t9\t14\tcold\tGENE\n"
                + "1\t7\t14\tdepleted\tGENE\n");
        Files.writeString(root.resolve("m.tsv"), "CHROMOSOME\tPOSITION\tREF\tALT\tSAMPLE\n"
                + "1\t5\tA\tG\ts1\n1\t6\tA\tC\ts2\n1\t7\tA\tT\ts3\n1\t15\tA\tC\ts4\n");
    }

    private Path run(String name, int expected, String... more) throws IOException {
        var out = root.resolve(name);
        var args = new ArrayList<>(List.of("smregions", "--mutations", root.resolve("m.tsv").toString(),
                "--reference", root.resolve("ref.fa").toString(), "--elements", root.resolve("e.tsv").toString(),
                "--regions", root.resolve("r.tsv").toString(), "--seed", "17", "--out", out.toString()));
        args.addAll(List.of(more));
        var log = new ByteArrayOutputStream();
        try (var writer = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, IntogenCli.run(args.toArray(String[]::new), writer, writer), log::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(out.resolve("work")));
        assertFalse(Files.exists(out.resolve("products")));
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 2 ? "FAIL2" : "SKIP3"));
            assertFalse(Files.exists(out.resolve(RESULT)));
            assertFalse(Files.exists(out.resolve("elements.tsv")));
        }
        return out;
    }

    private List<String> rows(Path out) throws IOException {
        try (var file = new GZIPInputStream(Files.newInputStream(out.resolve(RESULT)))) {
            return new String(file.readAllBytes(), StandardCharsets.UTF_8).lines().toList();
        }
    }

    @Test void seededRegionStatisticsAndSourceBoundary() throws IOException {
        Path out = run("default", 0);
        var lines = rows(out);
        assertEquals(4, lines.size());
        var hot = lines.get(1).split("\\t");
        assertEquals("hot", hot[0]);
        assertEquals("1.168", hot[4]);
        assertEquals(3.5779500739095007, Double.parseDouble(hot[5]), 1e-13);
        assertEquals(0.05855136245345037, Double.parseDouble(hot[6]), 1e-14);
        assertEquals(hot[6], hot[7]);
        assertEquals("end\tGENE\t4\t1\t0.0\tinf\t0.0\t0.0", lines.get(2));
        assertEquals("all\tGENE\t4\t4\t4.0\t\t\t", lines.get(3));
        assertTrue(Files.readString(out.resolve("elements.tsv")).contains("gene\t4\t1265576559\t5\t10\tsampled"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("undefined"));
        try (var table = IntogenTables.open(out.resolve(RESULT), List.of("HUGO_SYMBOL","P_VALUE","Q_VALUE"))) {
            var result = table.getRecords();
            assertEquals(3, result.size());
            assertEquals("GENE", result.get(0).get("HUGO_SYMBOL"));
        }
    }

    @Test void seededSamplingWithUniformNonzeroTripletWeight() throws IOException {
        var path = Files.writeString(root.resolve("sig.json"), "{\"AAA>C\":2,\"AAA>G\":2,\"AAA>T\":2}");
        var lines = rows(run("short", 0, "--sampling", "17", "--signature", path.toString()));
        assertEquals(14.0/17, Double.parseDouble(lines.get(1).split("\\t")[4]));
        assertEquals(lines, rows(run("repeat", 0, "--sampling", "17")));
    }

    @Test void zeroMassAndMinimumYieldHeadersAndWarnings() throws IOException {
        var path = Files.writeString(root.resolve("sig.json"), "{\"TCC>A\":0.7}");
        Path out = run("zero", 0, "--signature", path.toString());
        assertEquals(1, rows(out).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero background"));
        assertEquals(1, rows(run("limit", 0, "--muts-min", "5")).size());
    }

    @Test void undefinedOnlyAndUnsupportedPartitionsFailBeforePublication() throws IOException {
        Files.writeString(root.resolve("r.tsv"), HEADER + "1\t5\t15\tall\tGENE\n");
        run("undefined", 2);
        run("partitioned", 2, "--sampling", "50000000");
    }

    @Test void missingInputsSkipAndMalformedRequestsFail() throws IOException {
        run("none", 3, "--signature", root.resolve("missing.json").toString());
        run("bad", 2, "--sampling", "0");
        int i = 0;
        for (String json : List.of("{\"AAA>G\":-1}", "{\"AAA>G\":1,\"AAA>G\":2}", "{\"AAA>A\":3}",
                "{\"ACA>G\":\"1\"}", "[]", "{} false")) {
            var f = Files.writeString(root.resolve("bad.json"), json);
            run("invalid" + i++, 2, "--signature", f.toString());
        }
        Files.delete(root.resolve("ref.fa"));
        run("unavailable", 3);
    }
}
