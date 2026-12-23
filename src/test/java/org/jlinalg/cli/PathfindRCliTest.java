/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class PathfindRCliTest {
    @TempDir Path dir;
    private Path input, pin, gmt, networks;

    @BeforeEach void setup() throws IOException {
        input = Files.writeString(dir.resolve("adjusted values.tsv"),
                "Gene.symbol\tlogFC\tadj.P.Val\nA\t1\t0.01\nB\t-2\t0.02\nC\t3\t0.05\nD\t1\t0.8\n");
        var links = new StringBuilder();
        for (char g = 'A'; g < 'T'; g++) links.append(g).append("\tpp\t").append((char) (g+1)).append('\n');
        pin = Files.writeString(dir.resolve("interaction graph.sif"), links);
        gmt = Files.writeString(dir.resolve("terms.gmt"), "one\tFirst term\tA\tB\tC\n");
        networks = Files.writeString(dir.resolve("search results.tsv"), "iteration\tscore\tgenes\n1\t10\tA,B,C\n");
    }

    private Path run(int status, String mode, Path source, String... settings) throws IOException {
        Path dest = dir.resolve("comparison " + UUID.randomUUID());
        var args = new ArrayList<>(List.of("enrichment-tools", "pathfindr", "--input", input.toString(),
                "--pin", pin.toString(), "--gmt", gmt.toString(), mode, source.toString(),
                "--min-size", "2", "--out", dest.toString()));
        args.addAll(List.of(settings));
        args.addAll(List.of("--no-config", "--no-log"));
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture, true, UTF_8)) {
            assertEquals(status, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), capture::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + status));
        assertFalse(Files.exists(dest.resolve("work")));
        for (String name : List.of("processed", "networks", "filters", "hits", "iterations", "summary"))
            assertEquals(status == 0, Files.isRegularFile(dest.resolve(name + ".tsv")), name);
        if (status != 0) {
            String marker = status == 3 ? "SKIP3" : "FAIL2";
            assertTrue(capture.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        }
        return dest;
    }

    private static String[] summary(Path dest) throws IOException {
        var lines = Files.readAllLines(dest.resolve("summary.tsv"));
        assertEquals(2, lines.size());
        assertEquals("ID\tTerm_Description\tFold_Enrichment\toccurrence\tsupport\tlowest_p\thighest_p"
                + "\tUp_regulated\tDown_regulated\tnon_Signif_Snw_Genes", lines.get(0));
        var fields = lines.get(1).split("\t", -1);
        assertEquals(10, fields.length);
        assertEquals("one", fields[0]);
        assertEquals("First term", fields[1]);
        return fields;
    }

    @Test void exactOverlapAndInputCutoff() throws IOException {
        Path dest = run(0, "--networks", networks, "--quantile", "-1");
        String[] fields = summary(dest);
        assertEquals(20.0 / 3, Double.parseDouble(fields[2]), 1e-10);
        assertEquals("1", fields[3]);
        assertEquals(1, Double.parseDouble(fields[4]));
        // One of C(20, 3) triples matches all three term genes.
        assertEquals(1.0 / 1140, Double.parseDouble(fields[5]), 1e-14);
        assertEquals(fields[5], fields[6]);
        assertEquals("A, C", fields[7]);
        assertEquals("B", fields[8]);
        assertEquals(4, Files.readAllLines(dest.resolve("processed.tsv")).size());
    }

    @Test void medianSupportAndCorrectionIncludeUnhitTerms() throws IOException {
        Files.writeString(gmt, "two\tOther term\tH\tI\tJ\n", StandardOpenOption.APPEND);
        Files.writeString(networks, "1\t9\tA,B,D,E,F\n2\t11\tA,B,C,D\n", StandardOpenOption.APPEND);
        Path dest = run(0, "--networks", networks, "--quantile", "-1", "--adjust", "bonferroni");
        String[] fields = summary(dest);
        assertEquals("2", fields[3]);
        assertEquals(0.75, Double.parseDouble(fields[4]), 1e-15);
        assertEquals(2.0 / 1140, Double.parseDouble(fields[5]), 1e-14);
        assertEquals(8.0 / 1140, Double.parseDouble(fields[6]), 1e-14);
        assertEquals(4, Files.readAllLines(dest.resolve("filters.tsv")).size());
        assertEquals(3, Files.readAllLines(dest.resolve("iterations.tsv")).size());
        assertEquals(3, Files.readAllLines(dest.resolve("hits.tsv")).size());
    }

    @Test void suppliedAliasRowsRestorePinGene() throws IOException {
        Files.writeString(input, Files.readString(input).replace("\nC\t", "\nOLD\t"));
        Path alias = Files.writeString(dir.resolve("mapping.tsv"), "alias\tsymbol\nOLD\tCURRENT\nC\tCURRENT\n");
        String[] fields = summary(run(0, "--networks", networks, "--quantile", "-1", "--aliases", alias.toString()));
        assertEquals("A, C", fields[7]);
        assertEquals(20.0 / 3, Double.parseDouble(fields[2]), 1e-10);
    }

    @Test void noHitsProducesHeaderAndWarning() throws IOException {
        // The single network does not exceed its own default 80th percentile.
        Path dest = run(0, "--networks", networks);
        for (String name : List.of("hits", "iterations", "summary"))
            assertEquals(1, Files.readAllLines(dest.resolve(name + ".tsv")).size(), name);
        assertFalse(Files.readString(dest.resolve("WARNINGS.md")).isBlank());
    }

    @Test void missingSearchJarSkips() throws IOException {
        run(3, "--search-jar", dir.resolve("absent.jar"));
    }

    @Test void invalidSearchJarFails() throws IOException {
        run(2, "--search-jar", Files.writeString(dir.resolve("invalid.jar"), "Invalid archive\n"));
    }

    @Test void invalidInputAndGappedIterationsFail() throws IOException {
        Files.writeString(networks, "3\t8\tA,B,C\n", StandardOpenOption.APPEND);
        run(2, "--networks", networks, "--quantile", "-1");
        Files.writeString(networks, "iteration\tscore\tgenes\n1\t10\tA,B,C\n");
        Files.writeString(input, "Gene.symbol\tlogFC\tadj.P.Val\nA\t1\t-0.1\nB\t-2\t0.02\nC\t3\t0.03\n");
        run(2, "--networks", networks, "--quantile", "-1");
    }
}
