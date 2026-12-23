/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Document;
import org.w3c.dom.Element;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class GseaPlotCliTest {
    @TempDir Path dir;
    private Path ranking, memberships, results;

    @BeforeEach void setup() throws IOException {
        ranking = Files.writeString(dir.resolve("ranked genes.tsv"), "gene\tstatistic\nA\t3\nC\t2\nB\t2\nD\t-1\n");
        memberships = Files.writeString(dir.resolve("gene sets.tsv"),
                "term\tgene\nSet.1\tA\nSet.1\tD\nSet.1\tX\nset.1\tB\nSet.10\tC\n");
        results = Files.writeString(dir.resolve("study results.tsv"),
                "ID\tenrichmentScore\tcondition\nSet.1\t0.75\tone\nSet.1\t-0.25\ttwo\nset.1\t0.2\ttwo\n");
    }

    private Path run(int code, String... settings) throws IOException {
        Path dest = dir.resolve("plot " + UUID.randomUUID());
        var args = new ArrayList<>(List.of("enrichment-tools", "gseaplot", "--ranking", ranking.toString(),
                "--memberships", memberships.toString(), "--term", "Set.1", "--out", dest.toString()));
        args.addAll(List.of(settings));
        args.addAll(List.of("--no-config", "--no-log"));
        var capture = new ByteArrayOutputStream();
        try (var stream = new PrintStream(capture, true, UTF_8)) {
            assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), capture::toString);
        }
        String status = Files.readString(dest.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertFalse(Files.exists(dest.resolve("work")));
        String manifest = Files.readString(dest.resolve("manifest.yaml"));
        for (String name : List.of("curve.tsv", "summary.tsv", "plot.svg")) {
            Path product = dest.resolve(name);
            assertEquals(code == 0, Files.isRegularFile(product), name);
            if (code == 0) assertTrue(manifest.contains(FollowupSupport.hash(product)), name);
        }
        if (code == 0) {
            assertTrue(manifest.contains(FollowupSupport.hash(ranking)));
            assertTrue(manifest.contains(FollowupSupport.hash(memberships)));
            if (args.contains("--results")) assertTrue(manifest.contains(FollowupSupport.hash(results)));
        } else {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(capture.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        }
        return dest;
    }

    private static void assertSummary(Path dir, int hits, double es, double reported, int marker) throws IOException {
        var rows = Files.readAllLines(dir.resolve("summary.tsv"));
        assertEquals(2, rows.size());
        assertEquals("term\tranked\thits\tcomputed_es\treported_es\tmarker_rank", rows.get(0));
        String[] cells = rows.get(1).split("\t", -1);
        assertEquals(6, cells.length);
        assertEquals("Set.1", cells[0]);
        assertEquals("4", cells[1]);
        assertEquals(hits, Integer.parseInt(cells[2]));
        assertEquals(es, Double.parseDouble(cells[3]), 1e-15);
        assertEquals(reported, Double.parseDouble(cells[4]), 1e-15);
        assertEquals(marker, Integer.parseInt(cells[5]));
    }

    private static Document svg(Path dir) throws Exception {
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        return factory.newDocumentBuilder().parse(dir.resolve("plot.svg").toFile());
    }

    private static Element element(Document svg, String id) {
        var nodes = svg.getElementsByTagName("*");
        for (int i = 0; i < nodes.getLength(); i++) {
            var e = (Element) nodes.item(i);
            if (id.equals(e.getAttribute("id"))) return e;
        }
        return null;
    }

    @Test void reportedMarkerCanBeAMissAndTiedRanksStayInOriginalOrder() throws Exception {
        String title = "β <A & B> \"one\"";
        Files.writeString(memberships, "Set.1\tA\n", StandardOpenOption.APPEND);
        Path dest = run(0, "--reported-es", "0.2", "--title", title);
        String warnings = Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("1 tied steps"));
        assertTrue(warnings.contains("1 unranked genes"));
        assertTrue(warnings.contains("1 repeated memberships"));
        assertTrue(warnings.contains("Reported ES differs"));
        assertSummary(dest, 2, 0.75, 0.2, 2);
        var curve = Files.readAllLines(dest.resolve("curve.tsv"));
        assertEquals(5, curve.size());
        assertEquals("rank\tgene\tstatistic\thit\trunningScore\tymin\tymax", curve.get(0));
        double[] scores = {0.75, 0.25, -0.25, 0};
        double[] metrics = {3, 2, 2, -1};
        for (int i = 0; i < 4; i++) {
            String[] cells = curve.get(i + 1).split("\t", -1);
            boolean hit = i == 0 || i == 3;
            assertEquals(7, cells.length);
            assertEquals(i + 1, Integer.parseInt(cells[0]));
            assertEquals(List.of("A", "C", "B", "D").get(i), cells[1]);
            assertEquals(metrics[i], Double.parseDouble(cells[2]));
            assertEquals(Boolean.toString(hit), cells[3]);
            assertEquals(scores[i], Double.parseDouble(cells[4]), 1e-15);
            assertEquals(hit ? -0.05 : 0, Double.parseDouble(cells[5]), 1e-15);
            assertEquals(hit ? 0.05 : 0, Double.parseDouble(cells[6]), 1e-15);
        }
        Document figure = svg(dest);
        assertEquals(title, figure.getElementsByTagName("title").item(0).getTextContent());
        assertNotNull(element(figure, "preranked"));
        assertNotNull(element(figure, "runningScore"));
        assertEquals("2", element(figure, "es-marker").getAttribute("data-rank"));
    }

    @Test void selectsExactConditionAndHidesUnusedPanel() throws Exception {
        Path dest = run(0, "--results", results.toString(), "--condition", "two", "--by", "runningScore");
        assertSummary(dest, 2, 0.75, -0.25, 3);
        Document figure = svg(dest);
        assertNull(element(figure, "preranked"));
        assertNotNull(element(figure, "runningScore"));
        assertEquals("3", element(figure, "es-marker").getAttribute("data-rank"));
    }

    @Test void nativeResultsAndPrerankedOnlyUseExactTerm() throws Exception {
        Files.writeString(results, "term\tenrichment_score\nSet.10\t0.2\nset.1\t0.4\nSet.1\t0.9\n");
        Path dest = run(0, "--results", results.toString(), "--exponent", "2", "--by", "preranked");
        assertSummary(dest, 2, 0.9, 0.9, 1);
        Document figure = svg(dest);
        assertNotNull(element(figure, "preranked"));
        assertNull(element(figure, "runningScore"));
        assertNull(element(figure, "es-marker"));
    }

    @Test void reportedScoresMustResolveToExactlyOneRecord() throws IOException {
        run(2);
        run(2, "--reported-es", "0.1", "--results", results.toString());
        run(2, "--results", results.toString());
        run(2, "--results", results.toString(), "--condition", "TWO");
        Files.writeString(results, "Set.1\t0.75\tone\n", StandardOpenOption.APPEND);
        run(2, "--results", results.toString(), "--condition", "one");
        Files.writeString(results, "term\tenrichment_score\nSet.10\t0.3\nset.1\t0.2\n");
        run(2, "--results", results.toString());
        Files.writeString(results, "ID\tenrichmentScore\tterm\tenrichment_score\nSet.1\t0.2\tSet.1\t0.2\n");
        run(2, "--results", results.toString());
        Files.writeString(results, "ID\tNES\nSet.1\t0.75\n");
        run(2, "--results", results.toString());
    }

    @Test void noOverlapAndNoMissAreInvalid() throws IOException {
        Files.writeString(memberships, "term\tgene\nSet.1\ta\nSet.1\tX\nset.1\tA\n");
        run(2, "--reported-es", "0.2");
        Files.writeString(memberships, "term\tgene\nSet.1\tA\nSet.1\tB\nSet.1\tC\nSet.1\tD\n");
        run(2, "--reported-es", "0.2");
    }

    @Test void zeroMassRequiresAnUnweightedRunWithFirstClosestMarker() throws IOException {
        Files.writeString(ranking, "gene\tstatistic\nA\t0\nC\t0\nD\t0\nB\t0\n");
        run(2, "--reported-es", "0.5");
        assertSummary(run(0, "--reported-es", "0.5", "--exponent", "0"), 2, 0.5, 0.5, 1);
    }

    @Test void malformedOrderNamesStatisticsAndWidthsFailWithoutPartialResults() throws IOException {
        for (String rows : List.of("A\t3\nC\t1\nB\t2\nD\t-1\n", "A\t3\nC\t2\nC\t2\nD\t-1\n",
                "A\t3\nC\tNaN\nD\t-1\n", "A\t3\nB\t2\textra\nD\t-1\n")) {
            Files.writeString(ranking, "gene\tstatistic\n" + rows);
            run(2, "--reported-es", "0.75");
        }
    }

    @Test void invalidPlotSettingsFail() throws IOException {
        run(2, "--reported-es", "NaN");
        run(2, "--reported-es", "1.2");
        run(2, "--reported-es", "0.2", "--exponent", "-1");
        run(2, "--reported-es", "0.2", "--by", "both");
    }

    @Test void unavailableInputsSkipWithAnAction() throws IOException {
        run(3, "--results", dir.resolve("absent.tsv").toString());
        ranking = dir.resolve("missing ranking.tsv");
        run(3, "--reported-es", "0.2");
    }
}
