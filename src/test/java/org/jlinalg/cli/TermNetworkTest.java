/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonParser;
import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TermNetworkTest {
    @TempDir Path dir;
    private static final String HEADER = "cluster\tTerm\tCount\tGenes\tBenjamini\n";
    private static final String FIRST = "2\tGO:0000001~Alpha\t3\tA, B, C\t0.001\n";
    private static final String HALF = "5\tGO:0000002~Beta\t3\tB,C,D\t0.02\n";
    private static final String NODES = "id\tlabel\tcluster\tclusters\tadjusted_p\tgenes\tdegree\tdiameter\tcolor\tx\ty";
    private static final String EDGES = "source\ttarget\tshared\tunion\tjaccard\twidth";
    private int next;

    private Path input(String contents) throws IOException {
        return Files.writeString(dir.resolve("terms.tsv"), contents);
    }

    private Path run(int code, Path file, String clusters, String threshold, String column) throws IOException {
        Path out = dir.resolve("network-" + next++);
        String[] args = {"--input", file.toString(), "--clusters", clusters, "--threshold", threshold,
                "--adjusted", column, "--out", out.toString()};
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages)) {
            assertEquals(code, TermNetwork.run(args, log, log), messages::toString);
        }
        if (code != 0) {
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(code == 3 ? "SKIP3" : "FAIL2"), warnings);
            for (String product : List.of("nodes.tsv", "edges.tsv", "network.cyjs", "network.svg"))
                assertFalse(Files.exists(out.resolve(product)), product);
        }
        return out;
    }

    private Path run(int code, Path file) throws IOException {
        return run(code, file, "10", "0.5", "Benjamini");
    }

    private static Map<String,String[]> nodes(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("nodes.tsv"));
        assertEquals(NODES, lines.get(0));
        Map<String,String[]> rows = new HashMap<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(11, row.length, line);
            assertNull(rows.put(row[0], row), line);
            assertTrue(Double.parseDouble(row[7]) > 0);
            assertFalse(row[8].isBlank());
            assertTrue(Double.isFinite(Double.parseDouble(row[9])));
            assertTrue(Double.isFinite(Double.parseDouble(row[10])));
        }
        return rows;
    }

    private static List<String> edges(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("edges.tsv"));
        assertEquals(EDGES, lines.get(0));
        return lines.subList(1, lines.size());
    }

    @Test void strictThresholdUsesExactDecimalBeforeRounding() throws Exception {
        Path file = input(HEADER + FIRST + HALF);
        for (String threshold : List.of("0.50000000000000000001", "0.5", "1")) {
            Path out = run(0, file, "5", threshold, "Benjamini");
            assertTrue(edges(out).isEmpty());
            assertEquals(2, nodes(out).size());
            for (String[] row : nodes(out).values()) assertEquals("0", row[6]);
        }
        var selected = edges(run(0, file, "5", "0.49999999999999999999", "Benjamini"));
        assertEquals(1, selected.size());
        String[] row = selected.get(0).split("\t", -1);
        assertEquals(6, row.length);
        assertEquals(Set.of("GO:0000001", "GO:0000002"), Set.of(row[0], row[1]));
        assertEquals("2", row[2]);
        assertEquals("4", row[3]);
        assertEquals(0, new BigDecimal("0.5").compareTo(new BigDecimal(row[4])));
        assertTrue(Double.parseDouble(row[5]) > 0);
    }

    @Test void mergeAcrossRanksKeepsOneNodeAndNoParallelEdgesOrLoops() throws Exception {
        Path file = input(HEADER + "10\tGO:0000001~Alpha\t3\tA, B, C\t0.001\n" + FIRST
                + "6\tGO:0000002~Beta\t2\t B , C \t0.02\n"
                + "8\tGO:0000003~Isolated\t3\ta,b,c\t1\n"
                + "11\tGO:0000004~Excluded\t3\tA,B,C\t0.04\n");
        Path out = run(0, file);
        var n = nodes(out);
        assertEquals(Set.of("GO:0000001", "GO:0000002", "GO:0000003"), n.keySet());
        var alpha = n.get("GO:0000001");
        assertEquals("Alpha", alpha[1]);
        assertEquals("2", alpha[2]);
        assertEquals("2,10", alpha[3]);
        assertEquals(0, new BigDecimal("0.001").compareTo(new BigDecimal(alpha[4])));
        assertEquals("3", alpha[5]);
        assertEquals("1", alpha[6]);
        assertEquals("1", n.get("GO:0000002")[6]);
        assertEquals("0", n.get("GO:0000003")[6]);
        assertEquals(1, edges(out).size());
        String[] edge = edges(out).get(0).split("\t");
        assertEquals(Set.of("GO:0000001", "GO:0000002"), Set.of(edge[0], edge[1]));
        assertEquals("2", edge[2]);
        assertEquals("3", edge[3]);
        var js = JsonParser.parseString(Files.readString(out.resolve("network.cyjs"))).getAsJsonObject();
        assertTrue(js.has("style") && js.has("layout"));
        var elements = js.getAsJsonObject("elements");
        assertEquals(3, elements.getAsJsonArray("nodes").size());
        assertEquals(1, elements.getAsJsonArray("edges").size());
    }

    @Test void gzipAndAlternateAdjustedColumnsRequireOnlyTheChosenColumn() throws Exception {
        for (String field : List.of("FDR", "Bonferroni")) {
            Path file = dir.resolve(field + ".tsv.gz");
            try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
                gzip.write((HEADER.replace("Benjamini", field) + FIRST + HALF).getBytes(StandardCharsets.UTF_8));
            }
            Path out = run(0, file, "2", "0", field);
            assertEquals(Set.of("GO:0000001"), nodes(out).keySet());
            assertTrue(edges(out).isEmpty());
        }
    }

    @Test void labelRemainsLiteralTextInParsedSvgAndJson() throws Exception {
        String text = "A & B <invented/> \"quoted\" 'single'";
        Path out = run(0, input(HEADER + FIRST.replace("Alpha", text) + HALF));
        var factory = DocumentBuilderFactory.newInstance();
        factory.setNamespaceAware(true);
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        var svg = factory.newDocumentBuilder().parse(out.resolve("network.svg").toFile());
        assertEquals(0, svg.getElementsByTagNameNS("*", "invented").getLength());
        var titles = svg.getElementsByTagNameNS("*", "title");
        boolean found = false;
        for (int i = 0; i < titles.getLength(); i++)
            if (titles.item(i).getTextContent().contains(text)) found = true;
        assertTrue(found, "Missing unabridged literal title");
        var js = JsonParser.parseString(Files.readString(out.resolve("network.cyjs"))).getAsJsonObject();
        var elements = js.getAsJsonObject("elements");
        assertEquals(2, elements.getAsJsonArray("nodes").size());
        assertEquals(0, elements.getAsJsonArray("edges").size());
    }

    @Test void conflictsFailEvenIfOtherRowsAreValid() throws Exception {
        for (String changed : List.of("Other\t3\tA,B,C\t0.001", "Alpha\t3\tA,B,C\t0.002",
                "Alpha\t3\tA,B,D\t0.001"))
            run(2, input(HEADER + FIRST + HALF + "7\tGO:0000001~" + changed + "\n"));
    }

    @Test void malformedMembershipAndTermIdentifiersFail() throws Exception {
        for (String bad : List.of("GO:0000002~Beta\t2\tA, A", "GO:0000002~Beta\t2\tA,B,C",
                "GO:0000002~Beta\t3\tA,,B", "GO:0000002~Beta\t1\t", "bad~Beta\t1\tA"))
            run(2, input(HEADER + FIRST + "5\t" + bad + "\t0.02\n"));
    }

    @Test void malformedProbabilitiesClustersAndOptionsFail() throws Exception {
        for (String p : List.of("0", "-0.01", "1.0000000000000000001", "NaN", ""))
            run(2, input(HEADER + FIRST + HALF.replace("0.02", p)));
        for (String cluster : List.of("0", "-1", "1.5", ""))
            run(2, input(HEADER + FIRST + cluster + HALF.substring(1)));
        Path file = input(HEADER + FIRST + HALF);
        for (String threshold : List.of("-0.01", "1.0000000000000000001", "NaN"))
            run(2, file, "10", threshold, "Benjamini");
        run(2, file, "0", "0.5", "Benjamini");
        run(2, file, "10", "0.5", "FDR");
        run(2, file, "10", "0.5", "PValue");
    }

    @Test void missingFileAndEmptySelectionSkipAnalysis() throws Exception {
        run(3, dir.resolve("absent.tsv"));
        run(3, input(HEADER + FIRST + HALF), "1", "0.5", "Benjamini");
    }
}
