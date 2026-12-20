/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SeuratHeatmapTest {
    @TempDir Path tmp;

    private static final String CELLS = "cell\tclass\tbatch\na\tA\tI\nb\tB\tII\nc\tC\tI\n";
    private static final String ONE = Double.toString(Math.log1p(1));
    private static final String TWO = Double.toString(Math.log1p(2));
    private static final String MATRIX = "gene\ta\tb\tc\n"
            + "f1\t" + TWO + "\t0\t" + ONE + "\n"
            + "f2\t" + TWO + "\t0\t" + TWO + "\n"
            + "f3\t0\t" + TWO + "\t0\n"
            + "flat\t1\t1\t1\n"
            + "f5\t0\t" + TWO + "\t" + ONE + "\n"
            + "weak\t0\t1\t0\nboundary\t1\t0\t0\n";
    private static final String HEADER = "gene\tcluster\tp_val_adj\tavg_log2FC\n";
    private static final String MARKERS = HEADER + "f1\tC\t.001\t2\nboundary\tA\t.05\t9\n"
            + "f3\tA\t.049\t1.1\nweak\tC\t.01\t1\nflat\tB\t0\t2\n"
            + "f2\tA\t0\t2\nf2\tC\t0\t7\nf5\tB\t.01\t1.1\n";
    private static final List<String> PRODUCTS = List.of("heatmap.tsv", "heatmap.svg", "averages.tsv",
            "rows.tsv", "memberships.tsv", "groups.tsv");

    private String file(String name, String text) throws IOException {
        Path path = tmp.resolve(name);
        if (text != null) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(text.getBytes(StandardCharsets.UTF_8));
            }
        }
        return path.toString();
    }

    private Path product(String name) {
        return tmp.resolve("out").resolve(name);
    }

    private void run(int code, String profile, String matrix, String cells, String by,
                     String markers, String... extra) throws IOException {
        var args = new ArrayList<>(List.of("heatmap", "--profile", profile, "--matrix", file("matrix.gz", matrix),
                "--cells", file("cells.gz", cells), "--group-by", by, "--markers", file("markers.gz", markers),
                "--out", tmp.resolve("out").toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, SeuratGroupsCli.run(args.toArray(String[]::new), stream, stream),
                    () -> bytes.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(product("work")));
        if (code != 0) {
            String signal = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(signal));
            for (String name : PRODUCTS) assertFalse(Files.exists(product(name)), name);
            if (!Files.exists(tmp.resolve("out"))) return; // Option parsing can fail before a transaction starts.
            assertTrue(Files.readString(product("WARNINGS.md")).contains(signal));
        } else {
            assertTrue(Files.size(product("heatmap.svg")) > 0);
            assertTrue(Files.readString(product("manifest.yaml")).contains(FollowupSupport.hash(tmp.resolve("markers.gz"))));
        }
        assertTrue(Files.readString(product("analysis-status.json")).contains("\"exit_code\":" + code));
    }

    private List<Map<String,String>> table(String name, String... columns) throws IOException {
        var results = new ArrayList<Map<String,String>>();
        try (var parser = SeuratGrouping.open(product(name), columns)) {
            for (var row : parser) {
                assertTrue(row.isConsistent());
                results.add(row.toMap());
            }
        }
        return results;
    }

    private static void checkValue(Map<String,String> row, String name, double value) {
        assertEquals(value, Double.parseDouble(row.get(name)), 1e-12, row.toString());
    }

    @Test void heartAveragesBeforeUncenteredScalingAndPreservesDisplayLabels() throws Exception {
        String cells = "cell\tclass\nd\t1\nb\tA_1\na\tA_1\nc\tB<&\n";
        String matrix = "gene\ta\tb\tc\td\nflat\t1\t1\t1\t1\nzero\t0\t0\t0\t0\n"
                + "x&y\t" + TWO + "\t0\t" + TWO + "\t" + Math.log1p(3) + "\n";
        run(0, "heart", matrix, cells, "class", "gene\nx&y\nzero\nflat\n",
                "--levels", file("levels.gz", "field\tlevel\nclass\tB<&\nclass\t1\nclass\tA_1\n"));
        assertEquals("gene\tB<&\t1\tA_1", Files.readAllLines(product("heatmap.tsv")).get(0));
        var raw = table("averages.tsv", "gene", "B<&", "1", "A_1");
        var x = raw.stream().filter(r -> r.get("gene").equals("x&y")).findFirst().orElseThrow();
        checkValue(x, "B<&", 2);
        checkValue(x, "1", 3);
        checkValue(x, "A_1", 1);
        var plot = table("heatmap.tsv", "gene", "B<&", "1", "A_1");
        assertEquals(List.of("x&y", "zero", "flat"), plot.stream().map(r -> r.get("gene")).toList());
        checkValue(plot.get(0), "B<&", 2 / Math.sqrt(7));
        checkValue(plot.get(0), "1", 3 / Math.sqrt(7));
        checkValue(plot.get(0), "A_1", 1 / Math.sqrt(7));
        for (String group : List.of("B<&", "1", "A_1")) {
            assertTrue(Double.isNaN(Double.parseDouble(plot.get(1).get(group))));
            checkValue(plot.get(2), group, Math.sqrt(2.0 / 3));
        }
        var factory = DocumentBuilderFactory.newDefaultInstance();
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
        factory.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
        var svg = factory.newDocumentBuilder().parse(product("heatmap.svg").toFile()).getDocumentElement();
        assertEquals("svg", svg.getTagName());
        for (String label : List.of("A_1", "B<&", "x&y")) assertTrue(svg.getTextContent().contains(label), label);
    }

    @Test void sparseGroupAveragesIncludeImplicitZerosAndSortOriginalLevelsBytewise() throws IOException {
        String matrix = "%%MatrixMarket matrix coordinate real general\n1 3 2\n1 1 " + TWO + "\n1 3 " + TWO + "\n";
        run(0, "heart", matrix, "cell\tclass\na\t2\nb\t2\nc\t10\n", "class", "gene\nX\n",
                "--genes", file("genes.gz", "gene\nX\n"));
        assertEquals("gene\t10\t2", Files.readAllLines(product("heatmap.tsv")).get(0));
        var row = table("heatmap.tsv", "gene", "10", "2").get(0);
        checkValue(row, "2", 1 / Math.sqrt(5));
        checkValue(row, "10", 2 / Math.sqrt(5));
    }

    @ParameterizedTest
    @ValueSource(strings = {"positional", "granular"})
    void accessibilityUsesStrictCutoffsAndRetainsSharedMarkerMemberships(String profile) throws IOException {
        run(0, profile, MATRIX, CELLS, "class", MARKERS);
        var rows = table("heatmap.tsv", "gene", "A", "B", "C");
        assertEquals(5, rows.size());
        var seen = new HashSet<String>();
        for (var row : rows) {
            assertTrue(seen.add(row.get("gene")));
            double s = 1 / Math.sqrt(3);
            double[] expected = switch (row.get("gene")) {
                case "f1" -> new double[]{1, -1, 0};
                case "f2" -> new double[]{s, -2 * s, s};
                case "f3" -> new double[]{-s, 2 * s, -s};
                case "f5" -> new double[]{-1, 1, 0};
                case "flat" -> new double[]{0, 0, 0};
                default -> throw new AssertionError("Unexpected marker " + row.get("gene"));
            };
            checkValue(row, "A", expected[0]);
            checkValue(row, "B", expected[1]);
            checkValue(row, "C", expected[2]);
        }
        // The A/C pair has the strongest positive correlation. B is the singleton at the root.
        if (profile.equals("granular"))
            assertEquals("gene\tB\tA\tC", Files.readAllLines(product("heatmap.tsv")).get(0));
        var members = table("memberships.tsv", "gene", "cluster", "rank", "source_row", "chosen");
        var shared = members.stream().filter(r -> r.get("gene").equals("f2")).toList();
        assertEquals(2, shared.size());
        assertEquals(List.of("A", "C"), shared.stream().map(r -> r.get("cluster")).toList());
        assertEquals(List.of("1", "0"), shared.stream().map(r -> r.get("chosen")).toList());
    }

    @ParameterizedTest
    @ValueSource(strings = {"positional", "granular"})
    void markerLimitIsPerClusterInPassingSourceOrder(String profile) throws IOException {
        int cap = profile.equals("positional") ? 10 : 30;
        var matrix = new StringBuilder("gene\ta\tb\n");
        var markers = new StringBuilder(HEADER);
        var expected = new HashSet<String>();
        for (int i = 0; i <= cap + 1; i++) {
            for (String group : List.of("B", "A")) {
                String gene = group + (100 - i);
                matrix.append(gene).append(group.equals("A") ? "\t1\t0\n" : "\t0\t1\n");
                // The first entry fails. The last has the largest effect but falls beyond the limit.
                markers.append(gene).append('\t').append(group).append(i == 0 ? "\t.5\t" : "\t.01\t")
                        .append(i + 2).append('\n');
                if (i >= 1 && i <= cap) expected.add(gene);
            }
        }
        run(0, profile, matrix.toString(), "cell\tclass\na\tA\nb\tB\n", "class", markers.toString());
        var rows = table("rows.tsv", "gene", "assigned", "label", "gap_after");
        assertEquals(2 * cap, rows.size());
        for (int i = 0; i < rows.size(); i++) {
            var row = rows.get(i);
            assertTrue(expected.remove(row.get("gene")), row.toString());
            assertEquals(row.get("gene").substring(0, 1), row.get("assigned"));
            int labelAt = profile.equals("positional") ? 0 : (cap - 1) / 2;
            assertEquals(i % cap == labelAt ? row.get("assigned") : "", row.get("label"));
            assertTrue((i == cap - 1 ? Set.of("1", "true") : Set.of("0", "false")).contains(row.get("gap_after")), row.toString());
        }
        assertTrue(expected.isEmpty());
    }

    @ParameterizedTest
    @ValueSource(strings = {"-0.0001", "1.0001", "NaN", "Infinity", ".", "wrong"})
    void invalidProbabilityCannotDisappearDuringSelection(String p) throws IOException {
        run(2, "granular", MATRIX, CELLS, "class", MARKERS.replace(".001", p));
    }

    @ParameterizedTest
    @ValueSource(strings = {"f1\tC\t.02\t3", "f1\tD\t.01\t2", "unknown\tA\t.001\t3", "weak\tB\t.01\tNaN"})
    void invalidMarkerRowsAbortBeforePublishing(String marker) throws IOException {
        run(2, "positional", MATRIX, CELLS, "class", MARKERS + marker + "\n");
    }

    @ParameterizedTest
    @ValueSource(strings = {"gene\nunknown\n", "gene\nf1\nf1\n", "gene\n", "id\nf1\n"})
    void invalidHeartSelectionAborts(String markers) throws IOException {
        run(2, "heart", MATRIX, CELLS, "class", markers);
    }

    @Test void zeroOnlyHeartHasNoUsableColorScale() throws IOException {
        run(2, "heart", "gene\ta\tb\tc\nZ\t0\t0\t0\n", CELLS, "class", "gene\nZ\n");
    }

    @Test void unclusterableColumnsAreNotSilentlyReordered() throws IOException {
        String data = "gene\ta\tb\tc\nX\t0\t1\t2\nY\t0\t1\t2\nZ\t0\t1\t2\n";
        run(2, "granular", data, CELLS, "class", HEADER + "X\tA\t0\t2\nY\tB\t0\t2\nZ\tC\t0\t2\n");
    }

    @Test void oneObservedGroupFails() throws IOException {
        run(2, "heart", MATRIX, CELLS.replace("\tB\t", "\tA\t").replace("\tC\t", "\tA\t"),
                "class", "gene\nf1\n");
    }

    @Test void combinationsOfGroupingFieldsFail() throws IOException {
        run(2, "heart", MATRIX, CELLS, "class,batch", "gene\nf1\n");
    }

    @Test void unknownProfileFails() throws IOException {
        run(2, "other", MATRIX, CELLS, "class", "gene\nf1\n");
    }

    @Test void cannotChangeTheDataLayer() throws IOException {
        run(2, "heart", MATRIX, CELLS, "class", "gene\nf1\n", "--layer", "counts");
    }

    @Test void missingMarkerFileSkips() throws IOException {
        run(3, "heart", MATRIX, CELLS, "class", null);
    }

    @Test void missingMatrixSkips() throws IOException {
        run(3, "granular", null, CELLS, "class", MARKERS);
    }
}
