/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.IntStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SetOverlapTest {
    private static final String TABLE = "id\tA\tB\tC\n"
            + "a\t1\t1\t1\nb\t1\t1\t0\nc\t0\t0\t1\nd\t1\t1\t0\n"
            + "e\t1\t0\t0\nf\t0\t0\t0\ng\t1\t1\t1\n";
    private static final String HEADER = "key\tdegree\tcount\tdisplayed\tinclusive\tunion\n";
    @TempDir Path dir;
    private final Map<String,Object> meta = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void run(String table, Map<String,String> opts) throws Exception {
        var input = Files.writeString(dir.resolve("in.tsv"), table);
        SetOverlap.run(input, dir, opts, meta, warnings);
    }

    private String output(String name) throws IOException {
        return Files.readString(dir.resolve(name));
    }

    @Test void exclusivePatternsAndInclusiveSizesFollowInputSetOrder() throws Exception {
        // UpSetR Counter with keep.order=TRUE, order.by="freq", decreasing=TRUE.
        // The two ABC members contribute to every set but never to AB-only.
        run(TABLE, Map.of());
        assertEquals(HEADER + "110\t2\t2\t1\t4\t5\n111\t3\t2\t1\t2\t6\n"
                + "001\t1\t1\t1\t3\t3\n100\t1\t1\t1\t5\t5\n",
                output("intersections.tsv"));
        assertEquals("set\tcount\nA\t5\nB\t4\nC\t3\n", output("sets.tsv"));
        assertEquals("id\tkey\tstatus\na\t111\tDISPLAYED\nb\t110\tDISPLAYED\nc\t001\tDISPLAYED\n"
                + "d\t110\tDISPLAYED\ne\t100\tDISPLAYED\nf\t000\tEXCLUDED_ALL_ZERO\ng\t111\tDISPLAYED\n",
                output("members.tsv"));
        assertEquals(List.of("A","B","C"), meta.get("sets"));
        assertEquals(7, meta.get("rows"));
        assertEquals(6, meta.get("included"));
        assertEquals(1, meta.get("excluded_all_zero"));
        assertEquals(40, meta.get("limit"));
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("members.tsv"));
    }

    @Test void projectionRecountsMembershipBeforeDegreeOrderingAndLimit() throws Exception {
        run(TABLE, Map.of("sets","C,B", "order","degree", "limit","1"));
        assertEquals(HEADER + "01\t1\t2\t1\t4\t4\n10\t1\t1\t0\t3\t3\n11\t2\t2\t0\t2\t5\n", output("intersections.tsv"));
        assertEquals("set\tcount\nC\t3\nB\t4\n", output("sets.tsv"));
        assertEquals("id\tkey\tstatus\na\t11\tUNPLOTTED\nb\t01\tDISPLAYED\nc\t10\tUNPLOTTED\n"
                + "d\t01\tDISPLAYED\ne\t00\tEXCLUDED_ALL_ZERO\nf\t00\tEXCLUDED_ALL_ZERO\ng\t11\tUNPLOTTED\n",
                output("members.tsv"));
        assertEquals(2, meta.get("excluded_all_zero"));
        assertEquals(3, meta.get("intersections"));
        assertEquals(1, meta.get("displayed"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("--limit")));
        assertTrue(output("plot.svg").contains("1 of 3 intersections shown"));
    }

    @Test void ggupsetReversesDegreeFrequencyAndFirstOccurrenceTies() throws Exception {
        // scale_x_upset(order_by="degree",reverse=TRUE) on C,A,AB,AC,ABC,A,AB.
        // Set totals A=6, B=C=3. C appears before B, giving key order A,C,B.
        String input = "id\tB\tC\tA\n1\t0\t1\t0\n2\t0\t0\t1\n3\t1\t0\t1\n"
                + "4\t0\t1\t1\n5\t1\t1\t1\n6\t0\t0\t1\n7\t1\t0\t1\n";
        run(input, Map.of("order","ggupset-degree-reverse"));
        assertEquals("set\tcount\nA\t6\nC\t3\nB\t3\n", output("sets.tsv"));
        assertEquals(HEADER + "111\t3\t1\t1\t1\t7\n110\t2\t1\t1\t2\t7\n101\t2\t2\t1\t3\t6\n"
                + "010\t1\t1\t1\t3\t3\n100\t1\t2\t1\t6\t6\n", output("intersections.tsv"));
        assertTrue(output("members.tsv").contains("3\t101\tDISPLAYED\n"));
        assertEquals(List.of("A","C","B"), meta.get("sets"));
    }

    @Test void ggupsetFullTiesUseReverseFirstOccurrenceEvenWithExplicitSets() throws Exception {
        String input = "id\tA\tB\tC\n1\t1\t0\t0\n2\t0\t0\t1\n3\t0\t1\t0\n4\t0\t0\t0\n";
        run(input, Map.of("order","ggupset-degree-reverse","sets","A,B,C"));
        assertEquals(HEADER + "010\t1\t1\t1\t1\t1\n001\t1\t1\t1\t1\t1\n100\t1\t1\t1\t1\t1\n",
                output("intersections.tsv"));
    }

    @Test void inclusiveAndUnionMatchAllSubsetsAcrossWrappedPanels() throws Exception {
        var table = new StringBuilder("id\tA\tB\tC\tD\tE\tF\n");
        for (int i = 1; i <= 63; i++) {
            table.append(i);
            for (int bit = 32; bit != 0; bit >>= 1) table.append('\t').append((i & bit) == 0 ? '0' : '1');
            table.append('\n');
        }
        run(table.toString(), Map.of("limit","63", "order","ggupset-degree-reverse"));
        List<String> lines = output("intersections.tsv").lines().skip(1).toList();
        assertEquals(63, lines.size());
        for (String row : lines) {
            String[] fields = row.split("\t");
            int degree = Integer.bitCount(Integer.parseInt(fields[0], 2));
            int matches = 1 << (6 - degree);
            assertEquals(matches, Integer.parseInt(fields[4]));
            assertEquals(64 - matches, Integer.parseInt(fields[5]));
        }
        String svg = output("plot.svg");
        assertTrue(svg.contains("Columns 1–32"));
        assertTrue(svg.contains("Columns 33–63"));
    }

    @Test void noSelectedMembershipLeavesAnAuditableEmptyPlot() throws Exception {
        run("id\tA\tB\tC\ns1\t0\t0\t1\ns2\t0\t0\t0\n", Map.of("sets","A,B"));
        assertEquals(HEADER, output("intersections.tsv"));
        assertEquals("set\tcount\nA\t0\nB\t0\n", output("sets.tsv"));
        assertEquals(2, meta.get("excluded_all_zero"));
        assertEquals(0, meta.get("included"));
        assertEquals(0, meta.get("displayed"));
        assertTrue(output("plot.svg").contains("No nonempty intersections"));
        assertFalse(output("plot.svg").contains("NaN"));
    }

    @Test void sparseThirtySetInputDoesNotEnumerateAbsentPatterns() throws Exception {
        String names = IntStream.range(0,30).mapToObj(i -> "S" + i).collect(Collectors.joining("\t"));
        run("id\t" + names + "\nfirst\t1" + "\t0".repeat(29)
                + "\nlast" + "\t0".repeat(29) + "\t1\n", Map.of());
        assertEquals(HEADER + "0".repeat(29) + "1\t1\t1\t1\t1\t1\n1" + "0".repeat(29) + "\t1\t1\t1\t1\t1\n",
                output("intersections.tsv"));
        assertTrue(warnings.isEmpty());
    }

    @Test void svgContainsOnlyPassiveGeometryAndEscapedText() throws Exception {
        String name = "</text><script>alert(1)</script>&α";
        run("id\t" + name + "\tB\tC\nprivate_id\t1\t0\t1\n", Map.of());
        String svg = output("plot.svg");
        assertFalse(svg.contains("private_id"));
        assertFalse(svg.contains("<script"));
        assertTrue(svg.contains("&amp;α"));
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        var doc = factory.newDocumentBuilder().parse(dir.resolve("plot.svg").toFile());
        assertTrue(doc.getDocumentElement().getTextContent().contains(name));
        assertEquals(5, doc.getElementsByTagName("circle").getLength()); // Three set rows + two legend dots.
        var elements = doc.getElementsByTagName("*");
        for (int i = 0; i < elements.getLength(); i++) {
            var node = elements.item(i);
            assertTrue(List.of("svg","g","title","desc","rect","circle","text").contains(node.getNodeName()));
            var attrs = node.getAttributes();
            for (int j = 0; j < attrs.getLength(); j++) {
                String attr = attrs.item(j).getNodeName();
                assertFalse(attr.startsWith("on") || attr.contains("href") || attr.equals("style"));
            }
        }
    }

    @Test void rejectsMalformedMembershipEvenInAnUnselectedColumn() {
        for (String invalid : List.of("2", "1.0", "true", "", "NA", "-1"))
            assertThrows(IOException.class, () -> run("id\tA\tB\tC\nx\t0\t1\t" + invalid + "\n",
                    Map.of("sets","A,B")));
    }

    @Test void rejectsAmbiguousOrEmptyData() {
        for (String invalid : List.of("id\tA\nx\t1\n", "A\tid\tB\n1\tx\t0\n", "id\tA\tB\n",
                "id\tA\tB\nx\t1\n", "id\tA\tB\nx\t1\t0\t1\n", "id\tA\tB\n\t1\t0\n",
                "id\tA\tA\nx\t1\t0\n", "id\tA\tB\nx\t1\t0\nx\t0\t1\n",
                "id\tA\u0001D\tB\nx\t1\t0\n"))
            assertThrows(IOException.class, () -> run(invalid, Map.of()));
        String names = IntStream.range(0,31).mapToObj(i -> "S" + i).collect(Collectors.joining("\t"));
        assertThrows(IOException.class, () -> run("id\t" + names + "\nx" + "\t1".repeat(31) + "\n", Map.of()));
    }

    @Test void rejectsUnsupportedOrdersAndInvalidSelections() {
        for (String names : List.of("A", "A,A", "A,", "A,Z", "id,B", ""))
            assertThrows(IOException.class, () -> run(TABLE, Map.of("sets", names)));
        for (String limit : List.of("0", "-1", "1.5", "2147483648"))
            assertThrows(IOException.class, () -> run(TABLE, Map.of("limit", limit)));
        assertThrows(IOException.class, () -> run(TABLE, Map.of("order", "random")));
    }
}
