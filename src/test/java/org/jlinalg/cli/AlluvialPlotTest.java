/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AlluvialPlotTest {
    private static final String FOUR = "id\tweight\tA\tB\tC\tD\n"
            + "p1\t1\tB\tY\tM\tP\np2\t2\tA\tY\tN\tP\np3\t3\tA\tY\tM\tQ\np4\t4\tB\tX\tM\tP\n"
            + "p5\t5\tA\tX\tN\tQ\np6\t6\tB\tY\tM\tP\np7\t7\tB\tY\tN\tQ\np8\t8\tB\tY\tM\tQ\n";
    private static final String THREE = "id\tweight\ta\tb\tc\n"
            + "p1\t0.25\tZ\tZ\tB\np2\t0.50\tZ\tC\tB\np3\t0.75\tB\tZ\tA\np4\t1\tB\tC\tB\n";
    private static final Map<String,String> FOUR_STAGES = Map.of("stages","A,B,C,D");
    @TempDir Path dir;
    private final Map<String,Object> meta = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void run(String data, Map<String,String> opts) throws Exception {
        Path input = Files.writeString(dir.resolve("input.tsv"), data);
        AlluvialPlot.run(input, dir, opts, meta, warnings);
    }

    private List<String[]> rows(String table) throws IOException {
        try (var parser=AnalysisFileSupport.open(dir.resolve(table),"x")) {
            return parser.stream().map(row -> row.toList().toArray(String[]::new)).toList();
        }
    }

    // R ggalluvial 0.12.6 / ggplot2 4.0.5. Extract both layers from
    // ggplot_build(ggplot(d,aes(axis1=A,axis2=B,axis3=C,axis4=D,y=weight)) +
    //   geom_alluvium() + geom_stratum())$data. p1 and p6 share a complete path.
    @Test void everyLodeMatchesZigzagAndReverseFanOrder() throws Exception {
        run(FOUR, FOUR_STAGES);
        double[][] lower = {{21,26,28,22,31,15,0,7},{21,22,24,27,31,15,0,7},
                {31,12,22,32,7,25,0,14},{31,23,20,32,7,25,0,12}};
        int[][] deposits = {{1,2,2,1,2,1,1,1},{3,3,3,4,4,3,3,3},
                {6,5,6,6,5,6,5,6},{8,8,7,8,7,8,7,7}};
        List<String[]> lodes = rows("lodes.tsv");
        assertEquals(32,lodes.size());
        for (int axis=0; axis<4; axis++) {
            for (int i=0; i<8; i++) {
                String[] row = lodes.get(axis*8+i);
                assertEquals("p" + (i+1),row[0]);
                assertEquals(i+1,Integer.parseInt(row[1]));
                assertEquals(axis+1,Integer.parseInt(row[2]));
                assertEquals(deposits[axis][i],Integer.parseInt(row[5]));
                assertBand(row,6,i+1,lower[axis][i],36);
                assertEquals(deposits[0][i] == 2 ? "#4E79A7" : "#F28E2B",row[11]);
            }
        }
        assertEquals(8,meta.get("paths"));
        assertEquals(36.0,meta.get("total_weight"));
        assertTrue(warnings.isEmpty());
    }

    @Test void everyStratumMatchesReverseDepositsAcrossAllAxes() throws Exception {
        run(FOUR, FOUR_STAGES);
        List<String[]> strata = rows("strata.tsv");
        assertEquals(8,strata.size());
        int[] weights = {26,10,27,9,14,22,23,13};
        for (int i=0; i<8; i++) {
            String[] row = strata.get(i);
            assertEquals(i/2+1,Integer.parseInt(row[0]));
            assertEquals("ABCD".substring(i/2,i/2+1),row[1]);
            assertEquals("BAYXNMQP".substring(i,i+1),row[2]);
            assertEquals(i+1,Integer.parseInt(row[3]));
            assertBand(row,4,weights[i],i%2 == 0 ? 0 : weights[i-1],36);
        }
    }

    private static void assertBand(String[] row, int start, double weight, double lo, double total) {
        double[] expected = {weight,lo,lo+weight/2,lo+weight,weight/total};
        for (int i=0; i<expected.length; i++) assertEquals(expected[i],Double.parseDouble(row[start+i]),1e-13);
    }

    @Test void axesShareEarlierFactorLevelsAndMiddlePrioritizesTheRight() throws Exception {
        run(THREE, Map.of("stages","a,b,c"));
        assertEquals(List.of("Z","B","C","Z","A","B"),rows("strata.tsv").stream().map(r -> r[2]).toList());
        assertLower(0.5,0,1.75,0.75,2.25,0,1.5,0.5,2.25,0.75,0,1.25);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("multiple stages")));
    }

    @Test void inputOrderMatchesFactorsInFirstAppearanceOrder() throws Exception {
        // As above with every stage replaced by factor(stage, levels=unique(stage)).
        run(THREE, Map.of("stages","a,b,c","order","input"));
        assertEquals(List.of("B","Z","C","Z","A","B"),rows("strata.tsv").stream().map(r -> r[2]).toList());
        assertLower(2.25,1.75,1,0,2.25,1,1.5,0,2.25,1.75,0,0.75);
    }

    private void assertLower(double... expected) throws IOException {
        assertArrayEquals(expected,rows("lodes.tsv").stream().mapToDouble(r -> Double.parseDouble(r[7])).toArray());
    }

    @Test void svgContainsPassiveEscapedLabelsAndOneRibbonPerAdjacentPair() throws Exception {
        String label = "A</text><script>alert(1)</script>&β";
        run("id\tweight\tFirst&\tNext\tLast\nprivate_id\t0.001\t" + label + "\tu\tx\n"
                + "b\t0.002\tB\tv\ty\nc\t100\tC\tw\tz\n", Map.of("stages","First&,Next,Last"));
        String svg = Files.readString(dir.resolve("plot.svg"));
        assertFalse(svg.contains("private_id"));
        assertFalse(svg.contains("<script"));
        assertTrue(svg.contains("First&amp;"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("thinner than one pixel")));
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        var doc = factory.newDocumentBuilder().parse(dir.resolve("plot.svg").toFile());
        assertTrue(doc.getDocumentElement().getTextContent().contains(label));
        var elements = doc.getElementsByTagName("*");
        int ribbons = 0, leaders = 0;
        for (int i=0; i<elements.getLength(); i++) {
            var element = (org.w3c.dom.Element) elements.item(i);
            assertTrue(List.of("svg","title","desc","text","rect","path").contains(element.getTagName()));
            if (element.getTagName().equals("path")) {
                if (element.getAttribute("d").contains(" C ")) ribbons++;
                else leaders++;
            }
        }
        assertEquals(6,ribbons);
        assertTrue(leaders >= 6);
    }

    @Test void paletteReuseIsExplicitAndAllRowsAreRetained() throws Exception {
        var table = new StringBuilder("id\tweight\tA\tB\n");
        for (int i=0; i<11; i++) table.append(i).append("\t1\t").append((char)('A'+i)).append("\tz\n");
        run(table.toString(), Map.of("stages","A,B"));
        var rows = rows("lodes.tsv");
        assertEquals(22,rows.size());
        assertEquals(10,rows.stream().map(r -> r[11]).distinct().count());
        assertEquals(rows.get(0)[11],rows.get(10)[11]);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Tableau 10")));
    }

    @Test void decimalWeightsShareBoundariesWithoutAxisDependentDrift() throws Exception {
        run("id\tweight\tA\tB\np\t0.1\tz\ta\nq\t0.2\ty\tb\n", Map.of("stages","B,A"));
        assertEquals("B",meta.get("fill_stage"));
        assertEquals(0.3,meta.get("total_weight"));
        var rows = rows("strata.tsv");
        assertEquals("0.3",rows.get(1)[7]);
        assertEquals("0.3",rows.get(3)[7]);
    }

    @Test void requiresDistinctNamedCategoryStages() {
        for (String stages : List.of("", "A", "A,", "A,A", "A,Missing", "id,A", "weight,B"))
            assertThrows(IOException.class, () -> run(FOUR, Map.of("stages",stages)));
        assertThrows(IOException.class, () -> run(FOUR, Map.of()));
        assertThrows(IOException.class, () -> run(FOUR, Map.of("stages","A,B","order","unsupported")));
    }

    @Test void rejectsMissingOrAmbiguousPaths() {
        for (String table : List.of("id\tweight\tA\tB\n", "id\tA\tB\np\tx\ty\n",
                "id\tweight\tA\tB\np\t1\ta\n", "id\tweight\tA\tB\np\t1\t\tb\n",
                "id\tweight\tA\tB\np\t1\tx\ty\np\t1\tz\tw\n", "id\tweight\tA\tB\n\t1\tx\ty\n",
                "id\tweight\tA\tB\np\t1\tz\u0001z\ty\n"))
            assertThrows(IOException.class, () -> run(table, Map.of("stages","A,B")));
    }

    @Test void requiresFinitePositiveWeightsAndDistinctRepresentableBounds() {
        for (String w : List.of("0","-1","NaN","Infinity","-Infinity","", "x","1e-400"))
            assertThrows(IOException.class, () -> run("id\tweight\tA\tB\np\t" + w + "\tx\ty\n",
                    Map.of("stages","A,B")));
        for (String w : List.of("1e308","0.1"))
            assertThrows(IOException.class, () -> run("id\tweight\tA\tB\np\t" + w + "\tx\ty\nq\t1e308\tx\ty\n",
                    Map.of("stages","A,B")));
    }
}
