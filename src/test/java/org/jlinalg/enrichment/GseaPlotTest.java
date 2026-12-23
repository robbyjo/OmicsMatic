/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.enrichment;

import java.io.StringReader;
import java.util.ArrayList;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.w3c.dom.Document;
import org.w3c.dom.Element;
import org.xml.sax.InputSource;

import static org.jlinalg.enrichment.GseaPlot.*;
import static org.junit.jupiter.api.Assertions.*;

class GseaPlotTest {
    private static final List<String> GENES = List.of("A", "B", "C", "D", "E", "F");
    private static final List<String> TERM = List.of("A", "E", "F", "E", "absent", "b");

    private static Result example(double reportedEs) {
        return calculate(GENES, new double[]{5, 4, 0, -1, -2, -3}, TERM, 1, reportedEs);
    }

    @Test void weightedWalkUsesDistinctExactMatchesAndNegativeExtremumOnTie() {
        Result result = example(-.5);
        assertEquals(-.5, result.score());
        assertEquals(4, result.markerRank());
        assertArrayEquals(new double[]{.5, 1.0/6, -1.0/6, -.5, -.3, 0},
                result.rows().stream().mapToDouble(Row::runningScore).toArray(), 1e-15);
        for (int i = 0; i < GENES.size(); i++) {
            Row point = result.rows().get(i);
            assertEquals(i + 1, point.rank());
            assertEquals(GENES.get(i), point.gene());
            boolean member = i == 0 || i >= 4;
            assertEquals(member, point.hit());
            assertEquals(member ? -.05 : 0, point.ymin());
            assertEquals(member ? .05 : 0, point.ymax());
        }
    }

    @Test void markerComesFromReportedScoreAndCanOccurOnAMiss() {
        Result result = example(.14);
        assertEquals(.14, result.reportedEs());
        assertEquals(-.5, result.score());
        assertEquals(2, result.markerRank());
        assertFalse(result.rows().get(1).hit());
        assertEquals(1, example(.5).markerRank());
    }

    @Test void tiedMetricsKeepOrderAndFirstClosestRankWins() {
        Result result = calculate(List.of("B", "A", "C", "D"), new double[4], List.of("B", "C"), 0, .5);
        assertEquals("B", result.rows().get(0).gene());
        assertArrayEquals(new double[]{.5, 0, .5, 0},
                result.rows().stream().mapToDouble(Row::runningScore).toArray());
        assertEquals(.5, result.score());
        assertEquals(1, result.markerRank());
        assertEquals(-.025, result.rows().get(0).ymin());
        assertFalse(svg(result, "", "all").contains("NaN"));
    }

    @Test void nonUnitPowerAndInputOwnership() {
        var names = new ArrayList<>(List.of("a", "b", "c"));
        double[] stats = {2, 0, -1};
        Result r = calculate(names, stats, List.of("a", "c"), 2, .8);
        names.clear();
        stats[0] = 0;
        assertEquals(.8, r.score());
        assertEquals(2, r.rows().get(0).metric());
        assertEquals("a", r.rows().get(0).gene());
        assertThrows(UnsupportedOperationException.class, () -> r.rows().clear());
    }

    @Test void invalidInputsFailWithoutUniformFallback() {
        var names = List.of("a", "b", "c");
        var set = List.of("b");
        double[] stats = {2, 0, -1};
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, set, 1, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, List.of("d"), 1, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, names, 1, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(List.of("a", "b", "b"), stats, set, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, new double[]{1, 2, 3}, set, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, new double[]{2, 1, Double.NaN}, set, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, set, -1, 0));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, set, 0, Double.POSITIVE_INFINITY));
        assertThrows(IllegalArgumentException.class, () -> calculate(names, stats, List.of("a"), 2048, 0));
    }

    private static Document parse(String svg) throws Exception {
        return DocumentBuilderFactory.newInstance().newDocumentBuilder()
                .parse(new InputSource(new StringReader(svg)));
    }

    @Test void classicTwoPanelGeometryIsAccessibleAndEscapesTitles() throws Exception {
        String title = "A & B <script> \"example\" 'Δ'";
        Document doc = parse(svg(example(.14), title, "all"));
        assertEquals("img", doc.getDocumentElement().getAttribute("role"));
        assertEquals(title, doc.getElementsByTagName("title").item(0).getTextContent());
        assertEquals(0, doc.getElementsByTagName("script").getLength());
        var panels = doc.getElementsByTagName("g");
        assertEquals("preranked", ((Element) panels.item(0)).getAttribute("id"));
        assertEquals("runningScore", ((Element) panels.item(1)).getAttribute("id"));
        var lines = doc.getElementsByTagName("line");
        assertEquals(7, lines.getLength());
        for (int j = 0; j < 6; j++) {
            var line = (Element) lines.item(j);
            assertEquals(j < 3 ? "metric-hit" : "score-hit", line.getAttribute("class"));
            assertEquals(List.of("1", "5", "6").get(j % 3), line.getAttribute("data-rank"));
            assertEquals(line.getAttribute("x1"), line.getAttribute("x2"));
        }
        var marker = (Element) lines.item(6);
        assertEquals("es-marker", marker.getAttribute("id"));
        assertEquals("2", marker.getAttribute("data-rank"));
        assertFalse(marker.getAttribute("stroke-dasharray").isEmpty());
        var curve = (Element) doc.getElementsByTagName("polyline").item(0);
        String[] points = curve.getAttribute("points").trim().split(" ");
        assertEquals(6, points.length);
        assertEquals(points[1].split(",")[0], marker.getAttribute("x1"));
    }

    @Test void individualViewsAndInvalidMode() throws Exception {
        Result r = example(-.5);
        var top = parse(svg(r, "", "preranked"));
        assertEquals(3, top.getElementsByTagName("line").getLength());
        assertEquals(0, top.getElementsByTagName("polyline").getLength());
        var bottom = parse(svg(r, "Term", "runningScore"));
        assertEquals(4, bottom.getElementsByTagName("line").getLength());
        assertEquals(1, bottom.getElementsByTagName("polyline").getLength());
        assertThrows(IllegalArgumentException.class, () -> svg(r, "Term", "position"));
        assertThrows(IllegalArgumentException.class, () -> svg(r, "Term\0", "all"));
    }
}
