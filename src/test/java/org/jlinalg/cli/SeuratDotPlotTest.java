/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.jlinalg.cli.SeuratDotPlot.Options;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Element;
import static org.junit.jupiter.api.Assertions.*;

final class SeuratDotPlotTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final Options DEFAULT = new Options(true, 0, -2.5, 2.5, 6, true, Double.NaN, Double.NaN);

    private List<String[]> read() throws IOException {
        var lines = Files.readAllLines(dir.resolve("dots.tsv"));
        assertEquals("gene\tgroup\tavg.exp\tpct.exp\tavg.exp.scaled", lines.get(0));
        return lines.subList(1, lines.size()).stream().map(row -> row.split("\t", -1)).toList();
    }

    private static List<Element> dots(Path folder) throws Exception {
        var factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
        var xml = factory.newDocumentBuilder().parse(folder.resolve("dotplot.svg").toFile());
        assertEquals("svg", xml.getDocumentElement().getTagName());
        var circles = xml.getElementsByTagName("circle");
        List<Element> result = new ArrayList<>();
        for (int i = 0; i < circles.getLength(); i++) {
            Element c = (Element) circles.item(i);
            if ("dot".equals(c.getAttribute("class"))) result.add(c);
        }
        return result;
    }

    @Test void groupMajorRowsRespectFractionThreshold() throws Exception {
        var options = new Options(true, .1, -.75, .5, 6, true, Double.NaN, Double.NaN);
        SeuratDotPlot.write(dir, List.of("RNA1", "RNA2"), List.of("B", "A", "C"),
                new double[][]{{0, Math.expm1(1), Math.expm1(2)}, {3,3,3}},
                new double[][]{{.09, .1, 1}, {.5,.1,0}}, options, warnings);
        var rows = read();
        assertEquals(6, rows.size());
        assertArrayEquals(new String[]{"RNA1", "B", "0.0", "NA", "-0.75"}, rows.get(0));
        assertArrayEquals(new String[]{"RNA2", "B", "3.0", "50.0", "NaN"}, rows.get(1));
        assertEquals("A", rows.get(2)[1]);
        assertEquals(Math.expm1(1), Double.parseDouble(rows.get(2)[2]));
        assertEquals("10.0", rows.get(2)[3]);
        assertEquals(0, Double.parseDouble(rows.get(2)[4]), 1e-14);
        assertEquals("100.0", rows.get(4)[3]);
        assertEquals("0.5", rows.get(4)[4]);
        assertEquals("NA", rows.get(5)[3]);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("fewer than five")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("constant")));
        var points = dots(dir);
        assertEquals(4, points.size());
        assertEquals("#7F7F7F", points.get(0).getAttribute("fill"));
        assertEquals("#0000FF", points.get(3).getAttribute("fill"));
    }

    @Test void scalesLogOfTheMeanWithSampleStandardDeviation() throws Exception {
        SeuratDotPlot.write(dir, List.of("x"), List.of("g1","g2"),
                new double[][]{{0,3}}, new double[][]{{.25,.75}}, DEFAULT, warnings);
        var rows = read();
        assertEquals(-Math.sqrt(.5), Double.parseDouble(rows.get(0)[4]), 1e-14);
        assertEquals(Math.sqrt(.5), Double.parseDouble(rows.get(1)[4]), 1e-14);
        var points = dots(dir);
        assertEquals("#D3D3D3", points.get(0).getAttribute("fill"));
        assertEquals("#0000FF", points.get(1).getAttribute("fill"));
        assertTrue(Double.parseDouble(points.get(0).getAttribute("cy"))
                > Double.parseDouble(points.get(1).getAttribute("cy")));
        assertEquals(0, Double.parseDouble(points.get(0).getAttribute("r")));
    }

    @Test void singleIdentityDisablesScalingAndClipping() throws Exception {
        SeuratDotPlot.write(dir, List.of("x","y"), List.of("only"),
                new double[][]{{0}, {Math.expm1(5)}}, new double[][]{{0},{1}}, DEFAULT, warnings);
        var rows = read();
        assertEquals(0, Double.parseDouble(rows.get(0)[4]));
        assertEquals(5, Double.parseDouble(rows.get(1)[4]), 1e-14);
        assertEquals(1, warnings.size());
        assertTrue(warnings.get(0).contains("one identity"));
    }

    @Test void unscaledDataIsLog1pEvenWithNarrowColorBounds() throws Exception {
        var options = new Options(false, 0, -.01, .01, 6, true, Double.NaN, 70);
        SeuratDotPlot.write(dir, List.of("g"), List.of("one","two"),
                new double[][]{{2,6}}, new double[][]{{.3,.75}}, options, warnings);
        var rows = read();
        assertEquals(Math.log(3), Double.parseDouble(rows.get(0)[4]), 1e-14);
        assertEquals(Math.log(7), Double.parseDouble(rows.get(1)[4]), 1e-14);
        assertEquals("70.0", rows.get(1)[3]);
        assertTrue(warnings.isEmpty());
    }

    @Test void sizeAndRadiusMappingsUseDifferentPowersAndEscapeLabels() throws Exception {
        for (boolean radius : List.of(true, false)) {
            var folder = Files.createDirectory(dir.resolve(radius ? "radius" : "area"));
            var options = new Options(false, 0, -2.5, 2.5, 6, radius, 0, 100);
            String gene = "A&B <one> 'quoted' \"gene\"";
            SeuratDotPlot.write(folder, List.of(gene), List.of("δ > α", "A&B"),
                    new double[][]{{.5,1}}, new double[][]{{.25,1}}, options, warnings);
            var points = dots(folder);
            assertEquals(2, points.size());
            assertTrue(points.get(0).getTextContent().contains(gene));
            assertTrue(points.get(0).getTextContent().contains("δ > α"));
            double small = Double.parseDouble(points.get(0).getAttribute("r"));
            double large = Double.parseDouble(points.get(1).getAttribute("r"));
            assertEquals(radius ? .25 : .5, small / large, 1e-4);
            String svg = Files.readString(folder.resolve("dotplot.svg"));
            assertTrue(svg.contains("Percent expressed"));
            assertTrue(svg.contains("100%"));
            assertTrue(svg.contains("Average expression"));
            assertTrue(svg.contains("A&amp;B"));
        }
    }

    @Test void fullySuppressedConstantGenesKeepBothMissingStatesDistinct() throws Exception {
        var options = new Options(true, .2, -2.5, 2.5, 6, true, Double.NaN, Double.NaN);
        SeuratDotPlot.write(dir, List.of("silent"), List.of("g1","g2","g3","g4","g5"),
                new double[1][5], new double[1][5], options, warnings);
        for (String[] row : read()) {
            assertEquals("NA", row[3]);
            assertEquals("NaN", row[4]);
        }
        assertTrue(dots(dir).isEmpty());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("below dot.min")));
        assertFalse(warnings.stream().anyMatch(s -> s.contains("fewer than five")));
        String svg = Files.readString(dir.resolve("dotplot.svg"));
        assertFalse(svg.contains("NaN"));
        assertFalse(svg.contains("Infinity"));
    }

    @Test void rejectsInvalidAxesDimensionsFractionsAndOptionsBeforeCreatingFiles() throws Exception {
        var genes = List.of("A");
        var groups = List.of("B");
        double[][] valid = {{.5}};
        assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, genes, List.of("B","B"),
                new double[1][2], new double[1][2], DEFAULT, warnings));
        assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, List.of("A\tB"),
                groups, valid, valid, DEFAULT, warnings));
        assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, genes,
                groups, valid, new double[1][0], DEFAULT, warnings));
        for (double value : new double[]{Double.NaN, Double.POSITIVE_INFINITY, -1}) {
            assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, genes, groups,
                    new double[][]{{value}}, valid, DEFAULT, warnings));
        }
        for (double value : new double[]{Double.NaN, -.1, 1.1}) {
            assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, genes, groups,
                    valid, new double[][]{{value}}, DEFAULT, warnings));
        }
        for (Options bad : List.of(new Options(true, 2, -1, 1, 6, true, 0, 100),
                new Options(true, .1, -1, 1, 6, true, 90, 20),
                new Options(true, .1, 1, -1, 6, false, 0, 100),
                new Options(true, .1, -1, 1, 0, true, 0, 100))) {
            assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, genes,
                    groups, valid, valid, bad, warnings));
        }
        assertFalse(Files.exists(dir.resolve("dots.tsv")));
        assertFalse(Files.exists(dir.resolve("dotplot.svg")));
    }

    @Test void preexistingOutputIsPreserved() throws Exception {
        Path existing = Files.writeString(dir.resolve("dots.tsv"), "keep");
        assertThrows(IOException.class, () -> SeuratDotPlot.write(dir, List.of("gene"), List.of("group"),
                new double[][]{{1}}, new double[][]{{.5}}, DEFAULT, warnings));
        assertEquals("keep", Files.readString(existing));
        assertFalse(Files.exists(dir.resolve("dotplot.svg")));
    }
}
