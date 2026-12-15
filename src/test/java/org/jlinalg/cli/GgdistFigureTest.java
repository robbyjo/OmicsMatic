/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Document;

class GgdistFigureTest {
    @TempDir Path dir;

    @Test void logAxisEscapesInputAndLabelsPhysicalUnitsInAValidSvg() throws Exception {
        var result = GgdistStats.calculate(new double[]{2,3,4,5}, new double[]{.66,.95}, null);
        Path file = dir.resolve("distance.svg");
        GgdistFigure.write(file, "Distance <bp>", new GgdistData.Transform(true,0,Double.POSITIVE_INFINITY),
            "horizontal", "top", List.of(new GgdistFigure.Panel("multiome & group", result)));
        Document svg = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(file.toFile());
        assertEquals(1, svg.getElementsByTagName("circle").getLength());
        assertEquals("Distance <bp>", svg.getElementsByTagName("title").item(0).getTextContent());
        String text = svg.getDocumentElement().getTextContent();
        assertTrue(text.contains("multiome & group"));
        assertTrue(text.contains("1000"));
        assertTrue(Files.readString(file).contains("#792374"));
    }

    @Test void verticalPointMassAndIntervalOnlyPanelsRenderWithoutNonfiniteCoordinates() throws Exception {
        var intervals = GgdistStats.intervals(new double[]{5}, new double[]{.95,.66});
        var pointMass = new GgdistStats.Result(intervals, List.of(), List.of(new GgdistStats.Slab(5, Double.POSITIVE_INFINITY, 1)));
        var summary = new GgdistStats.Result(intervals, List.of(), List.of());
        Path file = dir.resolve("point.svg");
        GgdistFigure.write(file, "Coefficient", new GgdistData.Transform(false,0,20), "vertical", "both",
            List.of(new GgdistFigure.Panel("ATAC",pointMass), new GgdistFigure.Panel("summary",summary)));
        Document svg = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(file.toFile());
        assertEquals(2, svg.getElementsByTagName("circle").getLength());
        String source = Files.readString(file);
        assertTrue(source.contains("#006479"));
        assertFalse(source.contains("NaN"));
        assertFalse(source.contains("Infinity"));
    }
}
