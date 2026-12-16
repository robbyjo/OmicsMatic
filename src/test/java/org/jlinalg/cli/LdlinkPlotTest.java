/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayInputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.List;
import javax.imageio.ImageIO;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Document;
import org.w3c.dom.Element;

class LdlinkPlotTest {
    @TempDir Path tmp;

    private Path file(String name, String data) throws Exception {
        Path path = tmp.resolve(name);
        Files.writeString(path, data);
        return path;
    }

    private int run(String name, Path r2, String... flags) throws Exception {
        var args = new ArrayList<>(List.of("plot","--r2",r2.toString(),"--out",tmp.resolve(name).toString()));
        args.addAll(List.of(flags));
        try (var sink = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return LdlinkPlot.run(args.toArray(String[]::new), sink, sink);
        }
    }

    private Document svg(String result) throws Exception {
        return DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(tmp.resolve(result + "/heatmap.svg").toFile());
    }

    private static Element cell(Document doc, String x, String y) {
        var cells = doc.getElementsByTagName("rect");
        for (int i=0;i<cells.getLength();i++) {
            Element el=(Element)cells.item(i);
            if (x.equals(el.getAttribute("data-x")) && y.equals(el.getAttribute("data-y"))) return el;
        }
        throw new AssertionError("Missing cell " + x + "," + y);
    }

    @Test void heatmapUsesSpecifiedPaletteOrderAndAnnotation() throws Exception {
        Path r2=file("r.tsv","RS_number\trs1\trs2\nrs1\t1\t0.25\nrs2\t0.25\t1\n");
        Path order=file("order.tsv","rs2\tA & B\t#ffee00\nrs1\tC\t#dddddd\n");
        Path palette=file("palette.tsv","0\t#ffffff\n0.25\t#ffcabe\n1\t#ff0000\n");
        assertEquals(0,run("plot",r2,"--order",order.toString(),"--palette",palette.toString()));
        var doc=svg("plot");
        var first=cell(doc,"rs2","rs2");
        assertEquals("#ff0000",first.getAttribute("fill"));
        assertEquals("#ffcabe",cell(doc,"rs1","rs2").getAttribute("fill"));
        assertTrue(Double.parseDouble(first.getAttribute("y")) > Double.parseDouble(cell(doc,"rs1","rs1").getAttribute("y")));
        assertTrue(doc.getDocumentElement().getTextContent().contains("A & B"));
    }

    @Test void originalTrianglesUseDPrimeAboveAndRSquaredBelow() throws Exception {
        Path r=file("r.tsv","RS_number\trs1\trs2\trs3\nrs1\t1\t0.25\tNA\nrs2\t0.25\t1\tNA\nrs3\tNA\tNA\tNA\n");
        Path d=file("d.tsv","RS_number\trs1\trs2\trs3\nrs1\t1\t0.75\tNA\nrs2\t0.75\t1\tNA\nrs3\tNA\tNA\tNA\n");
        assertEquals(0,run("plot",r,"--style","nci","--dprime",d.toString()));
        var doc=svg("plot");
        assertEquals("#0000ff",cell(doc,"rs2","rs1").getAttribute("fill"));
        assertEquals("0.75",cell(doc,"rs2","rs1").getAttribute("fill-opacity"));
        assertEquals("#ff0000",cell(doc,"rs1","rs2").getAttribute("fill"));
        assertEquals("0.25",cell(doc,"rs1","rs2").getAttribute("fill-opacity"));
        assertEquals("#800080",cell(doc,"rs1","rs1").getAttribute("fill"));
        assertEquals("0.1",cell(doc,"rs3","rs3").getAttribute("fill-opacity"));
        assertTrue(Files.readString(tmp.resolve("plot/WARNINGS.md")).contains("5 cells"));
    }

    @Test void largeMatricesRetainAllCellsInTheEmbeddedPng() throws Exception {
        int n=129;
        var rows = new StringBuilder("RS_number");
        for(int i=0;i<n;i++) rows.append("\trs").append(i);
        rows.append('\n');
        for(int i=0;i<n;i++) {
            rows.append("rs").append(i);
            for(int j=0;j<n;j++) rows.append(i==j ? "\t1" : "\t0");
            rows.append('\n');
        }
        assertEquals(0,run("large",file("large.tsv",rows.toString())));
        Element img=(Element)svg("large").getElementsByTagName("image").item(0);
        String png=img.getAttribute("xlink:href").substring("data:image/png;base64,".length());
        var raster=ImageIO.read(new ByteArrayInputStream(Base64.getDecoder().decode(png)));
        assertEquals(n,raster.getWidth()); assertEquals(n,raster.getHeight());
        assertEquals(0xff0000,raster.getRGB(0,n-1)&0xffffff);
        assertEquals(0xffffff,raster.getRGB(0,0)&0xffffff);
    }

    @Test void malformedAndUnmatchedMatricesHaveNoPlot() throws Exception {
        Path good=file("r.tsv","RS_number\trs1\trs2\nrs1\t1\t0\nrs2\t0\t1\n");
        Path other=file("d.tsv","RS_number\trs1\trs3\nrs1\t1\t0\nrs3\t0\t1\n");
        assertEquals(2,run("mismatch",good,"--style","nci","--dprime",other.toString()));
        assertEquals(2,run("asym",file("asym.tsv","RS_number\trs1\trs2\nrs1\t1\t0\nrs2\t1\t1\n")));
        assertEquals(2,run("order",good,"--order",file("bad-order","rs1\nrs1\n").toString()));
        assertFalse(Files.exists(tmp.resolve("mismatch/heatmap.svg")));
    }
}
