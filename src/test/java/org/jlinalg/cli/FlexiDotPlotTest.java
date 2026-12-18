/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.jlinalg.cli.FlexiDotMatch.Segment;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Element;
import static org.junit.jupiter.api.Assertions.*;

class FlexiDotPlotTest {
    @TempDir Path tmp;

    private Element parse(Path file) throws Exception {
        var doc = DocumentBuilderFactory.newDefaultNSInstance().newDocumentBuilder().parse(file.toFile());
        Element root = doc.getDocumentElement();
        assertEquals("http://www.w3.org/2000/svg", root.getNamespaceURI());
        assertEquals("svg", root.getLocalName());
        return root;
    }

    private static double number(Element element, String name) {
        return Double.parseDouble(element.getAttribute(name));
    }

    private static void check(Element element, Segment s) {
        assertEquals(s.reverse() ? "-" : "+", element.getAttribute("data-strand"));
        assertEquals(s.x1(), number(element,"data-x1"));
        assertEquals(s.x2(), number(element,"data-x2"));
        assertEquals(s.y1(), number(element,"data-y1"));
        assertEquals(s.y2(), number(element,"data-y2"));
    }

    @Test void independentAxesAndStrandOrder() throws Exception {
        Path file = tmp.resolve("pair.svg");
        Segment forward = new Segment(1,3,10,12,false);
        Segment reverse = new Segment(3,230,12,221,true);
        FlexiDotPlot.write(file,"read",117,"reference",235,5,List.of(forward,reverse));
        Element root = parse(file);
        var lines = root.getElementsByTagName("line");
        assertEquals(2,lines.getLength());
        Element back = (Element) lines.item(0);
        Element front = (Element) lines.item(1);
        check(back,reverse);
        check(front,forward);
        assertEquals("#009243",back.getAttribute("stroke"));
        assertEquals("#000000",front.getAttribute("stroke"));
        // 708 / (117 + 1) = 6 units per X base and 708 / (235 + 1) = 3 per Y base.
        assertEquals(182,number(back,"x1"));
        assertEquals(816,number(back,"y1"));
        assertEquals(236,number(back,"x2"));
        assertEquals(789,number(back,"y2"));
        assertEquals(170,number(front,"x1"));
        assertEquals(135,number(front,"y1"));
        assertEquals(224,number(front,"x2"));
        assertEquals(162,number(front,"y2"));
        String text = root.getTextContent();
        assertTrue(text.contains("X · 117 bp"));
        assertTrue(text.contains("Y · 235 bp"));
        assertTrue(text.contains("Forward"));
        assertTrue(text.contains("Reverse complement"));
        assertTrue(text.contains("Word length 5 bp"));
        assertFalse(text.contains("No matching words"));
    }

    @Test void studyLayoutFlipsYAxisAndMovesTicksWithoutChangingTheMatches() throws Exception {
        Path file = tmp.resolve("study.svg");
        Segment forward = new Segment(1,3,10,12,false);
        Segment reverse = new Segment(3,230,12,221,true);
        FlexiDotPlot.write(file,"read",117,"reference",235,5,List.of(forward,reverse),true);
        Element root = parse(file);
        var lines = root.getElementsByTagName("line");
        assertEquals(2,lines.getLength());
        Element back = (Element) lines.item(0);
        Element front = (Element) lines.item(1);
        check(back,reverse);
        check(front,forward);
        assertEquals("#009243",back.getAttribute("stroke"));
        assertEquals("#808080",front.getAttribute("stroke"));
        assertEquals(182,number(back,"x1"));
        assertEquals(144,number(back,"y1"));
        assertEquals(171,number(back,"y2"));
        assertEquals(170,number(front,"x1"));
        assertEquals(825,number(front,"y1"));
        assertEquals(798,number(front,"y2"));
        assertTrue(root.getTextContent().contains("Y axis upwards"));
        var labels = root.getElementsByTagName("text");
        boolean bottomZero = false, leftZero = false;
        for (int i = 0; i < labels.getLength(); ++i) {
            Element label = (Element) labels.item(i);
            if (!label.getTextContent().equals("0")) continue;
            bottomZero |= number(label,"x") == 164 && number(label,"y") > 834;
            leftZero |= number(label,"x") < 164 && number(label,"y") == 838.5;
        }
        assertTrue(bottomZero && leftZero);
    }

    @Test void explicitDefaultMatchesOriginalOverload() throws IOException {
        Path defaultFile = tmp.resolve("default.svg"), explicitFile = tmp.resolve("explicit.svg");
        var segments = List.of(new Segment(1,1,50,50,false));
        FlexiDotPlot.write(defaultFile,"X",100,"Y",100,50,segments);
        FlexiDotPlot.write(explicitFile,"X",100,"Y",100,50,segments,false);
        assertEquals(-1L,Files.mismatch(defaultFile,explicitFile));
    }

    @Test void singleBaseMatchIsVisible() throws Exception {
        Path file = tmp.resolve("point.svg");
        Segment point = new Segment(1,1,1,1,true);
        FlexiDotPlot.write(file,"T",1,"A",1,1,List.of(point));
        Element root = parse(file);
        var points = root.getElementsByTagName("circle");
        assertEquals(1,points.getLength());
        Element dot = (Element) points.item(0);
        check(dot,point);
        assertTrue(number(dot,"r") > 0);
        assertEquals("#009243",dot.getAttribute("fill"));
        assertEquals(518,number(dot,"cx"));
        assertEquals(480,number(dot,"cy"));
    }

    @Test void emptyPlotEscapesLabelsAndPreservesLongIdsInTitle() throws Exception {
        Path file = tmp.resolve("empty.svg");
        String x = "<script>\"A&B\"</script>";
        String prefix = "a".repeat(15) + "\uD83E\uDDEC";
        String suffix = "b".repeat(16);
        String y = prefix + "c".repeat(200) + suffix;
        FlexiDotPlot.write(file,x,80,y,90,50,List.of());
        Element root = parse(file);
        assertEquals(0,root.getElementsByTagName("script").getLength());
        assertEquals(0,root.getElementsByTagName("line").getLength());
        assertEquals(0,root.getElementsByTagName("circle").getLength());
        String title = root.getElementsByTagName("title").item(0).getTextContent();
        assertTrue(title.contains(x));
        assertTrue(title.contains(y));
        assertTrue(root.getTextContent().contains(prefix + "…" + suffix));
        assertTrue(root.getTextContent().contains("No matching words"));
    }

    @Test void longAxesDoNotOverflow() throws Exception {
        int max = Integer.MAX_VALUE;
        Path file = tmp.resolve("long.svg");
        FlexiDotPlot.write(file,"read",max,"reference",max,50,
                List.of(new Segment(max-49,1,max,50,false)));
        Element root = parse(file);
        Element line = (Element) root.getElementsByTagName("line").item(0);
        assertTrue(number(line,"x1") < number(line,"x2"));
        assertEquals(872,number(line,"x2"),0.000001);
        assertEquals(126,number(line,"y1"),0.000001);
        assertTrue(root.getTextContent().contains("2,147,483,647 bp"));
        assertTrue(root.getTextContent().contains("2,000,000,000"));
    }

    @Test void rejectInvalidXmlBeforeWriting() {
        Path file = tmp.resolve("invalid.svg");
        assertThrows(IOException.class, () -> FlexiDotPlot.write(file,"bad\u0001id",100,"ref",150,50,List.of()));
        assertFalse(Files.exists(file));
    }

    @Test void leaveExistingFileAlone() throws IOException {
        Path file = Files.writeString(tmp.resolve("existing.svg"),"saved");
        assertThrows(FileAlreadyExistsException.class, () ->
                FlexiDotPlot.write(file,"read",100,"ref",150,50,List.of()));
        assertEquals("saved",Files.readString(file));
    }
}
