/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;

import org.jlinalg.cli.SeqPatternPlot.Series;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.w3c.dom.Element;
import static org.junit.jupiter.api.Assertions.*;

class SeqPatternPlotTest {
    @TempDir Path tmp;

    private Element plot(List<Series> curves, int up, int down) throws Exception {
        Path svg = tmp.resolve("profile.svg");
        SeqPatternPlot.write(svg,curves,up,down);
        var db = DocumentBuilderFactory.newInstance();
        db.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        db.setNamespaceAware(true);
        Element root = db.newDocumentBuilder().parse(svg.toFile()).getDocumentElement();
        assertEquals("http://www.w3.org/2000/svg",root.getNamespaceURI());
        assertTrue(root.getTextContent().contains("Relative frequency"));
        assertTrue(root.getTextContent().contains("Distance to reference point (bp)"));
        assertEquals(curves.size(),root.getElementsByTagName("polyline").getLength());
        return root;
    }

    private static double attr(Element e, String name) {
        return Double.parseDouble(e.getAttribute(name));
    }

    private static Element first(Element e, String label) {
        return (Element)e.getElementsByTagName(label).item(0);
    }

    private static Series simple(String name) {
        return new Series(name,new double[]{-1,1},new double[]{0,1});
    }

    @Test void nominalBoundsFractionalCentersAndReferenceLine() throws Exception {
        double[] x = {-7,-6.5,0,2.5,3}, y = {0,.02,.3,.11,0};
        var root = plot(List.of(new Series("Single",x,y)),7,3);
        assertEquals(-7,attr(root,"data-x-min"));
        assertEquals(3,attr(root,"data-x-max"));
        assertEquals(0,attr(root,"data-y-min"));
        assertEquals(.315,attr(root,"data-y-max"),1e-15);
        double left = attr(root,"data-left"), top = attr(root,"data-top");
        double width = attr(root,"data-plot-width"), height = attr(root,"data-plot-height");
        var line = first(root,"polyline");
        assertEquals("#000000",line.getAttribute("stroke"));
        assertFalse(line.hasAttribute("clip-path"));
        String[] points = line.getAttribute("points").split(" ");
        assertEquals(x.length,points.length);
        for (int i=0;i<points.length;i++) {
            String[] pair = points[i].split(",");
            assertEquals(x[i],10*(Double.parseDouble(pair[0])-left)/width-7,1e-12);
            assertEquals(y[i],.315*(1-(Double.parseDouble(pair[1])-top)/height),1e-15);
        }
        var lines=root.getElementsByTagName("line");
        int refs=0;
        for (int i=0;i<lines.getLength();i++) {
            var l=(Element)lines.item(i);
            if (!"reference".equals(l.getAttribute("class"))) continue;
            refs++;
            assertEquals(left+.7*width,attr(l,"x1"),1e-10);
            assertEquals(attr(l,"x1"),attr(l,"x2"));
            assertEquals(top,attr(l,"y1"));
            assertEquals(top+height,attr(l,"y2"));
            assertFalse(l.getAttribute("stroke-dasharray").isEmpty());
        }
        assertEquals(1,refs);
    }

    @Test void allZeroProfileAndSingleton() throws Exception {
        var root = plot(List.of(new Series("zero",new double[]{0},new double[]{0})),0,5);
        assertEquals(1,attr(root,"data-y-max"));
        var dot=first(root,"circle");
        assertEquals(attr(root,"data-left"),attr(dot,"cx"));
        assertEquals(attr(root,"data-top")+attr(root,"data-plot-height"),attr(dot,"cy"));
    }

    @Test void multipleSeriesShareTheLargestScaleAndPreserveXmlNames() throws Exception {
        String unsafe="β & <script>\"quoted\" '名' 🟢";
        var root=plot(List.of(simple(unsafe),new Series("other",new double[]{.5},new double[]{3})),1,1);
        assertEquals(3.15,attr(root,"data-y-max"),1e-14);
        assertEquals(0,root.getElementsByTagName("script").getLength());
        assertEquals(unsafe,first(root,"polyline").getAttribute("data-series"));
        assertEquals(unsafe,first(first(root,"polyline"),"title").getTextContent());
        assertTrue(root.getTextContent().contains(unsafe));
        assertEquals(2,root.getElementsByTagName("polyline").getLength());
    }

    @Test void twelveLongLabelsKeepFullNamesAndWrapLegend() throws Exception {
        List<Series> series=new ArrayList<>();
        for (int i=0;i<12;i++) series.add(simple("λ".repeat(120)+"🟢"+i));
        var root=plot(series,1,1);
        var labels=root.getElementsByTagName("g");
        var styles=new HashSet<String>();
        int legendCount=0;
        for (int i=0; i<labels.getLength(); i++) {
            var g=(Element)labels.item(i);
            if (!"legend".equals(g.getAttribute("class"))) continue;
            assertEquals(series.get(legendCount++).name(),first(g,"title").getTextContent());
            var line=first(g,"line");
            assertTrue(attr(line,"y1")<attr(root,"data-top")-8);
            assertTrue(styles.add(line.getAttribute("stroke")+" "+line.getAttribute("stroke-dasharray")));
            assertTrue(first(g,"text").getTextContent().contains("…"));
        }
        assertEquals(12,legendCount);
        assertTrue(attr(root,"height")>attr(root,"data-top")+attr(root,"data-plot-height"));
    }

    @ParameterizedTest @ValueSource(doubles={1e-300,1e-6,1e8,1e300})
    void scientificLabelsStayFinite(double v) throws Exception {
        var root=plot(List.of(new Series("test",new double[]{0},new double[]{v})),
                Integer.MAX_VALUE,Integer.MAX_VALUE);
        var ticks=root.getElementsByTagName("text");
        boolean scientific=false;
        for(int i=0;i<ticks.getLength();i++) {
            String label=ticks.item(i).getTextContent();
            if (label.matches("[0-9.]+e-?[0-9]+")) scientific=true;
            assertFalse(label.contains("Infinity") || label.contains("NaN"));
        }
        assertTrue(scientific);
    }

    private void invalid(List<Series> s,int up,int down) {
        Path path=tmp.resolve("bad.svg");
        assertThrows(IOException.class,()->SeqPatternPlot.write(path,s,up,down));
        assertFalse(Files.exists(path));
    }

    @ParameterizedTest @ValueSource(strings={"", " ", "bad\u0000", "bad\n", "bad\ud800", "bad\uffff"})
    void rejectUnprintableNames(String name) { invalid(List.of(simple(name)),1,1); }

    @ParameterizedTest @ValueSource(doubles={Double.NaN,Double.POSITIVE_INFINITY,Double.NEGATIVE_INFINITY,-2})
    void rejectInvalidAxesOrNegativeValues(double v) {
        invalid(List.of(new Series("a",new double[]{0},new double[]{v})),1,1);
        invalid(List.of(new Series("a",new double[]{v},new double[]{0})),1,1);
    }

    @Test void rejectInvalidCollectionLimitsAndShapes() {
        invalid(List.of(),1,1);
        invalid(List.of(simple("one"),simple("one")),1,1);
        invalid(List.of(new Series("one",new double[]{0},new double[2])),1,1);
        invalid(List.of(new Series("one",new double[0],new double[0])),1,1);
        invalid(List.of(simple("one")),0,0);
        invalid(List.of(simple("one")),-1,2);
        invalid(List.of(simple("one")),2,0);
        invalid(List.of(simple("one")),1,-1);
        var records=new ArrayList<Series>();
        for(int i=0;i<13;i++) records.add(simple("k"+i));
        invalid(records,1,1);
    }
}
