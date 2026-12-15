/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import org.apache.commons.csv.CSVFormat;
import org.w3c.dom.Element;
import java.util.List;
import java.util.Map;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CcplotrLayoutTest {
    @TempDir Path dir;

    private static List<CcplotrLayout.Input> raw(double tiny) {
        return List.of(new CcplotrLayout.Input(1,"T","A","L","R",9),
            new CcplotrLayout.Input(2,"B","A","L","R",7),new CcplotrLayout.Input(3,"T","B","L","L",7),
            new CcplotrLayout.Input(4,"A","A","R","R",5),new CcplotrLayout.Input(5,"T","T","L","L",-2),
            new CcplotrLayout.Input(6,"B","A","Q","R",tiny));
    }

    @Test void preservesCirclizeGroupedSectorsAndReversedOutgoingAndIncomingAllocation() {
        var result=CcplotrLayout.calculate(raw(.5),false,new ArrayList<>());
        assertEquals(List.of("A|R","B|L","B|Q","T|L"),result.sectors().stream().map(CcplotrLayout.Sector::key).toList());
        var first=result.sectors().get(0);
        assertEquals(26.5,first.mass());
        assertEquals(360,first.start());
        assertEquals(207.95081967213116,first.end(),1e-12);
        assertEquals(3,first.gap());
        assertEquals(1,result.sectors().get(1).gap());
        assertArrayEquals(new double[]{18,7,9,5,2,.5},result.chords().stream().mapToDouble(CcplotrLayout.Chord::x1).toArray());
        assertArrayEquals(new double[]{26.5,17.5,14,10.5,20,5.5},result.chords().stream().mapToDouble(CcplotrLayout.Chord::x2).toArray());
        assertArrayEquals(new int[]{5,4,2,3,4,2},result.chords().stream().mapToInt(CcplotrLayout.Chord::order2).toArray());
        assertEquals(-2,result.chords().get(4).value2());
        assertEquals(1,result.chords().get(4).width());
        assertEquals(5,result.chords().get(0).width());
    }

    @Test void equalizesSectorMassUsingBothOutgoingAndIncomingAbsoluteWeights() {
        var r=CcplotrLayout.calculate(raw(.5),true,new ArrayList<>());
        for (var sector:r.sectors()) assertEquals(1,sector.mass(),2e-15);
        assertEquals(272.5,r.sectors().get(0).end(),1e-13);
        assertEquals(.45,r.chords().get(0).value1());
        assertEquals(9/26.5,r.chords().get(0).value2());
        assertEquals(.39622641509433965,r.chords().get(3).x2(),1e-15);
        assertEquals(1,r.chords().get(4).x2(),1e-15);
    }

    @Test void negligibleSectorReductionRetainsSourceIdsAndRecomputesLinkPositions() {
        var w=new ArrayList<String>();
        var r=CcplotrLayout.calculate(raw(1e-8),false,w);
        assertEquals(3,r.sectors().size());
        assertEquals(5,r.chords().size());
        assertEquals(26,r.chords().get(0).x2());
        assertEquals(4,r.chords().get(0).order2());
        assertTrue(w.get(0).contains("reduced"));
    }

    @Test void equalScoresKeepUndefinedWidthAndDrawTheRDeviceFallbackWithEscapedText() throws Exception {
        var rows=List.of(new CcplotrLayout.Input(7,"A","B","X&","R",1),new CcplotrLayout.Input(9,"B","A","P","Y",1));
        var w=new ArrayList<String>();
        CcplotrLayout.draw(dir,rows,Map.of("A","#ABCDEF","B","#003344"),Map.of("A|X&",.25),
            Map.of("A|X&","#8554BE"),List.of(.25,1.0),List.of("#dddddd","#333333"),false,true,1,w);
        assertTrue(w.stream().anyMatch(x->x.contains("undefined")));
        var parsed=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("circos.svg").toFile());
        assertEquals("Cell–cell interactions",parsed.getElementsByTagName("title").item(0).getTextContent());
        assertTrue(parsed.getDocumentElement().getTextContent().contains("X&"));
        assertTrue(Files.readString(dir.resolve("chords.tsv")).contains("\tNA\ttrue"));
        try (var reader=Files.newBufferedReader(dir.resolve("sectors.tsv"));
             var table=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            var b=table.getRecords().stream().filter(r->r.get("sector").equals("B|P")).findFirst().orElseThrow();
            assertEquals("NA",b.get("mean_exp"));
            assertEquals("#003344",b.get("cell_colour"));
            assertEquals("NA",b.get("expression_colour"));
        }
        assertTrue(Files.readString(dir.resolve("circos.svg")).contains("class=\"arrowhead\""));
    }

    @Test void cellHighlightPrefixesAndMetacharactersMatchOriginalDrawnArcs() throws Exception {
        // Original cc_circos → highlight.sector → draw.sector, in actual draw order.
        var rows=List.of(new CcplotrLayout.Input(1,"A+","Z","L","R",4),new CcplotrLayout.Input(2,"Alpha","Z","L","R",3),
            new CcplotrLayout.Input(3,"A","Alpha","L","R",2),new CcplotrLayout.Input(4,"Z","A","L","R",1));
        var colors=Map.of("A+","#AA0011","Alpha","#EE1100","A","#137755","Z","#5544BB");
        CcplotrLayout.draw(dir,rows,colors,Map.of(),Map.of(),List.of(),List.of(),false,false,1,new ArrayList<>());
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("circos.svg").toFile());
        var paths=doc.getElementsByTagName("path");
        var found=new ArrayList<String>();
        var starts=new ArrayList<Double>();
        var ends=new ArrayList<Double>();
        for(int i=0;i<paths.getLength();i++) {
            Element p=(Element)paths.item(i);
            if(colors.containsValue(p.getAttribute("fill"))) {
                found.add(p.getAttribute("fill"));
                starts.add(Double.parseDouble(p.getAttribute("data-start-degree")));
                ends.add(Double.parseDouble(p.getAttribute("data-end-degree")));
            }
        }
        assertEquals(List.of("#AA0011","#EE1100","#137755","#5544BB"),found);
        assertArrayEquals(new double[]{360,232.25,360,142},starts.stream().mapToDouble(Double::doubleValue).toArray(),1e-12);
        assertArrayEquals(new double[]{145,145,145,3},ends.stream().mapToDouble(Double::doubleValue).toArray(),1e-12);
    }

    @Test void allZeroScoresCannotDefineACircle() {
        assertThrows(IllegalArgumentException.class,()->CcplotrLayout.calculate(
            List.of(new CcplotrLayout.Input(1,"A","B","X","Y",0)),false,new ArrayList<>()));
    }
}
