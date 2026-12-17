/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.w3c.dom.Element;
import static org.junit.jupiter.api.Assertions.*;

final class XeniumViewCliTest {
    @TempDir Path root;
    private static final String HEADER="transcript_id\tfeature_name\tx_location\ty_location\tqv\tcell_id\n";
    private static final String DATA=HEADER+
            "p1\tA\t10\t20\t20\tUNASSIGNED\np2\tA\t30\t30\t19.99\tc\n"+
            "p3\tB\t50\t40\t34\tc\np4\tC\t90\t40\t20\tc\n";
    private Path run(int expected,String table,String... flags) throws Exception {
        Path file=root.resolve("input.tsv.gz"),out=root.resolve("result");
        if (table!=null) {
            try (var stream=new GZIPOutputStream(Files.newOutputStream(file))) {
                stream.write(table.getBytes(StandardCharsets.UTF_8));
            }
        }
        var args=new ArrayList<>(List.of("map","--input",file.toString(),"--out",out.toString()));
        args.addAll(Arrays.asList(flags));
        var bytes=new ByteArrayOutputStream();
        try (var console=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int result=XeniumViewCli.run(args.toArray(String[]::new),console,console);
            assertEquals(expected,result,bytes.toString(StandardCharsets.UTF_8));
        }
        if (expected!=0) {
            String prefix=expected==2?"FAIL2":"SKIP3";
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(prefix));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(prefix));
            for (String name:List.of("map.svg","counts.tsv","points.tsv"))
                assertFalse(Files.exists(out.resolve(name)));
        }
        return out;
    }

    private static List<Element> circles(Path out) throws Exception {
        var factory=DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        var doc=factory.newDocumentBuilder().parse(out.resolve("map.svg").toFile());
        var points=doc.getElementsByTagName("circle");
        var list=new ArrayList<Element>();
        for (int i=0;i<points.getLength();i++) list.add((Element)points.item(i));
        return list;
    }

    @Test void inclusiveQ20AndUnassignedSpot() throws Exception {
        var out=run(0,DATA);
        var points=circles(out);
        assertEquals(List.of("p1","p3","p4"),points.stream().map(e->e.getAttribute("data-id")).toList());
        assertEquals(4,Files.readAllLines(out.resolve("points.tsv")).size());
        assertTrue(Files.readAllLines(out.resolve("counts.tsv")).get(1).endsWith("\t2\t1\t1\t1"));
    }

    @Test void inclusivePhysicalRectangleUsesEqualScalesAndIncreasingY() throws Exception {
        var out=run(0,DATA,"--view","10,20,50,40","--show-low","true","--genes","B,A");
        var points=circles(out);
        assertEquals(3,points.size());
        assertEquals(60,Double.parseDouble(points.get(0).getAttribute("cx")),1e-8);
        assertEquals(182,Double.parseDouble(points.get(0).getAttribute("cy")),1e-8);
        assertEquals(780,Double.parseDouble(points.get(2).getAttribute("cx")),1e-8);
        assertEquals(542,Double.parseDouble(points.get(2).getAttribute("cy")),1e-8);
        assertEquals("#9caab4",points.get(1).getAttribute("fill"));
        assertTrue(Files.readAllLines(out.resolve("counts.tsv")).get(1).startsWith("B\t"));
    }

    @Test void singletonAndXMLCharacters() throws Exception {
        var out=run(0,HEADER+"id&<>\t<svg>&'\t1\t1\t42\tcell\n");
        var points=circles(out);
        assertEquals(1,points.size());
        assertEquals("id&<>",points.get(0).getAttribute("data-id"));
        assertEquals("<svg>&'",points.get(0).getAttribute("data-feature"));
        assertEquals(420,Double.parseDouble(points.get(0).getAttribute("cx")),1e-8);
        assertEquals(362,Double.parseDouble(points.get(0).getAttribute("cy")),1e-8);
    }

    @Test void emptySelectionIsExplicit() throws Exception {
        var out=run(0,DATA,"--genes","absent");
        assertTrue(circles(out).isEmpty());
        String message=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(message.contains("absent"));
        assertTrue(message.contains("No visible transcripts"));
        assertTrue(Files.readAllLines(out.resolve("counts.tsv")).get(1).endsWith("\t0\t0\t0\t0"));
    }

    @Test void missingPrerequisite() throws Exception { run(3,null); }

    @ParameterizedTest @ValueSource(strings={"0,1,2","0,0,1,0","10,0,1,1","NaN,0,1,1","-1e308,0,1e308,1"})
    void invalidView(String value) throws Exception { run(2,DATA,"--view",value); }

    @ParameterizedTest @ValueSource(strings={"A,B,A","A,","A,,B"," A"})
    void invalidSelection(String value) throws Exception { run(2,DATA,"--genes",value); }

    @Test void invalidBoolean() throws Exception { run(2,DATA,"--show-low","yes"); }

    @ParameterizedTest @ValueSource(strings={"p2\tB\t2\t3\t1\tc","p5\tA\tNaN\t1\t0\tc",
        "p6\tB\t1\tInfinity\t0\tc","p7\tB\t1\t0\t-2\tc","p8\t\t1\t0\t4\tc",
        "p9\tB\t1\t0\t4", "p10\tB\t1\t0\tNaN\tc","p11\tB\u0001\t1\t0\t10\tc"})
    void invalidRowsEvenOutsideSelection(String additional) throws Exception {
        run(2,DATA+additional+"\n","--genes","C");
    }

    @Test void noTranscripts() throws Exception { run(2,HEADER); }
    @Test void duplicateColumns() throws Exception { run(2,DATA.replace("cell_id","qv")); }
}
