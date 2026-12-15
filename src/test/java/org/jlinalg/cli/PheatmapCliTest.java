/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PheatmapCliTest {
    @TempDir Path temp;
    private int run(String... args) {
        try (var log = new PrintStream(new ByteArrayOutputStream())) { return PheatmapCli.run(args,log,log); }
    }
    private Path put(String file,String data) throws Exception { return Files.writeString(temp.resolve(file),data); }
    private String dir(String name) { return temp.resolve(name).toString(); }

    @Test void rendersEscapedLabelsMissingValuesAndExactBoundaries() throws Exception {
        Path input = temp.resolve("matrix.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
            stream.write("id\tX<Y\tZ\nA&B\t-3\t0\nC\t1\tNA\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path colors = put("colors","#67A9CF\n#EF8A62\n"), breaks = put("breaks","-2\n0\n1\n");
        assertEquals(0,run("draw","--matrix",input.toString(),"--out",dir("plot"),"--cluster-rows","false",
                "--cluster-columns","false","--colors",colors.toString(),"--breaks",breaks.toString(),
                "--angle-col","45","--title","Control <1>","--display-numbers","true"));
        var colorsTable = PheatmapMatrix.read(temp.resolve("plot/colors.tsv"));
        assertEquals(List.of("X<Y","Z"),colorsTable.names());
        assertArrayEquals(new String[]{"A&B","#67A9CF","#67A9CF"},colorsTable.rows().get(0));
        assertArrayEquals(new String[]{"C","#EF8A62","#DDDDDD"},colorsTable.rows().get(1));
        assertEquals(List.of("position\tid","1\tA&B","2\tC"), Files.readAllLines(temp.resolve("plot/row-order.tsv")));
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("plot/heatmap.svg").toFile());
        assertEquals("Control <1>",doc.getElementsByTagName("title").item(0).getTextContent());
        assertTrue(doc.getDocumentElement().getTextContent().contains("X<Y"));
        assertTrue(Files.readString(temp.resolve("plot/heatmap.svg")).contains("rotate(-45)"));
        assertTrue(Files.exists(temp.resolve("plot/WARNINGS.md")));
    }
    @Test void exportsBothDendrogramsAndP040Colors() throws Exception {
        Path in = put("x","gene\ts1\ts2\ts3\na\t0\t1\t2\nb\t2\t3\t1\nc\t9\t0\t3\n");
        assertEquals(0,run("draw","--matrix",in.toString(),"--out",dir("cluster"),"--palette","p040"));
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("cluster/heatmap.svg").toFile());
        assertEquals(4,doc.getElementsByTagName("path").getLength());
        assertEquals(101,Files.readAllLines(temp.resolve("cluster/palette.tsv")).size());
        assertTrue(Files.readString(temp.resolve("cluster/palette.tsv")).contains("#005F73"));
        assertTrue(Files.readString(temp.resolve("cluster/palette.tsv")).contains("#AE2012"));
    }
    @Test void columnNormalizationPreservesOrderAndXtAbsMissingPolicies() throws Exception {
        Path counts = put("counts","id\tFlat\tEmpty\tVar\n2\t1\t0\t0\n1\t1\t0\t1\n3\t1\t0\t3\n");
        for (String mode : List.of("pass","omit")) {
            assertEquals(0,run("prepare-composition","--matrix",counts.toString(),"--xtabs-na-action",mode,"--out",dir(mode)));
            String m = mode.equals("pass") ? "NA" : "0.0";
            assertEquals(List.of("id\tFlat\tEmpty\tVar","2\t"+m+"\t"+m+"\t0.0","1\t"+m+"\t"+m+"\t0.3333333333333333","3\t"+m+"\t"+m+"\t1.0"),Files.readAllLines(temp.resolve(mode+"/matrix.tsv")));
            assertTrue(Files.readString(temp.resolve(mode+"/WARNINGS.md")).contains("Flat, Empty"));
        }
    }
    @Test void quotedIdsRoundTripBetweenNativeCommands() throws Exception {
        Path counts = put("quoted","id\t\"Column\twith tab\"\tplain\n\"#row\"\t1\t2\n\"second\"\"row\"\t2\t1\n");
        assertEquals(0,run("prepare-composition","--matrix",counts.toString(),"--out",dir("prepared")));
        assertEquals(0,run("draw","--matrix",dir("prepared/matrix.tsv"),"--cluster-rows","false","--cluster-columns","false","--out",dir("quoted-plot")));
        var matrix = PheatmapMatrix.read(temp.resolve("quoted-plot/matrix.tsv"));
        assertEquals(List.of("Column\twith tab","plain"),matrix.names());
        assertEquals(List.of("#row","second\"row"),matrix.ids());
    }

    @Test void malformedInputsLeaveADiagnostic() throws Exception {
        Path bad = put("bad","id\tcol1\tcol2\na\t1\tword\n");
        assertEquals(2,run("draw","--matrix",bad.toString(),"--out",dir("bad-out")));
        assertTrue(Files.readString(temp.resolve("bad-out/WARNINGS.md")).contains("a, col2"));
        assertFalse(Files.exists(temp.resolve("bad-out/heatmap.svg")));
        Path fractional = put("fraction","id\tcol1\na\t1.5\n");
        assertEquals(2,run("prepare-composition","--matrix",fractional.toString(),"--out",dir("fraction-out")));
    }
}
