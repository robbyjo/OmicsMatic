/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;

class ComplexHeatmapNativeTest {
    @TempDir Path temp;
    private Path file(String name,String contents)throws Exception {
        Path p=temp.resolve(name);Files.writeString(p,contents);return p;
    }
    private int run(Path input,String dest,String... options) {
        var args=new java.util.ArrayList<>(List.of("--matrix",input.toString(),"--out",temp.resolve(dest).toString()));
        args.addAll(List.of(options));
        return ComplexHeatmapNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void stockTieOrderAndLab() throws Exception {
        Path m=file("m","id\tfirst\tzero\topposite\nb\t-1\t0\t1\na\t-1\t0\t1\nd\t1\t0\t-1\nc\t1\t0\t-1\nz\t0\t0\t0\n");
        assertEquals(0,run(m,"plot"));
        assertEquals(List.of("position\tid\tgroup","1\td\t","2\tc\t","3\tz\t","4\tb\t","5\ta\t"),Files.readAllLines(temp.resolve("plot/row-order.tsv")));
        var fills=Files.readAllLines(temp.resolve("plot/colors.tsv"));
        assertEquals("id\topposite\tfirst\tzero",fills.get(0));
        assertEquals("d\t#B3C7CE\t#F0B8AA\t#FFFFFF",fills.get(1));
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("plot/heatmap.svg").toFile());
        assertEquals(6,doc.getElementsByTagName("path").getLength());
    }
    @Test void keyedSplitAndOrders() throws Exception {
        Path m=file("m","id\tx\ty\na\t1\t2\nb\t2\t3\nc\t3\t4\n");
        Path order=file("o","c\nb\na\n"), groups=file("s","id\tgroup\nb\tB\na\tA\nc\tA\n");
        assertEquals(0,run(m,"group","--row-order",order.toString(),"--row-split",groups.toString()));
        assertEquals(List.of("position\tid\tgroup","1\tc\tA","2\ta\tA","3\tb\tB"),Files.readAllLines(temp.resolve("group/row-order.tsv")));
        assertEquals(2,run(m,"bad","--row-order",order.toString(),"--cluster-rows","true"));
        assertFalse(Files.exists(temp.resolve("bad/heatmap.svg")));
    }
    @Test void missingAndEmptyIntersection() throws Exception {
        Path m=file("m","id\tx\ty\na\tNA\t2\nb\t1\tNA\n");
        assertEquals(2,run(m,"missing"));
        assertEquals(0,run(m,"shown","--cluster-rows","false","--cluster-columns","false"));
        assertEquals("a\t#BEBEBE\t"+new ComplexHeatmapPalette(new double[]{0,3},new String[]{"#FFFFFF","#AE2012"}).color(2),
                     Files.readAllLines(temp.resolve("shown/colors.tsv")).get(1));
    }
    @Test void keyedStripsAndEscapedLabels() throws Exception {
        Path m=file("m","id\tx\ty\na&1\t1\t2\nb<2\t2\t3\n");
        Path a=file("annotations","id\ttype\tcount\nb<2\tB\t10\na&1\tA\t0\n");
        Path colors=file("palette","annotation\tvalue\tcolor\ntype\tA\t#0000FF\ntype\tB\t#FF0000\ncount\t0\t#000000\ncount\t10\t#FFFFFF\n");
        assertEquals(0,run(m,"annot","--row-annotations",a.toString(),"--annotation-colors",colors.toString()));
        var rows=Files.readAllLines(temp.resolve("annot/annotations.tsv"));
        assertTrue(rows.contains("row\ta&1\ttype\tA\t#0000FF"));assertTrue(rows.contains("row\tb<2\tcount\t10\t#FFFFFF"));
        assertTrue(Files.readString(temp.resolve("annot/heatmap.svg")).contains("a&amp;1"));
        DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(temp.resolve("annot/heatmap.svg").toFile());
    }
    @Test void malformedSourceAndMissingPrerequisite() throws Exception {
        Path m=file("m","id\tx\tx\na\t1\t2\n");
        assertEquals(2,run(m,"bad"));
        assertEquals(3,run(temp.resolve("absent"),"skip"));
        assertFalse(Files.exists(temp.resolve("skip/matrix.tsv")));
    }
}
