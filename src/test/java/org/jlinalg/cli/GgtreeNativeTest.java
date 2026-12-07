/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GgtreeNativeTest {
    @TempDir Path dir;
    private static String[] find(Path p,String col,String key) throws IOException {
        var lines=Files.readAllLines(p);
        int i=Arrays.asList(lines.get(0).split("\t")).indexOf(col);
        return lines.stream().skip(1).map(v->v.split("\t",-1)).filter(v->v[i].equals(key)).findFirst().orElseThrow();
    }
    @Test void apeNumberingAndBranchMidPointsSurviveLadderization() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"((A:2,B:4)pair:3,C:1)root:8;");
        GgtreeNative.run(tree,Map.of("root-position","2"),dir);
        Path n=dir.resolve("nodes.tsv");
        assertArrayEquals(new String[]{"5","1","2.0","A","TRUE","7.0","2.0","6.0","240.0"},find(n,"label","A"));
        assertArrayEquals(new String[]{"4","4","8.0","root","FALSE","2.0","1.75","2.0","210.0"},find(n,"label","root"));
        assertEquals(11,Files.readAllLines(dir.resolve("segments.tsv")).size());
        assertEquals(10,DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure.svg").toFile()).getElementsByTagName("line").getLength());
        GgtreeNative.run(tree,Map.of("right","true"),dir);
        assertEquals("1.0",find(n,"label","A")[6]);
    }
    @Test void branchLengthFallbackUsesDistanceToMostDistantTip() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"(((A:2,B:2):3,C:1):2,D);");
        var m=GgtreeNative.run(tree,Map.of("ladderize","false"),dir);
        assertEquals(false,m.get("x_from_branch_lengths"));
        assertEquals(1,((List<?>)m.get("warnings")).size());
        assertEquals("3.0",find(dir.resolve("nodes.tsv"),"label","D")[5]);
        assertEquals("0.0",find(dir.resolve("nodes.tsv"),"label","D")[2]);
    }
    @Test void firstDuplicateMetadataAndMissingHeatmapTipsFollowOriginal() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"('A B':1,X:3,Z:2);");
        Path meta=Files.writeString(dir.resolve("meta"),"taxon\tgroup\nX\tg1\nX\tg2\nQ\tunused\n");
        Path heat=Files.writeString(dir.resolve("matrix"),"label\tfirst\tsecond\nX\t0\t1\nZ\t1\t0\n");
        var m=GgtreeNative.run(tree,Map.of("heatmap",heat.toString(),"metadata",meta.toString(),"tip-label","group",
                "width","0.5","offset","1"),dir);
        assertEquals(6,m.get("heatmap_tiles"));assertEquals(2L,m.get("missing_heatmap_tiles"));
        assertEquals("g1",find(dir.resolve("nodes.tsv"),"label","X")[9]);
        assertEquals("'A B'",find(dir.resolve("nodes.tsv"),"node","1")[3]);
        String[] tile=find(dir.resolve("heatmap.tsv"),"label","'A B'");
        assertEquals("NA",tile[2]);assertEquals("4.75",tile[3]);assertEquals("none",tile[7]);
        assertEquals("#00FF00",find(dir.resolve("heatmap.tsv"),"label","X")[7]);
    }
    @Test void rejectsDuplicateHeatRowsButNodeJoinKeepsTreeFields() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"(a:1,b:2);");
        Path heat=Files.writeString(dir.resolve("mat"),"id\tx1\na\t1\na\t2\n");
        assertThrows(IOException.class,()->GgtreeNative.run(tree,Map.of("heatmap",heat.toString()),dir));
        Path meta=Files.writeString(dir.resolve("meta"),"x\tnode\tevidence\n99\t3\troot\n");
        GgtreeNative.run(tree,Map.of("metadata",meta.toString()),dir);
        assertEquals("0.0",find(dir.resolve("nodes.tsv"),"node","3")[5]);
        assertEquals("root",find(dir.resolve("nodes.tsv"),"node","3")[9]);
    }
    @Test void legendsKeepActualColoursAndLabelConstantOrMissingTrainingValues() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"(a:1,b:2);");
        Path heat=Files.writeString(dir.resolve("matrix"),"label\ttrait\na\t5\nb\t5\n");
        Path meta=Files.writeString(dir.resolve("meta"),"label\tcategory\na\tX\nb\tY\n");
        GgtreeNative.run(tree,Map.of("heatmap",heat.toString(),"metadata",meta.toString(),"tip-colour","category"),dir);
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure.svg").toFile());
        var groups=doc.getElementsByTagName("g");
        assertEquals(2,groups.getLength());
        var first=javax.xml.xpath.XPathFactory.newInstance().newXPath();
        assertEquals("#F8766D",first.evaluate("//rect[@class='legend-swatch' and @data-value='X']/@fill",doc));
        assertEquals(find(dir.resolve("heatmap.tsv"),"label","a")[7],
                first.evaluate("//rect[@class='legend-swatch' and @data-value='5.0']/@fill",doc));
        assertEquals("0",first.evaluate("count(//rect[@class='legend-ramp'])",doc));
        Files.writeString(heat,"label\ttrait\na\tNA\nb\tNA\n");
        var missingResult=GgtreeNative.run(tree,Map.of("heatmap",heat.toString()),dir);
        assertTrue(missingResult.get("warnings").toString().contains("All plotted heatmap cells are missing"));
        doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure.svg").toFile());
        assertEquals("none",first.evaluate("//rect[@data-value='No observed values']/@fill",doc));
    }
    @Test void unmatchedTextControlsSourceTypeButDoesNotBecomeAColorLevel() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"(a:1,b:2);");
        Path table=Files.writeString(dir.resolve("table"),"id\tvalue\na\t0\nb\t1\nunused\tunknown\n");
        GgtreeNative.run(tree,Map.of("heatmap",table.toString(),"metadata",table.toString(),"tip-colour","value"),dir);
        assertEquals("#F8766D",find(dir.resolve("heatmap.tsv"),"label","a")[7]);
        assertEquals("#00BFC4",find(dir.resolve("heatmap.tsv"),"label","b")[7]);
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure.svg").toFile());
        var xpath=javax.xml.xpath.XPathFactory.newInstance().newXPath();
        assertEquals("#00BFC4",xpath.evaluate("//circle[@data-node='2']/@fill",doc));
        assertEquals("0",xpath.evaluate("count(//rect[@data-value='unknown'])",doc));
        Path mixed=Files.writeString(dir.resolve("mixed"),"id\twhole\tbool\tmixed\na\t01\tT\t1\nb\t02\tF\t1\nunused\t01\tT\tx\n");
        GgtreeNative.run(tree,Map.of("heatmap",mixed.toString()),dir);
        var tiles=Files.readAllLines(dir.resolve("heatmap.tsv"));
        assertEquals("1",tiles.get(1).split("\t")[2]);
        assertEquals("TRUE",tiles.get(3).split("\t")[2]);
        assertEquals(tiles.get(1).split("\t")[7],tiles.get(5).split("\t")[7]);
    }
    @Test void rejectsMultipleTreesAndConflictingLabelFlags() throws Exception {
        Path tree=Files.writeString(dir.resolve("tree"),"(a:1,b:2);(c:1,d:2);");
        assertThrows(IOException.class,()->GgtreeNative.run(tree,Map.of(),dir));
        assertThrows(IOException.class,()->GgtreeNative.run(tree,Map.of("tip-labels","false","tip-label","name"),dir));
    }
}
