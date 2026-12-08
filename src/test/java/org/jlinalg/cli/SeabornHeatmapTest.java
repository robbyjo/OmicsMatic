/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.awt.Color;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeabornHeatmapTest {
    @TempDir Path temp;
    private int run(String op,String tag,String... extra) {
        var args = new ArrayList<>(List.of(op,"--input",temp.resolve("matrix.tsv").toString(),"--out",temp.resolve(tag).toString()));
        args.addAll(List.of(extra));
        var sink = new PrintStream(new ByteArrayOutputStream());
        return SeabornHeatmap.run(args.toArray(String[]::new),sink,sink);
    }

    @Test void nearestNeighborChainPreservesScipyTieOrderAndCopheneticDistances() {
        double[][] data = {{1,1},{1,0},{0,1},{0,0},{1,1},{2,0}};
        double[] heights = {1.612899020449196,2.23606797749979,1.96638416050035,1.6625703849682212};
        int index = 0;
        for (String method : List.of("average","complete","ward","weighted")) {
            var tree = SeabornLinkage.cluster(data,true,method,"euclidean");
            assertArrayEquals(new int[]{5,1,3,2,0,4},tree.order());
            assertEquals(heights[index++],tree.merges()[4].height(),1e-14);
            assertEquals(new SeabornLinkage.Merge(0,4,0,2),tree.merges()[0]);
            assertEquals(6,tree.merges()[4].size());
        }
        var single = SeabornLinkage.cluster(data,true,"single","euclidean");
        assertArrayEquals(new int[]{5,3,2,1,0,4},single.order());
        assertEquals(new SeabornLinkage.Merge(5,9,1,6),single.merges()[4]);
    }

    @Test void scalingMatchesPandasAxisConventionAndSampleStandardDeviation() {
        double[][] a = {{4,6,8},{20,30,40}};
        SeabornHeatmap.scale(a,true,true);
        assertArrayEquals(new double[]{-1,0,1},a[0]); assertArrayEquals(a[0],a[1]);
        double[][] b = {{4,6,Double.NaN},{20,6,20},{36,6,30}};
        SeabornHeatmap.scale(b,false,false);
        assertArrayEquals(new double[]{0,Double.NaN,Double.NaN},b[0]);
        assertArrayEquals(new double[]{.5,Double.NaN,0},b[1]);
    }

    @Test void heatmapPreservesDuplicatesMaskedCellsAndColorEndpoint() throws Exception {
        Files.writeString(temp.resolve("matrix.tsv"),"region\tcase\tcontrol\nx\t0\tNaN\nx\t0.5\t1\n");
        assertEquals(0,run("heatmap","plain","--width","400","--height","400"));
        Path out=temp.resolve("plain");
        assertEquals("region\tcase\tcontrol\nx\t0.0\tNaN\nx\t0.5\t1.0\n",Files.readString(out.resolve("matrix.tsv")));
        assertEquals(1,Files.readAllLines(out.resolve("row-linkage.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Repeated axis labels"));
        var png=ImageIO.read(out.resolve("heatmap.png").toFile());
        assertEquals(new Color(3,5,26).getRGB(),png.getRGB(50,30));
        assertEquals(Color.WHITE.getRGB(),png.getRGB(220,30));
        assertEquals(2,run("heatmap","plain"));
    }

    @Test void clusteringExportsBothAxesAndFailsWhenNormalizationYieldsNa() throws Exception {
        Files.writeString(temp.resolve("matrix.tsv"),"\ts1\ts2\na\t1\t1\nb\t1\t2\nc\t2\t3\n");
        assertEquals(0,run("clustermap","good"));
        assertEquals(3,Files.readAllLines(temp.resolve("good/row-linkage.tsv")).size());
        assertEquals(2,Files.readAllLines(temp.resolve("good/col-linkage.tsv")).size());
        assertEquals(2,run("clustermap","bad","--z-score","0"));
        assertFalse(Files.exists(temp.resolve("bad/heatmap.png")));
        assertTrue(Files.readString(temp.resolve("bad/WARNINGS.md")).contains("constant"));
        assertEquals(0,run("clustermap","mask","--row-cluster","false","--col-cluster","false","--z-score","row"));
    }

    @Test void missingInputSingletonAxisAndMethodMetricCombinationAreActionable() throws Exception {
        assertEquals(3,run("clustermap","missing"));
        Files.writeString(temp.resolve("matrix.tsv"),"g\ta\tb\nx\t1\t2\n");
        assertEquals(2,run("clustermap","one"));
        assertTrue(Files.readString(temp.resolve("one/WARNINGS.md")).contains("--row-cluster false"));
        assertEquals(0,run("clustermap","one-ok","--row-cluster","false"));
        assertEquals(2,run("clustermap","metric","--method","ward","--metric","cosine"));
    }
}
