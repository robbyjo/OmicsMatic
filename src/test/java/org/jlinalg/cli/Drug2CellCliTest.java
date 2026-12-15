/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Drug2CellCliTest {
    @TempDir Path dir;
    private String write(String name, String text) throws Exception {
        return Files.writeString(dir.resolve(name),text).toString();
    }
    private int run(String output, String... options) {
        var args = new ArrayList<>(List.of("score","--out",dir.resolve(output).toString()));
        args.addAll(List.of(options));
        return Drug2CellCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private List<String> rows(String name) throws Exception { return Files.readAllLines(dir.resolve(name)); }

    @Test void matchedGenesFollowTheExpressionAxisAndEmptySetsAreReported() throws Exception {
        String x = write("x.tsv","cell\tB\tA\tC\nc1\t2\t4\t6\nc2\t0\t1\t5\n");
        String sets = write("s.tsv","set\tgene\nAB\tA\nMissing\tABSENT\nAB\tB\nAB\tA\n");
        assertEquals(0,run("out","--expression",x,"--sets",sets));
        assertEquals(List.of("cell\tAB","c1\t3.0","c2\t0.5"),rows("out/scores.tsv"));
        assertEquals(List.of("set\tgene","AB\tB","AB\tA"),rows("out/targets.tsv"));
        assertEquals(List.of("set","Missing"),rows("out/unmatched-sets.tsv"));
        assertTrue(Files.isRegularFile(dir.resolve("out/WARNINGS.md")));
    }
    @Test void nestedCategoryOrderControlsKeyOrderAndDuplicateSetPrecedence() throws Exception {
        String x = write("x.tsv","cell\tA\tB\none\t2\t7\n");
        String sets = write("s.tsv","category\tset\tgene\nC1\tshared\tA\nC1\tfirst\tA\nC2\tsecond\tB\nC2\tshared\tB\n");
        assertEquals(0,run("first","--expression",x,"--sets",sets));
        assertEquals(List.of("cell\tsecond\tshared\tfirst","one\t7.0\t2.0\t2.0"),rows("first/scores.tsv"));
        assertEquals(0,run("second","--expression",x,"--sets",sets,"--categories","C2,C1"));
        assertEquals(List.of("cell\tshared\tfirst\tsecond","one\t7.0\t2.0\t7.0"),rows("second/scores.tsv"));
        assertEquals(2,run("bad","--expression",x,"--sets",sets,"--categories","absent"));
        assertFalse(Files.exists(dir.resolve("bad/scores.tsv")));
    }
    @Test void aLateInputErrorPublishesOnlyDiagnostics() throws Exception {
        String x=write("x.tsv","cell\tA\na\t2\nb\toops\n");
        String sets=write("s.tsv","set\tgene\none\tA\n");
        assertEquals(2,run("out","--expression",x,"--sets",sets));
        assertFalse(Files.exists(dir.resolve("out/scores.tsv")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("cell b, gene A"));
        assertEquals(3,run("missing","--expression",x,"--sets",dir.resolve("absent.tsv").toString()));
    }
    @Test void nativeTsvPreservesMissingValuesAndSinglePrecision() throws Exception {
        String x=write("x.tsv","cell\tA\tB\na\t16777217\t0\nb\t4\tNaN\n");
        String s=write("s.tsv","set\tgene\na\tA\n");
        assertEquals(0,run("out","--expression",x,"--sets",s,"--dtype","float32"));
        assertEquals(16777216.0,Double.parseDouble(rows("out/scores.tsv").get(1).split("\t")[1]));
        assertEquals("b\tNaN",rows("out/scores.tsv").get(2));
    }

    private String h5(String name, String encoding, boolean raw) throws Exception {
        Path path=dir.resolve(name);
        try (var file=HdfFile.write(path)) {
            file.putGroup("obs").putDataset("_index",new String[]{"one","two","empty"});
            file.putGroup("var").putDataset("_index",new String[]{"A","B","A"});
            if (encoding.equals("dense")) file.putDataset("X",new float[][]{{2,0,6},{0,9,0},{0,0,0}});
            else {
                var x=file.putGroup("X");
                x.putAttribute("encoding-type",encoding);
                x.putAttribute("shape",new int[]{3,3});
                boolean csc=encoding.equals("csc_matrix");
                x.putDataset("indptr",csc ? new int[]{0,1,2,3} : new int[]{0,2,3,3});
                x.putDataset("indices",csc ? new int[]{0,1,0} : new int[]{2,0,1});
                x.putDataset("data",csc ? new float[]{2,9,6} : new float[]{6,2,9});
            }
            file.putGroup("layers").putDataset("altered",new double[][]{{6,0,6},{4,0,4},{2,0,2}});
            if (raw) {
                var group=file.putGroup("raw");
                group.putGroup("var").putDataset("_index",new String[]{"A"});
                group.putDataset("X",new double[][]{{31},{11},{7}});
            }
        }
        return path.toString();
    }

    @Test void denseCsrAndCscKeepDuplicateFeatureNamesAndEmptyCells() throws Exception {
        String sets=write("s.tsv","set\tgene\nAset\tA\nBset\tB\n");
        var expected=List.of("cell\tAset\tBset","one\t4.0\t0.0","two\t0.0\t9.0","empty\t0.0\t0.0");
        for (String storage : List.of("dense","csr_matrix","csc_matrix")) {
            String x=h5(storage+".h5ad",storage,false);
            assertEquals(0,run(storage,"--h5ad",x,"--sets",sets));
            assertEquals(expected,rows(storage+"/scores.tsv"));
            assertEquals(List.of("set\tgene","Aset\tA","Aset\tA","Bset\tB"),rows(storage+"/targets.tsv"));
        }
    }
    @Test void rawAndLayerChooseTheirOwnAxesAndReportFallbacks() throws Exception {
        String x=h5("raw.h5ad","dense",true);
        String sets=write("s.tsv","set\tgene\nS\tA\n");
        assertEquals(0,run("raw","--h5ad",x,"--sets",sets,"--use-raw","true"));
        assertEquals("one\t31.0",rows("raw/scores.tsv").get(1));
        assertEquals(0,run("layer","--h5ad",x,"--sets",sets,"--layer","altered"));
        assertEquals("one\t6.0",rows("layer/scores.tsv").get(1));
        assertEquals(2,run("invalid","--h5ad",x,"--sets",sets,"--layer","altered","--use-raw","true"));
        String noraw=h5("plain.h5ad","dense",false);
        assertEquals(0,run("fallback","--h5ad",noraw,"--sets",sets,"--use-raw","true"));
        assertTrue(Files.readString(dir.resolve("fallback/WARNINGS.md")).contains("no raw"));
    }
}
