/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class RecountCliTest {
    @TempDir Path dir;
    private static final String X="gene\tS2\tS1\nA\t120\t100\nB\t80\t300\n";
    private static final String G="gene\tLength\nB\t500\nA\t1000\n";
    private static final String S="sample\tnumMapped\tauc\tmapped_read_count\tpaired_end\tavg_read_length\n"
            +"S1\t1000000\t400000\t4000\tfalse\t100\nS2\t2000000\t200000\t2000\ttrue\t100\n";

    private Path run(int expected, String operation, String x, String g, String s, String... extra) throws Exception {
        Path out=dir.resolve("result");
        var args=new ArrayList<>(List.of(operation,"--counts",dir.resolve("counts").toString(),
                "--genes",dir.resolve("genes").toString(),"--out",out.toString()));
        if (x!=null) Files.writeString(dir.resolve("counts"),x);
        Files.writeString(dir.resolve("genes"),g);
        if (s!=null) {
            Files.writeString(dir.resolve("samples"),s);
            args.addAll(List.of("--samples",dir.resolve("samples").toString()));
        }
        args.addAll(Arrays.asList(extra));
        try (var p=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(expected,RecountCli.run(args.toArray(String[]::new),p,p));
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (expected!=0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected==2?"FAIL2":"SKIP3"));
            assertFalse(Files.exists(out.resolve("rpkm.tsv")));
            assertFalse(Files.exists(out.resolve("counts.tsv")));
        }
        return out;
    }

    private static double value(Path out,String file,int row,String name) throws IOException {
        try (var t=AnalysisFileSupport.open(out.resolve(file+".tsv"),name)) {
            return Double.parseDouble(t.getRecords().get(row).get(name));
        }
    }

    @Test void preparedCountsWithSampleOrder() throws Exception {
        Path o=run(0,"quantify",X,G,S,"--denominator","numMapped");
        assertEquals(60,value(o,"rpkm",0,"S2"));
        assertEquals(600,value(o,"rpkm",1,"S1"));
        assertEquals(1e6/7,value(o,"tpm",0,"S1"),1e-8);
        assertEquals(Math.log(61)/Math.log(2),value(o,"log2-rpkm",0,"S2"));
    }

    @Test void libraryDenominator() throws Exception {
        Path o=run(0,"quantify",X,G,null);
        assertEquals(250000,value(o,"rpkm",0,"S1"),1e-8);
        assertEquals(800000,value(o,"rpkm",1,"S2"),1e-8);
    }

    @Test void pairedConversion() throws Exception {
        Path o=run(0,"quantify",X,G,S,"--mode","reads");
        assertEquals(.6,value(o,"counts",0,"S2"));
        assertEquals(1,value(o,"counts",0,"S1"));
    }

    @Test void nearestEvenAuc() throws Exception {
        Path o=run(0,"quantify",X.replace("120\t100","50\t300"),G,S,"--mode","auc","--target-size","2000");
        assertEquals(0,value(o,"counts",0,"S2"));
        assertEquals(2,value(o,"counts",0,"S1"));
    }

    @Test void mappedScaling() throws Exception {
        Path o=run(0,"quantify",X,G,S,"--mode","mapped","--target-size","100000");
        assertEquals(240,value(o,"counts",0,"S2"));
        assertEquals(25,value(o,"counts",0,"S1"));
    }

    @Test void boundaryMedianAndZeros() throws Exception {
        Path o=run(0,"quantify","gene\ta\tb\tc\td\te\nA\t0\t1\t1\t1\t1\nB\t1\t0\t0\t1\t2\n",G,
                "sample\tnumMapped\na\t10000000\nb\t10000000\nc\t10000000\nd\t10000000\ne\t10000000\n",
                "--denominator","numMapped");
        try (var t=AnalysisFileSupport.open(o.resolve("genes.tsv"),"expression_pass")) {
            var records=t.getRecords();
            assertEquals("true",records.get(0).get("expression_pass"));
            assertEquals("false",records.get(1).get("expression_pass"));
            assertEquals("true",records.get(1).get("keep"));
        }
    }

    @Test void undefinedTpmIsVisible() throws Exception {
        Path o=run(0,"quantify",X.replace("120","0").replace("80","0"),G,S,"--denominator","numMapped");
        assertTrue(Double.isNaN(value(o,"tpm",0,"S2")));
        assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("undefined for S2"));
    }

    @Test void cotwasExcludesMtAfterFiltering() throws Exception {
        Path o=run(0,"cotwas","gene\ta\tb\tc\nx|aa\t1\t2\t8\ny|bb\t4\t5\t6\nz|cc\t9\t10\t11\n",
                "gene\tLength\tSymbol\tgencodeID\nx|aa\t1000\tAA\taa\ny|bb\t1000\tBB\tbb\nz|cc\t1000\tMT-C\tcc\n",
                "sample\tnumMapped\na\t1000000\nb\t1000000\nc\t1000000\n");
        assertEquals(3,Files.readAllLines(o.resolve("rpkm.tsv")).size());
        assertEquals(2e5,value(o,"tpm",0,"a"));
    }

    @Test void constantDistanceFails() throws Exception {
        run(2,"cotwas","gene\ta\tb\tc\nx|aa\t1\t1\t1\ny|bb\t2\t2\t2\n",
                "gene\tLength\tSymbol\tgencodeID\nx|aa\t1000\tAA\taa\ny|bb\t1000\tBB\tbb\n",
                "sample\tnumMapped\na\t1000000\nb\t1000000\nc\t1000000\n");
    }

    @Test void unmatchedSample() throws Exception {run(2,"quantify",X,G,S.replace("S2","S3"));}
    @Test void rejectDuplicateGene() throws Exception {run(2,"quantify",X.replace("B","A"),G,null);}
    @Test void rejectNegative() throws Exception {run(2,"quantify",X.replace("80","-1"),G,null);}
    @Test void rejectInvalidLength() throws Exception {run(2,"quantify",X,G.replace("500","0"),null);}
    @Test void rejectBadModeArgument() throws Exception {run(2,"quantify",X,G,null,"--target-size","1");}
    @Test void skipMissingMatrix() throws Exception {run(3,"quantify",null,G,null);}
}
