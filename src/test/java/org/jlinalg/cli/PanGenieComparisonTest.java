/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PanGenieComparisonTest {
    @TempDir Path tmp;
    private static final String INPUT = "locus\ttool\tsample\ttype\ttotal_base\ttotal_call\tthreshold\tscore"
            + "\ttp_base\tfp\ttp_call\tfn\tprecision\trecall\tf1\n";
    private static final String OUTPUT = "scope\tlocus\ttool\ttype\tfilt\tthreshold\tn\ttp_base\ttp_call"
            + "\tfp\tfn\tprecision\trecall\tf1\n";
    private static final String ROW = "A\tpangenie\tprivate1\tall\t3\t4\t10\tinf\t2\t1\t3\t1\t0.75\t0.6667\t0.7059\n";

    private String check(String rows, String selected, long count) throws IOException {
        Path source = Files.writeString(tmp.resolve("varcall.csv"),INPUT+rows);
        Path loci = Files.writeString(tmp.resolve("loci"),selected);
        Path table = tmp.resolve("comparison.tsv");
        assertEquals(count,PanGenieComparison.summarize(source,loci,table));
        String s = Files.readString(table);
        assertTrue(s.startsWith(OUTPUT));
        assertEquals(count+1,s.lines().count());
        assertFalse(s.contains("private"));
        return s.substring(OUTPUT.length());
    }

    @Test void poolSamplesBeforeCalculatingMetrics() throws IOException {
        String result = check(ROW+"A\tpangenie\tprivate2\tall\t1\t2\t10\tNA\t1\t0\t1\t0\t1\t1\t1\n","A\n",3);
        assertTrue(result.startsWith("locus\tA\tpangenie\tall\tHigh\t10\t2\t3\t4\t1\t1\t0.8\t0.75\t"));
        assertTrue(result.contains("mean\t.\tpangenie\tall\tHigh\t10\t1\tNA\tNA\tNA\tNA\t0.800\t0.750\t0.774\n"));
    }

    @Test void retainFractionalCreditAndRoundedSourceDiscrepancy() throws IOException {
        String row = "A\tpangenie\tprivate1\tindels\t73\t65\t10\tNA\t41.13\t14\t40\t31.88\tNA\tNA\tNA\n";
        String[] f = check(row,"A",3).lines().findFirst().orElseThrow().split("\t");
        assertEquals("41.13",f[7]);
        assertEquals("31.88",f[10]);
        assertEquals(41.13/73.01,Double.parseDouble(f[12]),1e-15);
    }

    @Test void missingFnBecomesZeroAndEachEmptyDenominatorGivesOne() throws IOException {
        String s = check("""
                A\tpangenie\tprivate1\tsnps\t1\t0\t0\tNA\t0\t0\t0\tNA\tNA\tNA\tNA
                B\tpangenie\tprivate1\tsnps\t1\t0\t0\tNA\t0\t0\t0\t1\tNA\tNA\tNA
                C\tpangenie\tprivate1\tsnps\t0\t1\t0\tNA\t0\t1\t0\t0\tNA\tNA\tNA
                D\tpangenie\tprivate1\tsnps\t2\t1\t0\tNA\t0\t1\t0\t2\tNA\tNA\tNA
                ""","A\nB\nC\nD",4);
        assertEquals("""
                locus\tA\tpangenie\tsnps\tAny\t0\t1\t0\t0\t0\t0\t1\t1\t1
                locus\tB\tpangenie\tsnps\tAny\t0\t1\t0\t0\t0\t1\t1\t0\t0
                locus\tC\tpangenie\tsnps\tAny\t0\t1\t0\t0\t1\t0\t0\t1\t0
                locus\tD\tpangenie\tsnps\tAny\t0\t1\t0\t0\t1\t2\t0\t0\t0
                """,s);
    }

    @Test void highSummaryWeightsLociEquallyAndComputesMedian() throws IOException {
        String s = check("""
                A\tpangenie\tprivate1\tall\t1\t1\t10\tNA\t1\t0\t1\t0\t1\t1\t1
                B\tpangenie\tprivate2\tall\t1\t1\t10\tNA\t1\t0\t1\t0\t1\t1\t1
                C\tpangenie\tprivate3\tall\t80\t80\t10\tNA\t0\t80\t0\t80\t0\t0\t0
                C\tpangenie\tprivate4\tall\t80\t80\t10\tNA\t0\t80\t0\t80\t0\t0\t0
                ""","B\nC\nA",5);
        assertTrue(s.contains("mean\t.\tpangenie\tall\tHigh\t10\t3\tNA\tNA\tNA\tNA\t0.667\t0.667\t0.667\n"));
        assertTrue(s.endsWith("median\t.\tpangenie\tall\tHigh\t10\t3\tNA\tNA\tNA\tNA\t1.000\t1.000\t1.000\n"));
    }

    @Test void thresholdsAndToolSelectionMatchPlot() throws IOException {
        StringBuilder rows = new StringBuilder();
        for (String tool : new String[]{"pangenie","locityper","locityper_loo","nygc"}) {
            for (String q : new String[]{"0","0.01","1","10"})
                rows.append(ROW.replace("pangenie",tool).replace("\t10\t","\t"+q+"\t"));
        }
        String s = check(rows.toString(),"A",11);
        assertFalse(s.contains("locityper_loo"));
        assertTrue(s.contains("pangenie\tall\tHigh\t10\t"));
        assertTrue(s.contains("pangenie\tall\tAny\t0\t"));
        assertTrue(s.contains("locityper\tall\tHigh\t1\t"));
        assertTrue(s.contains("locityper\tall\tAny\t0\t"));
        assertTrue(s.contains("nygc\tall\tHigh\t0\t"));
    }

    @Test void gzipAndExactLocusMatch() throws IOException {
        Path source = compressed("varcall.csv.gz","# header note\n"+INPUT+ROW+ROW.replace("A\tpangenie","AA\tpangenie"));
        Path loci = compressed("loci.gz","A\n");
        Path out = tmp.resolve("result");
        assertEquals(3,PanGenieComparison.summarize(source,loci,out));
        assertFalse(Files.readString(out).contains("AA"));
    }

    private Path compressed(String name, String data) throws IOException {
        Path p = tmp.resolve(name);
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(p))) {
            gzip.write(data.getBytes(StandardCharsets.UTF_8));
        }
        return p;
    }

    @Test void noMatchProducesOnlyHeader() throws IOException {
        assertEquals("",check(ROW,"B\n",0));
    }

    @Test void existingOutputSurvives() throws IOException {
        Path out = Files.writeString(tmp.resolve("out"),"keep");
        Path source = Files.writeString(tmp.resolve("table"),INPUT+ROW);
        Path loci = Files.writeString(tmp.resolve("loci"),"A\n");
        assertThrows(IOException.class,()->PanGenieComparison.summarize(source,loci,out));
        assertEquals("keep",Files.readString(out));
    }

    @ParameterizedTest
    @ValueSource(strings={"","A\nA","A\n\nB","A\t1"," A","NA"})
    void rejectsInvalidWhitelist(String selection) {
        assertThrows(IOException.class,()->check(ROW,selection,0));
        assertFalse(Files.exists(tmp.resolve("comparison.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={"duplicate","sample","type","tool","columns","total","threshold","credit","call","fn","fp"})
    void rejectsInvalidInputBeforePublishing(String field) {
        String input = switch (field) {
            case "duplicate" -> ROW+ROW.replace("\t10\t","\t10.0\t");
            case "sample" -> ROW.replace("private1","");
            case "type" -> ROW.replace("all","other");
            case "tool" -> ROW.replace("pangenie","other");
            case "columns" -> ROW.replace("\t0.7059","");
            case "total" -> ROW.replace("\t3\t4\t","\t3\t2\t");
            case "threshold" -> ROW.replace("\t10\t","\tNaN\t");
            case "credit" -> ROW.replace("\t2\t1\t","\tNA\t1\t");
            case "call" -> ROW.replace("\t3\t1\t","\t1.5\t1\t");
            case "fn" -> ROW.replace("\t1\t0.75","\t0.7\t0.75");
            case "fp" -> ROW.replace("\t1\t3\t","\t-1\t3\t");
            default -> throw new AssertionError();
        };
        assertThrows(IOException.class,()->check(input,"A",0));
        assertFalse(Files.exists(tmp.resolve("comparison.tsv")));
    }

    @Test void rejectsReorderedColumns() throws IOException {
        Path source = Files.writeString(tmp.resolve("data"),INPUT.replace("fp\ttp_call","tp_call\tfp")+ROW);
        Path loci = Files.writeString(tmp.resolve("loci"),"A");
        assertThrows(IOException.class,()->PanGenieComparison.summarize(source,loci,tmp.resolve("not-created")));
    }
}
