/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2Wald;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2WaldCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String CORE = "gene\tbaseMean\tlog2FoldChange\tlfcSE";
    private static final String FULL = CORE + "\tstat\tpvalue\tpadj";
    private static final String FIT = CORE + "\n01\t1\t2\t1\n1\t20\t-2\t1\nβ\t30\t1\t0.5\n";

    private Path run(int code, String input, String... extra) throws IOException {
        Path out = dir.resolve("run " + ++attempt);
        Path file = dir.resolve("input " + attempt + ".tsv");
        if (input != null) Files.writeString(file,input);
        var args = new ArrayList<>(List.of("wald","--no-config","--no-log","--input",file.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(code,Deseq2InferenceCli.run(args.toArray(String[]::new),stream,stream),bytes::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        if (code != 0) {
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String f : List.of("results.tsv","selected.tsv","wald-ranks.tsv","filter.tsv","audit.tsv"))
                assertFalse(Files.exists(out.resolve(f)));
        }
        return out;
    }

    private static List<String> rows(Path out, String name) throws IOException {
        return Files.readAllLines(out.resolve(name+".tsv"));
    }

    private static double value(Path out, int row, int col) throws IOException {
        return Double.parseDouble(rows(out,"results").get(row).split("\t")[col]);
    }

    @Test void signedRankingPreservesTiesAndIds() throws IOException {
        Path a = run(0,FIT,"--filtering","false");
        assertEquals(List.of("gene\tstat","01\t2.0","β\t2.0","1\t-2.0"),rows(a,"wald-ranks"));
        assertEquals(0.0455002638963584,value(a,1,5),1e-15);
        assertEquals(value(a,1,5),value(a,1,6));
        assertEquals(rows(a,"results"),rows(a,"selected"));
        assertFalse(Files.exists(a.resolve("filter.tsv")));
        Path b = run(0,FIT);
        assertEquals(51,rows(b,"filter").size());
        assertEquals(1,rows(b,"filter").stream().filter(s -> s.endsWith("\ttrue")).count());
        assertEquals(rows(a,"results"),rows(b,"results"));
    }

    @Test void changingScreenNeverChangesTheFamily() throws IOException {
        Path a = run(0,FIT,"--min-abs-lfc","1");
        Path b = run(0,FIT,"--min-abs-lfc","1","--inclusive","true");
        Path c = run(0,FIT,"--lfc-threshold","1");
        assertEquals(rows(a,"results"),rows(b,"results"));
        assertEquals(3,rows(a,"selected").size());
        assertEquals(4,rows(b,"selected").size());
        assertNotEquals(rows(a,"results"),rows(c,"results"));
        assertFalse(Files.exists(c.resolve("wald-ranks.tsv")));
        assertEquals(0.16000515196308716,value(c,1,5),1e-14);
        assertEquals(2,value(c,1,4));
        assertEquals(1,rows(c,"selected").size());
    }

    @Test void oneSidedProbabilityUsesUnclippedScore() throws IOException {
        Path up = run(0,FIT,"--alternative","greater");
        Path down = run(0,FIT,"--alternative","less");
        assertEquals(0,value(up,2,4));
        assertEquals(0.9772498680518208,value(up,2,5),1e-15);
        assertEquals(-2,value(down,2,4));
        assertEquals(0.0227501319481792,value(down,2,5),1e-15);
        assertEquals(value(down,2,5),value(up,1,5));
        Path raw = run(0,CORE+"\na\t1\t0\t1\n","--alternative","less","--alpha","0.5","--screen","pvalue");
        assertEquals(1,rows(raw,"selected").size());
        assertTrue(Files.readString(raw.resolve("WARNINGS.md")).contains("raw P values"));
    }

    @Test void absoluteAndHistoricalHypotheses() throws IOException {
        Path older = run(0,FIT,"--lfc-threshold","1","--alternative","greaterAbs2014");
        assertEquals(-1,value(older,2,4));
        assertEquals(0.317310507862914,value(older,2,5),1e-14);
        assertEquals(1,value(older,3,5));
        Path within = run(0,FIT,"--lfc-threshold","1.5","--alternative","lessAbs");
        assertEquals(1,value(within,3,4));
        assertEquals(0.158655253931457,value(within,3,5),1e-14);
        assertEquals(0,value(within,1,4));
        assertEquals(0.6914624612740131,value(within,2,5),1e-14);
        Path upshot = run(0,FIT,"--alternative","greaterAbsUPSHOT");
        assertEquals(value(older,2,4)*2,value(upshot,2,4));
        assertEquals(0.0455002638963584,value(upshot,2,5),1e-15);
    }

    @Test void preserveMissingRawPButRecomputeAdjustedFamily() throws IOException {
        String input = FULL + "\nzero\t0\tNA\tNA\tNA\tNA\tNA\n"
                + "excluded\t2\t-6\t1\t-6\tNA\tNA\n"
                + "filtered\t3\t2\t1\t2\t0.0455002638963584\tNA\n"
                + "replacement\t0\t0\t0\t0\t1\t1\n";
        Path out = run(0,input,"--filtering","false");
        assertTrue(rows(out,"results").get(1).endsWith("\tNA\tNA\tNA\tNA\tNA"));
        assertTrue(rows(out,"results").get(2).endsWith("\t-6.0\tNA\tNA"));
        assertEquals(0.0910005277927168,value(out,3,6),1e-15);
        assertEquals(1,value(out,4,5));
        assertEquals(3,rows(out,"wald-ranks").size());
        assertTrue(rows(out,"audit").get(2).contains("SOURCE_P_MISSING"));
        assertTrue(rows(out,"audit").get(4).contains("ZERO_AFTER_REPLACEMENT"));
        Path alt = run(0,input,"--alternative","greater","--lfc-threshold","1");
        assertTrue(rows(alt,"results").get(2).endsWith("\t0.0\tNA\tNA"));
        assertEquals(1,value(alt,4,5));
    }

    @Test void studentTAndUnavailableDegreesOfFreedom() throws IOException {
        String data = CORE + "\ttDegreesFreedom\na\t2\t1\t1\t1\nb\t10\t-1\t1\tNA\nc\t4\t1\t1\t4.5\n";
        Path out = run(0,data);
        assertEquals(0.5,value(out,1,5),1e-14);
        assertTrue(rows(out,"results").get(2).endsWith("\t-1.0\tNA\tNA"));
        assertTrue(value(out,3,5) < 0.5);
        run(2,data,"--alternative","greaterAbsUPSHOT");
        run(2,data.replace("4.5","0"));
    }

    @Test void preserveMissingValuesAndRejectMismatchedInputStatistics() throws IOException {
        Path out = run(0,FULL+"\na\t12\t1\t1\t1\tNaN\tNaN\n","--filtering","false");
        assertTrue(rows(out,"results").get(1).endsWith("\tNaN\tNaN"));
        String row = "\na\t12\t2\t1\t2\t0.0455002638963584\t0.0455002638963584\n";
        run(2,FULL+row.replace("12\t2","12\t-2"));
        run(2,FULL+row.replace("0.0455002638963584","0.0227501319481792"));
        run(2,FULL+row.replace("0.0455002638963584\t","NA\t"));
        run(2,FULL+row.replace("0.0455002638963584","-1"));
    }

    @Test void defaultPreservesSourceValuesAtTheScreenBoundary() throws IOException {
        String data = FULL + "\na\t10\t2\t1\t2.000000000001\t0.045500263897\t0.045500263897\n";
        Path kept = run(0,data,"--alpha","0.045500263897","--filtering","false");
        assertEquals(1,rows(kept,"selected").size());
        assertEquals(2.000000000001,value(kept,1,4));
        Path fresh = run(0,data,"--alpha","0.045500263897","--filtering","false","--recompute","true");
        assertEquals(2,rows(fresh,"selected").size());
        assertEquals(2,value(fresh,1,4));
    }

    @Test void quotedCsvAndExactIdentifiers() throws IOException {
        String csv = "\"\",\"baseMean\",\"log2FoldChange\",\"lfcSE\"\n\"gene,1\",1,1,1\n\"001\",12,1,1\n";
        Path out = run(0,csv,"--format","csv");
        assertTrue(rows(out,"results").get(1).startsWith("gene,1\t"));
        assertTrue(rows(out,"results").get(2).startsWith("001\t"));
        run(2,csv);
    }

    @Test void unavailableAndMalformedInputsWithholdOutputs() throws IOException {
        run(3,null);
        run(2,FIT,"--lfc-threshold","-1");
        run(2,FIT,"--alpha","1");
        run(2,FIT,"--alternative","lessAbs");
        run(2,FIT,"--alternative","LRT");
        for (String line : List.of("01\t3\t2\t1","bad\t5\t1\t0","bad\t-2\t1\t1","bad\t1\t3\t-2",
                "bad\t3\t2\tInf","bad\t2\t\t1","bad\t1\t2"," id\t1\t-2\t1"))
            run(2,FIT+line+"\n");
    }

    @Test void extremeTailsAreNotSubtractedFromOne() {
        var test = new Deseq2Wald.Test(Deseq2Wald.Alternative.greaterAbs,0,false);
        assertEquals(1.523970604832105e-23,test.evaluate(-10,1,0).pvalue(),1e-37);
        assertThrows(IllegalArgumentException.class,() -> test.evaluate(Double.NaN,1,0));
        assertThrows(IllegalArgumentException.class,() -> test.evaluate(1,0,0));
    }
}
