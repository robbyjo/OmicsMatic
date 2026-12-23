/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class StudyMrReplicationTest {
    @TempDir Path dir;
    private static final String MAP = "fine\tbroad\nF\tB\nG\tB\n";
    private static final String FIRST = "discovery\tY\tF\tA\trs1\tA\tC\tA\tC\t1\t.2\t4\t1\t1e-6\teffect_only\n";
    private static final String SECOND = "replication\tY\tB\tA\trs1\tA\tT\tA\tT\t1\t.2\t-4\t1\t1e-6\taligned\n";
    private static final String BOTH = FIRST + SECOND;
    private static final String SIGNAL = "Y\tF\tA\tF\tone\t0.7\n";

    private void check(int code, String rows, String map, String signals, String mode) throws IOException {
        Path input = dir.resolve("input.tsv");
        Path out = dir.resolve("out");
        Files.writeString(input,String.join("\t",StudyMrReplication.HEADER)+"\n"+rows);
        var args = new ArrayList<>(List.of("mr-replication","--source",mode,"--input",input.toString(),"--out",out.toString()));
        if (map != null) {
            args.add("--map");
            args.add(Files.writeString(dir.resolve("map.tsv"),map).toString());
        }
        if (signals != null) {
            args.add("--signals");
            args.add(Files.writeString(dir.resolve("sig.tsv"),String.join("\t",StudyMrReplication.SIGNALS)+"\n"+signals).toString());
        }
        var log = new ByteArrayOutputStream();
        var stream = new PrintStream(log);
        assertEquals(code, StudyStatsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        if (code != 0) {
            assertTrue(data("WARNINGS.md").contains(code == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
    }

    private String data(String file) throws IOException {
        return Files.readString(dir.resolve("out").resolve(file)).replace("\r","");
    }

    private void tables(int code, String rows, String signals) throws IOException {
        check(code, rows, MAP, signals, "tables");
    }

    @Test void siblingsShareReplicationButHaveIndependentPosteriors() throws IOException {
        tables(0,BOTH+FIRST.replace("\tF\t","\tG\t"),SIGNAL+"Y\tF\tA\tF\ttwo\t.8\nY\tF\tA\tF\tthree\t.8\nY\tG\tA\tG\tone\t.9\n");
        assertTrue(data("summary.tsv").endsWith("ALL\t2\t2\t1\t1\t1\t2\t2\t2\t2\t1\t1\n"));
        assertTrue(data("associations.tsv").contains("REPLICATED\tOPPOSITE\tF\tEXACT\t3\ttwo\t0.8\tPASS"));
        assertTrue(data("WARNINGS.md").contains("ALIGNED PALINDROMES (1)"));
    }

    @Test void uniqueBroadLabelAndBelowCutoff() throws IOException {
        tables(0,BOTH,SIGNAL.replace("\tF\tone","\tB\tone"));
        assertTrue(data("associations.tsv").contains("\tB\tUNIQUE_PARENT\t1\tone\t0.7\tBELOW"));
        assertTrue(data("WARNINGS.md").contains("UNIQUE_PARENT (1)"));
    }

    @Test void incompletePosteriorIsNotAZero() throws IOException {
        tables(0,BOTH,null);
        assertTrue(data("associations.tsv").contains("\t0\tNA\tNA\tMISSING"));
        assertTrue(data("WARNINGS.md").contains("MISSING PPH4 (1)"));
    }

    @Test void ivwAndCorrectionWithinStageAndCell() throws IOException {
        String sample = FIRST+FIRST.replace("rs1","rs2").replace("\t4\t","\t8\t");
        String other = FIRST.replace("\tA\trs1","\tZ\trs1").replace("\t4\t","\t0\t");
        tables(0,sample+other+FIRST.replace("\tF\t","\tG\t")+SECOND,null);
        var lines = data("estimates.tsv").lines().toList();
        String[] fit = lines.get(1).split("\t");
        assertEquals("Inverse variance weighted",fit[6]);
        assertEquals(6,Double.parseDouble(fit[7]),1e-12);
        assertEquals(2,Double.parseDouble(fit[8]),1e-12);
        assertEquals(2*Double.parseDouble(fit[9]),Double.parseDouble(fit[11]),1e-12);
        assertEquals("2",fit[10]);
        for (int i : List.of(3,4)) assertEquals("1",lines.get(i).split("\t")[10]);
    }

    @Test void noInstrumentsRetainsExclusionReasons() throws IOException {
        tables(0,FIRST.replace("1e-6","1e-5").replace(".2","-").replace("\tC\t","\tT\t"),null);
        assertTrue(data("instruments.tsv").contains("EXPOSURE_P,PALINDROME,MISSING_SX"));
        assertTrue(data("unestimated.tsv").contains("NO_ELIGIBLE_INSTRUMENTS"));
        assertTrue(data("WARNINGS.md").contains("NO_RESULT"));
        assertEquals(1,data("estimates.tsv").lines().count());
    }

    @Test void distinguishAbsentFromFailed() throws IOException {
        tables(0,FIRST+FIRST.replace("\tA\trs1","\tZ\trs1")+SECOND.replace("-4","0"),null);
        assertTrue(data("associations.tsv").contains("UNAVAILABLE"));
        assertTrue(data("associations.tsv").contains("FDR_FAIL\tZERO"));
    }

    @Test void signalForNonsignificantReplication() throws IOException { tables(2,FIRST+SECOND.replace("-4","0"),SIGNAL); }
    @Test void duplicateSignal() throws IOException { tables(2,BOTH,SIGNAL+SIGNAL); }
    @Test void unknownGene() throws IOException { tables(2,BOTH,SIGNAL.replace("\tA\t","\tZ\t")); }
    @Test void badPosterior() throws IOException { tables(2,BOTH,SIGNAL.replace("0.7","1.01")); }
    @Test void ambiguousParent() throws IOException {
        tables(2,BOTH+FIRST.replace("\tF\t","\tG\t"),SIGNAL.replace("\tF\tone","\tB\tone"));
    }
    @Test void orphanReplication() throws IOException { tables(2,SECOND,null); }
    @Test void repeatedSnp() throws IOException { tables(2,BOTH+FIRST,null); }
    @Test void unaligned() throws IOException { tables(2,FIRST+SECOND.replace("T\tA\tT","T\tT\tA"),null); }
    @Test void malformedLateRow() throws IOException { tables(2,FIRST+SECOND.replace(".2","NaN"),null); }
    @Test void decimalUnderflow() throws IOException { tables(2,FIRST.replace("1e-6","1e-500"),null); }
    @Test void zeroError() throws IOException { tables(2,FIRST.replace(".2","0"),null); }
    @Test void unknownCell() throws IOException { tables(2,FIRST.replace("\tF\t","\tK\t"),null); }
    @Test void duplicateMap() throws IOException { check(2,FIRST,MAP+"F\tB\n",null,"tables"); }
    @Test void missingMap() throws IOException { check(3,FIRST,null,null,"tables"); }
    @Test void decimalProbabilitiesRemainExactAtThresholds() throws IOException {
        tables(0,BOTH.replace("1e-6","0.00000999999999999999999"),SIGNAL.replace("0.7","0.79999999999999999"));
        assertTrue(data("associations.tsv").contains("0.79999999999999999\tBELOW"));
    }
    @Test void paddedKey() throws IOException { tables(2,BOTH.replace("B\tA\trs1","B\tA \trs1"),null); }
    @Test void invalidRoundedProbability() throws IOException { tables(2,BOTH,SIGNAL.replace("0.7","1.00000000000000001")); }
    @Test void changedWorkbook() throws IOException { check(2,FIRST,null,null,"r053"); }
}
