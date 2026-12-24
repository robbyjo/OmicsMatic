/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.ChainLiftover;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class EmergeWeightsTest {
    @TempDir Path dir;

    @ParameterizedTest
    @ValueSource(strings={"1:7:A:G\tG\t-0.0215\t1\t7\tA\tG", "1:7:G:A\tG\t-0.0215\t1\t7\tG\tA"})
    void effectComesFromSecondFieldAndWeightIsUnchanged(String line) throws Exception {
        var s=EmergeWeights.parse(line,1,true);
        assertEquals("G",s.effect());
        assertEquals("A",s.other());
        assertEquals("-0.0215",s.weight());
    }

    @ParameterizedTest
    @ValueSource(strings={"1:7:A:G\tG\t-0.1\t1\t7\tA\tG", "1:7:A:G\tA\t1\t1\t8\tA\tG",
            "1:7:A:G\tA\t-1\t1\t7\tA\tT", "1:7:A:G\tA\tNaN\t1\t7\tA\tG",
            "1:7:A:G\tA\tInfinity\t1\t7\tA\tG", "1:7:A:G\tA\t1\t1\t7\tA", "1:7:A:A\tA\t1\t1\t7\tA\tA"})
    void rejectInconsistentOrUnverifiedFields(String row) {
        assertThrows(IOException.class,()->EmergeWeights.parse(row,1,false));
    }

    @Test void noGuessingWhenEffectIsAbsent() {
        assertThrows(IOException.class,()->EmergeWeights.parse("1:7:A:G\tC\t1\t1\t7\tA\tG",1,true));
    }

    private List<String> convert(boolean complement, boolean anchor) throws Exception {
        Path chain=dir.resolve("test.chain");
        Files.writeString(chain,"""
                chain 100 1 100 + 0 10 chr1 120 + 10 20 1
                10

                chain 100 1 100 + 20 30 chr1 120 - 10 20 2
                10

                chain 100 1 100 + 40 45 chr1 120 + 10 15 3
                5

                chain 100 1 100 + 50 55 chr1_gl_alt 100 + 10 15 4
                5

                """);
        var map=new ChainLiftover(chain,Map.of("1",100L),Map.of("chr1",120L,"chr1_gl_alt",100L));
        var table=dir.resolve("weights.txt");
        Files.writeString(table,"""
                id\tA1\tBETA\tCHR\tBP\tA1\tA2
                1:1:A:C\tA\t0.123\t1\t1\tA\tC
                1:2:A:C\tC\t-2\t1\t2\tA\tC
                1:3:A:AC\tAC\t0.5\t1\t3\tAC\tA
                1:4:C:T\tT\t1\t1\t4\tT\tC
                1:11:C:G\tG\t1\t1\t11\tG\tC
                1:21:G:T\tG\t-0.07\t1\t21\tG\tT
                1:22:A:AT\tA\t1\t1\t22\tA\tAT
                1:41:T:A\tT\t0.5\t1\t41\tT\tA
                1:51:A:C\tC\t0.3\t1\t51\tC\tA
                """);
        var warnings=new ArrayList<String>();
        try (var report=output(dir,"audit","header"); var totals=output(dir,"summary","header")) {
            EmergeWeights.convert("hypercholesterolemia",table,map,(c,pos)->'A',complement,anchor,dir,report,totals,warnings);
        }
        assertTrue(warnings.stream().anyMatch(s->s.contains("PGS000889")));
        var rows=Files.readAllLines(dir.resolve("audit"));
        assertEquals(10,rows.size());
        assertTrue(rows.get(1).endsWith("TARGET_COLLISION\tNA"));
        assertTrue(rows.get(8).endsWith("TARGET_COLLISION\tNA"));
        assertTrue(rows.get(4).endsWith("REFERENCE_MISMATCH\tNA"));
        assertTrue(rows.get(5).endsWith("UNMAPPED\tNA"));
        assertTrue(rows.get(7).endsWith("REVERSE_INDEL\tNA"));
        assertTrue(rows.get(9).endsWith("NONPRIMARY\tNA"));
        return Files.readAllLines(dir.resolve("hypercholesterolemia_weights.csv"));
    }

    @Test void reverseSubstitutionsAndForwardAnchors() throws Exception {
        var lines=convert(true,true);
        assertEquals(4,lines.size());
        assertEquals("1:2:A:C,-2,chr1,12,C,A",lines.get(1));
        assertEquals("1:3:A:AC,0.5,chr1,13,AC,A",lines.get(2));
        assertEquals("1:21:G:T,-0.07,chr1,110,C,A",lines.get(3));
    }

    @Test void explicitExclusions() throws Exception {
        assertEquals(2,convert(false,false).size());
        String report=Files.readString(dir.resolve("audit"));
        assertTrue(report.contains("INDEL_EXCLUDED"));
        assertTrue(report.contains("NEGATIVE_EXCLUDED"));
    }

    @Test void skipMissingAndRefuseUnverifiedModels() throws Exception {
        for (int code : List.of(3,2)) {
            if (code==2) Files.writeString(dir.resolve("asthma_PRS_weights.txt"),"modified data");
            var dest=dir.resolve("out"+code);
            var errors=new ByteArrayOutputStream();
            int result=PrsValidationCli.run(new String[]{"emerge","--input-dir",dir.toString(),"--out",dest.toString(),
                    "--chain","test","--target","test","--negative","exclude","--indels","exclude"},
                    new PrintStream(OutputStream.nullOutputStream()),new PrintStream(errors));
            assertEquals(code,result,errors.toString());
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(code==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(dest.resolve("asthma_weights.csv")));
            assertFalse(Files.exists(dest.resolve("mapping.tsv")));
        }
    }
}
