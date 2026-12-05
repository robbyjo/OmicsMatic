/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VarDictSiteQcTest {
    @TempDir Path dir;
    private static final String HEAD = "CHROM\tPOS\tID\tTYPE\tNM\tMSI\tFRACTION_N\tCLASS_COVERAGE\tDEPTH"
            + "\tSAMPLE\tPATIENT\tMUT_ID\tVAF\tREF_COUNTS\tVAR_COUNTS\n";

    private int run(Path input, String output, String... options) {
        var args = new ArrayList<>(List.of("vardict", "p036-site-qc", "--table", input.toString(),
                "--out", dir.resolve(output).toString()));
        args.addAll(Arrays.asList(options));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test
    void masksPropagateAcrossAllelesAndSamplesAfterEligibility() throws IOException {
        Path file = dir.resolve("rows.tsv");
        Files.writeString(file, HEAD
                + "chr1\t10\tA\tINDEL\t3\t6\t0.09\tOK\t20\tS1\tPt\tA_Pt\t0.001\t10001\t1\n"
                + "chr1\t10\tB\tSNV\t0\t1\t0.04\tOK\t5\tS1\tPt\tB_Pt\t0.001\t10001\t1\n"
                + "chr2\t10\tB\tSNV\t4\t1\t0.04\tOK\t5\tS1\tPt\tB_Pt\t0.001\t10001\t1\n"
                + "chr1\t20\tC\tINDEL\t7\t1\t0.09\tOK\t5\tS1\tPt\tC_Pt\t0.001\t10001\t1\n"
                + "chr1\t20\tD\tSNV\t0\t9\t0.04\tOK\t5\tS1\tPt\tD_Pt\t0.001\t10001\t1\n"
                + "chr1\t30\tC\tINDEL\t3\t1\t0.09\tOK\t5\tS1\tPt\tC_Pt\t0.001\t10001\t1\n"
                + "chr1\t31\tC\tINDEL\t99\t99\t0.10\tOK\t5\tS1\tPt\tC_Pt\t0.001\t10001\t1\n");
        assertEquals(0, run(file, "out"));
        var rows = Files.readAllLines(dir.resolve("out/results/rows.tsv"));
        assertEquals(8, rows.size());
        assertEquals("2\tchr1\t10\tB\ttrue\ttrue\t2.0\ttrue\tfalse\tfalse", rows.get(2));
        assertEquals("3\tchr2\t10\tB\ttrue\ttrue\t2.0\tfalse\tfalse\ttrue", rows.get(3));
        assertEquals("5\tchr1\t20\tD\ttrue\ttrue\t0.0\tfalse\ttrue\tfalse", rows.get(5));
        assertEquals("6\tchr1\t30\tC\ttrue\ttrue\t5.0\tfalse\ttrue\tfalse", rows.get(6));
        assertEquals("7\tchr1\t31\tC\tfalse\tfalse\t\tfalse\tfalse\tfalse", rows.get(7));
        assertEquals(4, Files.readAllLines(dir.resolve("out/results/sites.tsv")).size());
        assertEquals(2, run(file, "out"));
        assertEquals(rows, Files.readAllLines(dir.resolve("out/results/rows.tsv")));
    }

    @Test
    void equalityMissingnessAndDepthFollowOriginalRules() throws IOException {
        Path f = dir.resolve("counts.tsv.gz");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(f))) {
            zip.write((HEAD
                    + "1\t1\tA\tINDEL\t4\t5\t0.09\tOK\t0\tS1\tPt\tA_Pt\t0.001\t10001\t1\n"
                    + "1\t2\tNA\tINDEL\tNA\t5.00001\t0.09\tNA\t5\tS1\tPt\tNA_Pt\t0.001\t10001\t1\n"
                    + "1\t3\tC\tSNV\t5\t7\t0.05\tOK\t5\tS1\tPt\tC_Pt\t0.001\t10001\t1\n"
                    + "1\t4\tD\tINDEL\t8\t12\t0\tLOW\t12\tS1\tPt\tD_Pt\t0.001\t10001\t1\n"
                    + "1\t5\tE\tINDEL\t8\t12\t0\tOK\tNA\tS1\tPt\tE_Pt\t0.001\t10001\t1\n"
                    + "1\t6\tG\tINDEL\tNA\tNA\t0\tOK\t10\tS1\tPt\tG_Pt\t0.001\t10001\t1\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(0, run(f, "default"));
        var rows = Files.readAllLines(dir.resolve("default/results/rows.tsv"));
        assertEquals("1\t1\t1\tA\ttrue\ttrue\t4.0\tfalse\tfalse\ttrue", rows.get(1));
        assertEquals("2\t1\t2\tNA\ttrue\ttrue\t\ttrue\tfalse\tfalse", rows.get(2));
        assertEquals("6\t1\t6\tG\ttrue\ttrue\t\tfalse\tfalse\ttrue", rows.get(6));
        assertEquals(2, Files.readAllLines(dir.resolve("default/results/sites.tsv")).size());
        assertEquals(0, run(f, "custom", "--mean-nm", "3", "--high-msi", "99"));
        assertTrue(Files.readString(dir.resolve("custom/results/sites.tsv")).contains("1\t1\tfalse\ttrue"));
    }


    private static String cohortRow(int pos, String id, String sample, String patient, String mutation,
                                    String vaf, String ref, String alt, int nm, int msi) {
        return String.join("\t", "chr1", Integer.toString(pos), id, "INDEL", Integer.toString(nm),
                Integer.toString(msi), "0.01", "OK", "8000", sample, patient, mutation, vaf, ref, alt) + "\n";
    }

    @Test
    void lowCoverageOrMissingVafCannotCreateCoordinateMasks() throws IOException {
        Path input = dir.resolve("coverage.tsv");
        Files.writeString(input, HEAD
                + cohortRow(10, "A", "S1", "P", "A_P", ".001", "9999", "1", 7, 8)
                + cohortRow(10, "B", "S1", "P", "B_P", ".01", "10000", "1", 0, 0)
                + cohortRow(12, "C", "S1", "P", "C_P", "NA", "10000", "1", 8, 7)
                + cohortRow(13, "D", "S1", "P", "D_P", ".001", "NA", "1", 8, 7));
        assertEquals(0, run(input, "coverage"));
        var rows = Files.readAllLines(dir.resolve("coverage/results/rows.tsv"));
        assertEquals("1\tchr1\t10\tA\ttrue\tfalse\t\tfalse\tfalse\tfalse", rows.get(1));
        assertEquals("2\tchr1\t10\tB\ttrue\ttrue\t0.0\tfalse\tfalse\ttrue", rows.get(2));
        assertEquals(1, Files.readAllLines(dir.resolve("coverage/results/sites.tsv")).size());
        assertEquals(0, run(input, "coverage-lower", "--min-cov", "9999"));
        assertTrue(Files.readString(dir.resolve("coverage-lower/results/sites.tsv")).contains("chr1\t10\ttrue\ttrue"));
    }

    @Test
    void normalSampleGermlineScanningPrecedesExclusionAndContaminationPrecedesDepth() throws IOException {
        Path input = dir.resolve("somatic.tsv");
        String excluded = "CRUKP5732_2_BLOOD"; // Published study exclusion, used only as a software fixture.
        String rows = HEAD
                + cohortRow(1,"A",excluded,"p","het",".5","2","1",1,9)
                + cohortRow(2,"B","sample_M_1","p","het",".001","11000","0",1,9)
                + cohortRow(3,"C","s2","q","het",".001","11000","0",1,0)
                + cohortRow(4,"D",excluded,"p","at85",".85","3","1",1,9)
                + cohortRow(5,"E","s2","p","at85",".001","11000","0",1,0)
                + cohortRow(6,"F",excluded,"p","hom",".951","4","1",1,9)
                + cohortRow(7,"G","s2","p","hom",".001","11000","0",1,9)
                + cohortRow(8,"H","s2_DNA_TH_1","q","wide",".15001","3","1",1,9)
                + cohortRow(9,"I","s2","p","wide",".001","11000","0",1,9)
                + cohortRow(10,"J","s2_M_1","q","border",".15","3","1",1,9)
                + cohortRow(11,"K","s2","p","border",".001","11000","0",1,0);
        Files.writeString(input, rows);
        assertEquals(0, run(input,"somatic"));
        var output = Files.readAllLines(dir.resolve("somatic/results/rows.tsv"));
        var actual = output.stream().skip(1).map(line -> Boolean.parseBoolean(line.split("\t",-1)[5])).toList();
        assertEquals(List.of(false,false,true,false,true,false,false,false,false,false,true), actual);
        assertEquals(1,Files.readAllLines(dir.resolve("somatic/results/sites.tsv")).size());
    }

    @Test
    void initiallyIneligibleHighVafAndMissingIdentifiersFollowSourceMembership() throws IOException {
        Path input = dir.resolve("missing-ids.tsv");
        String low = cohortRow(1,"A","s","p","M",".9","11000","0",1,9).replace("\tOK\t","\tLOW\t");
        Files.writeString(input,HEAD + low
                + cohortRow(2,"B","s","p","M",".001","11000","0",1,0)
                + cohortRow(3,"C","x_M_y","p","NA",".4","8","0",1,9)
                + cohortRow(4,"D","s","p","","0.001","11000","0",1,9));
        assertEquals(0,run(input,"missing-ids"));
        var rows = Files.readAllLines(dir.resolve("missing-ids/results/rows.tsv"));
        assertTrue(rows.get(2).contains("B\ttrue\ttrue"));
        assertTrue(rows.get(4).contains("D\ttrue\tfalse"));
        Files.writeString(input,HEAD + cohortRow(1,"A","NA","p","M",".001","11000","0",1,0));
        assertEquals(2,run(input,"missing-sample"));
        assertFalse(Files.exists(dir.resolve("missing-sample/results")));
    }

    @Test
    void originalNineColumnExtractRequiresCompleteCohortInputs() throws IOException {
        Path input=dir.resolve("partial.tsv");
        Files.writeString(input,HEAD.substring(0,HEAD.indexOf("\tSAMPLE"))+"\n");
        assertEquals(2,run(input,"partial"));
        assertFalse(Files.exists(dir.resolve("partial/results")));
    }

    @Test
    void emptyTableAndRecoverableFailuresDoNotPublishPartialCalls() throws IOException {
        Path f = dir.resolve("input.tsv");
        assertEquals(3, run(f, "missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(f, HEAD);
        assertEquals(0, run(f, "empty"));
        assertEquals(1, Files.readAllLines(dir.resolve("empty/results/rows.tsv")).size());
        Files.writeString(f, HEAD + "1\t1\tA\tINDEL\twrong\t5\t.04\tOK\t10\tS1\tPt\tA_Pt\t0.001\t10001\t1\n");
        assertEquals(2, run(f, "bad"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("Invalid NM"));
        assertFalse(Files.exists(dir.resolve("bad/results")));
        Files.writeString(f, HEAD.replace("MSI", "NM"));
        assertEquals(2, run(f, "duplicate"));
        assertFalse(Files.exists(dir.resolve("duplicate/results")));
    }
}
