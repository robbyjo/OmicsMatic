/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DeepVariantGvcfTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private Path input(String name, String sample, String rows) throws Exception {
        Path file = dir.resolve(name+".g.vcf");
        Files.writeString(file, """
                ##fileformat=VCFv4.2
                ##contig=<ID=chr1,length=100>
                ##INFO=<ID=END,Number=1,Type=Integer,Description="Inclusive end">
                ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
                """+"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+sample+"\n"+rows);
        return file;
    }
    private static String record(int pos,String ref,String alt,String info,String gt) {
        return String.join("\t","chr1",Integer.toString(pos),".",ref,alt,".",".",info,"GT",gt)+"\n";
    }
    private int run(Path input, String region, String result, String... extra) {
        var opts = new ArrayList<>(List.of("audit-gvcf","--gvcf",input.toString(),"--region",region,"--out",dir.resolve(result).toString()));
        opts.addAll(List.of(extra));
        return DeepVariantCli.run(opts.toArray(String[]::new),new PrintStream(messages),new PrintStream(messages));
    }
    @Test void clippedCoverageRetainsFullBoundariesAndSeparatesGapsFromNoCalls() throws Exception {
        String shared = record(7,"GC","G,<*>",".","0|1")+record(10,"G","<*>","END=14","./.");
        Path a = input("a","HG",record(1,"A","<*>","END=6","0/0")+shared);
        Path b = input("b","HG",record(2,"A","<*>","END=6","0/0")+shared);
        assertEquals(0,run(a,"chr1:4-11","ok","--comparison",b.toString()),messages.toString());
        String coverage = Files.readString(dir.resolve("ok/coverage.tsv"));
        for (String row : List.of("gvcf\tREFERENCE_BLOCK\t3","gvcf\tVARIANT_RECORD\t2","gvcf\tGAP\t1","gvcf\tNO_CALL_BLOCK\t2"))
            assertTrue(coverage.contains(row), coverage);
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("1 base without a record"));
        String blocks = Files.readString(dir.resolve("ok/block-comparison.tsv"));
        assertTrue(blocks.contains("REFERENCE_BLOCK\t1\t1\t0"));
        assertTrue(blocks.contains("NO_CALL_BLOCK\t1\t1\t1"));
        assertTrue(Files.readString(dir.resolve("ok/records.tsv")).contains("VARIANT_RECORD\t0|1"));
    }
    @Test void overlappingVariantSpansAreCountedOnceAndFilteredRefCallsRemainExplicitRecords() throws Exception {
        Path a = input("a","HG",record(1,"GCT","G,<*>",".","1/1")+
                        record(2,"C","A,<*>",".","0/0")+record(4,"A","<NON_REF>",".","0"));
        assertEquals(0,run(a,"chr1:1-4","ok"),messages.toString());
        assertTrue(Files.readString(dir.resolve("ok/coverage.tsv")).contains("VARIANT_RECORD\t3"));
        assertFalse(Files.exists(dir.resolve("ok/WARNINGS.md")));
    }
    @Test void changingConfidenceAndMissingBlocksHaveSeparateDenominators() throws Exception {
        String common = record(1,"A","<*>","END=3","0/0");
        Path a = input("a","HG",common+record(4,"T","<*>","END=8","./."));
        Path b = input("b","HG",common+record(4,"T","<*>","END=6","0/0"));
        assertEquals(0,run(a,"chr1:1-8","ok","--comparison",b.toString()),messages.toString());
        String matrix = Files.readString(dir.resolve("ok/base-comparison.tsv"));
        assertTrue(matrix.contains("NO_CALL_BLOCK\tREFERENCE_BLOCK\t3"));
        assertTrue(matrix.contains("NO_CALL_BLOCK\tGAP\t2"));
        String blocks = Files.readString(dir.resolve("ok/block-comparison.tsv"));
        assertTrue(blocks.contains("REFERENCE_BLOCK\t1\t2\t1\t1\t0\t0\t0\t0"));
    }
    @Test void mismatchedReferenceChecksumsAreRejectedEvenWhenLengthsMatch() throws Exception {
        String row = record(1,"A","<*>","END=8","0/0");
        Path a = input("a","HG",row), b = input("b","HG",row);
        Files.writeString(a,Files.readString(a).replace("length=100","length=100,md5="+"a".repeat(32)));
        Files.writeString(b,Files.readString(b).replace("length=100","length=100,md5="+"b".repeat(32)));
        assertEquals(2,run(a,"chr1:1-8","md5","--comparison",b.toString()));
        assertTrue(Files.readString(dir.resolve("md5/WARNINGS.md")).contains("checksums differ"));
    }
    @Test void overlappingReferenceBlockFailsWithoutPartialTables() throws Exception {
        Path a = input("a","HG",record(1,"A","<*>","END=8","0/0")+record(6,"C","T,<*>",".","0/1"));
        assertEquals(2,run(a,"chr1:5-8","bad"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("overlaps"));
        assertFalse(Files.exists(dir.resolve("bad/records.tsv")));
    }
    @Test void refusesDifferentPeopleAndOrdinaryVcfAndReportsMissingPrerequisite() throws Exception {
        String row = record(1,"A","<*>","END=7","0/0");
        Path a = input("a","one",row), b = input("b","two",row);
        assertEquals(2,run(a,"chr1:1-7","people","--comparison",b.toString()));
        assertTrue(Files.readString(dir.resolve("people/WARNINGS.md")).contains("different samples"));
        assertEquals(2,run(input("c","one",record(1,"A","C",".","0/1")),"chr1:1-1","vcf"));
        assertEquals(3,run(dir.resolve("missing.g.vcf"),"chr1:1-7","missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Supply the gvcf file"));
    }
}
