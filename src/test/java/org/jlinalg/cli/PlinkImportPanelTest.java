/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PlinkImportPanelTest {
    @TempDir Path dir;
    private static final String HEADER="""
            ##fileformat=VCFv4.2
            ##reference=GRCh38
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
            """;
    private int serial;

    private String row(String site) {
        return site.replace(' ','\t')+"\t.\tPASS\t.\tGT\t0/0\t1/1\n";
    }

    private Path run(int code,String one,String two,String... opts) throws IOException {
        Path dest=dir.resolve("o"+(++serial));
        Files.writeString(dir.resolve("one.vcf"),HEADER+one);
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(dir.resolve("two.vcf.gz")))) {
            gzip.write(two.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var list=Files.writeString(dir.resolve("input.txt"),"one.vcf\ntwo.vcf.gz\n");
        var args=new ArrayList<>(List.of("--task","make-bed","--engine","native","--vcfs",list.toString(),
                "--genome-build","GRCh38","--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        try (var out=new PrintStream(log)) {
            assertEquals(code,PlinkToolsCli.run(args.toArray(String[]::new),out,out),log::toString);
        }
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        assertEquals(code==0,Files.isRegularFile(dest.resolve("panel.bed")));
        try (var files=Files.list(dest)) {
            assertFalse(files.anyMatch(f->f.toString().endsWith(".tmp") || Files.isDirectory(f)));
        }
        return dest;
    }

    @Test void bothDuplicatePoliciesApplyToOriginalCandidateSetAcrossShards() throws IOException {
        String first=row("1 1 u A T")+row("1 2 v A C")+row("1 2 w A G");
        String last=HEADER+row("1 2 z T G")+row("2 1 v G T")+row("chr2 2 q C G").replace("0/0","1|0");
        Path out=run(0,first,last,"--duplicate-ids","exclude-all","--duplicate-positions","exclude-all");
        assertEquals(List.of("u","q"),Files.readAllLines(out.resolve("variants.txt")));
        assertArrayEquals(new byte[]{108,27,1,3,2},Files.readAllBytes(out.resolve("panel.bed")));
        assertEquals("fid\tiid\tinclude\tgroup\n0\tA\tyes\tunassigned\n0\tB\tyes\tunassigned\n",
                Files.readString(out.resolve("qc-samples.tsv")));
        assertEquals("fid\tiid\tfit\tfrequency_reference\n0\tA\tyes\tyes\n0\tB\tyes\tyes\n",
                Files.readString(out.resolve("pca-samples.tsv")));
        try (var in=FollowupSupport.textReader(out.resolve("sites.tsv.gz"))) {
            var audit=in.lines().toList();
            assertEquals(7,audit.size());
            assertTrue(audit.get(2).endsWith("excluded_duplicate\ttrue\ttrue\t."));
            assertTrue(audit.get(5).endsWith("excluded_duplicate\ttrue\tfalse\t."));
            assertTrue(audit.get(6).endsWith("0\t3\tretained\tfalse\tfalse\t2"));
        }
    }

    @Test void siteFiltersAreExplicitAndKeepAnAudit() throws IOException {
        String first=row("1 1 u T A")+row("1 2 v A C")+row("1 3 w C G")+row("1 4 x G A,C");
        String last=HEADER+row("2 1 d GA G")+row("2 2 q C T").replace("PASS",".")+row("X 1 xx A T");
        run(2,first,last);
        Path out=run(0,first,last,"--sites","nonpalindromic","--pass-only","true");
        assertEquals(List.of("v"),Files.readAllLines(out.resolve("variants.txt")));
        try (var in=FollowupSupport.textReader(out.resolve("sites.tsv.gz"))) {
            assertEquals(List.of("palindromic","retained","palindromic","multiallelic","not_snp","not_pass","nonautosomal"),
                    in.lines().skip(1).map(l->l.split("\t")[12]).toList());
        }
        out=run(0,first,last,"--sites","biallelic");
        assertEquals(List.of("u","v","w","d","q"),Files.readAllLines(out.resolve("variants.txt")));
        out=run(0,first,last,"--sites","snps");
        assertEquals(List.of("u","v","w","q"),Files.readAllLines(out.resolve("variants.txt")));
    }

    @Test void invalidShardsNeverPublishPartialPanels() throws IOException {
        String first=row("1 2 a A G");
        String second=row("1 3 b C T");
        for (String bad:List.of(HEADER.replace("A\tB","B\tA")+second,
                HEADER.replace("GRCh38","GRCh37")+second,
                HEADER+row("1 1 c G T"), HEADER+second.replace("1/1","2/1"), HEADER+second.replace("\t1/1",""),
                HEADER+second.replace("\tGT\t","\tDS\t"),HEADER+second.strip()+"\t0/1\n",
                HEADER+second.replace("C\tT","C\tC"),HEADER,HEADER+first))
            run(2,first,bad);
        run(2,first,HEADER+second,"--min-dp","3","--max-dp","2");
        run(2,first,HEADER+first,"--duplicate-ids","exclude-all");
        run(2,first,HEADER+second,"--sites","unknown");
        var keep=Files.writeString(dir.resolve("keep.txt"),"A\nC\n");
        run(2,first,HEADER+second,"--keep",keep.toString());
    }

    @Test void phaseDosagesAndThresholdLossAreReported() throws IOException {
        Path out=run(0,row("1 1 a A G"),HEADER+row("1 2 b A G").replace("GT\t0/0\t1/1",
                "GT:DP:DS\t0|0:8:1.8\t1/1:12:0.1"),"--min-dp","10");
        assertArrayEquals(new byte[]{108,27,1,3,1},Files.readAllBytes(out.resolve("panel.bed")));
        String warnings=Files.readString(out.resolve("WARNINGS.md"));
        for (String phrase:List.of("Ignored dosage","Discarded phase","quality-masked calls 1"))
            assertTrue(warnings.contains(phrase),warnings);
    }
}
