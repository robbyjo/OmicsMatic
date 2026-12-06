/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class InterveneCliTest {
    @TempDir Path dir;
    private String log;
    private int run(String... args) {
        String[] command = new String[args.length+1];
        command[0] = "intervene"; System.arraycopy(args,0,command,1,args.length);
        var trace = new ByteArrayOutputStream();
        try (var stream = new PrintStream(trace)) {
            int code=JLinAlgCli.run(command,stream,stream); log=trace.toString(StandardCharsets.UTF_8); return code;
        }
    }
    private String bed(String name, String content) throws Exception {
        Path file=dir.resolve(name); Files.writeString(file,content); return file.toString();
    }
    @Test void publishedFourSetFigureParametersAndSavedMasks() throws Exception {
        String a=bed("vrg.bed","chr1\t0\t100\twide\nchr1\t0\t100\twide\n");
        String b=bed("org.bed","chr1\t1\t3\tx\n");
        String c=bed("opc.bed","chr1\t10\t20\ty\n");
        String d=bed("mg.bed","chr1\t30\t40\tz\n");
        Path out=dir.resolve("venn");
        String[] args={"venn","-i",a,b,c,d,"--names=vRG,oRG,OPC,MG","-o",out.toString(),"--save-overlaps",
                "--figsize","12","5","--fontsize","7","--colors","#2166AC,#B2182B,#1B7837,#762A83"};
        assertEquals(0,run(args),log);
        assertEquals(16,Files.readAllLines(out.resolve("intersections.tsv")).size());
        assertEquals("1111\tvRG&oRG&OPC&MG\t2",Files.readAllLines(out.resolve("intersections.tsv")).get(15));
        assertEquals(Files.readString(Path.of(a)),Files.readString(out.resolve("sets/1111_vRG_oRG_OPC_MG.bed")));
        assertFalse(Files.exists(out.resolve("sets/1000_vRG.bed")));
        assertTrue(Files.readString(out.resolve("Intervene_venn.pdf"),StandardCharsets.ISO_8859_1).startsWith("%PDF-"));
        assertEquals(2,run(args),log);
    }
    @Test void upsetHandlesGzipEmptySetAllMasksAndThresholdZero() throws Exception {
        Path a=dir.resolve("x.bed.gz");
        try(var gzip=new GZIPOutputStream(Files.newOutputStream(a))) {gzip.write("#header\nchr1\t0\t3\n".getBytes(StandardCharsets.UTF_8));}
        String b=bed("empty.bed",""); Path out=dir.resolve("upset");
        assertEquals(0,run("upset","--input",a.toString(),b,"--names","A,B","--out",out.toString(),
                "--figtype","svg","--save-overlaps","--overlap-thresh","0","--order","degree","--showzero"),log);
        assertEquals(List.of("mask\tsets\tcount","01\tB\t0","10\tA\t1","11\tA&B\t0"),Files.readAllLines(out.resolve("intersections.tsv")));
        assertEquals(0,Files.size(out.resolve("sets/11_A_B.bed")));
        assertTrue(Files.readString(out.resolve("Intervene_upset_combinations.txt")).endsWith("B=0,A=1,A&B=0"));
        assertTrue(Files.readString(out.resolve("Intervene_upset.svg")).contains("<svg"));
    }
    @Test void scientificFilesAreWithheldOnMissingOrMalformedInput() throws Exception {
        String valid=bed("valid.bed","chr1\t2\t5\n");
        Path skipped=dir.resolve("skipped"), failed=dir.resolve("failed");
        assertEquals(3,run("venn","-i",valid,dir.resolve("missing.bed").toString(),"-o",skipped.toString()),log);
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("SKIP3"));
        String invalid=bed("invalid.bed","chr1\t5\t4\n");
        assertEquals(2,run("venn","-i",valid,invalid,"-o",failed.toString()),log);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(failed.resolve("intersections.tsv")));
        assertFalse(Files.exists(skipped.resolve("Intervene_venn.pdf")));
    }
    @Test void savedRowsNormalizeCoordinatesAndRetainOrderedDuplicateScores() throws Exception {
        String row = "chr1\t001\t010\tfeature\t0.50\t+\n";
        String input=bed("first.bed","track name=first\n" + row + row + "chr1\t10\t10\tboundary\t2.000\t.\n");
        String target=bed("target.bed","chr1\t9\t10\n");
        Path output=dir.resolve("lexical");
        assertEquals(0,run("venn","-i",input,target,"--save-overlaps","--figtype","svg","-o",output.toString()),log);
        assertEquals("chr1\t1\t10\tfeature\t0.50\t+\n".repeat(2)+"chr1\t10\t10\tboundary\t2.000\t.\n",
                Files.readString(output.resolve("sets/11_first_target.bed")));
        String spaces=bed("spaces.bed","chr1  9  10\n");
        assertEquals(2,run("venn","-i",spaces,target,"-o",dir.resolve("space-result").toString()),log);
    }
    @Test void completeAnalysisRejectsAnOriginPointInEitherInputOrder() throws Exception {
        String origin=bed("origin.bed","chr1\t0\t0\n"), neighboring=bed("neighbor.bed","chr1\t0\t1\n");
        for (int i=0;i<2;i++) {
            Path output=dir.resolve("origin-check-"+i);
            assertEquals(2,run("upset","-i",i==0?origin:neighboring,i==0?neighboring:origin,"-o",output.toString()),log);
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("zero-length BED record at coordinate zero"));
            assertFalse(Files.exists(output.resolve("intersections.tsv")));
        }
    }
    @Test void unsupportedOptionsAndAmbiguousFileLabelsAreReported() {
        assertEquals(2,run("venn","-i","a","b","--bedtools-options","split"),log);
        assertTrue(log.contains("Unsupported venn option"));
        assertEquals(2,run("upset","-i","a","b","--names=A,A"),log);
        assertEquals(2,run("upset","-i","a","b","--names=A,../B"),log);
        assertEquals(0,run("--version")); assertTrue(log.contains("0.6.5"));
    }
}
