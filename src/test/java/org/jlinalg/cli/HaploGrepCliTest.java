/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.jar.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HaploGrepCliTest {
    @TempDir Path tmp;

    @Test void acceptsLegacyConsoleEncodingAndStillRequiresSuccessfulCompletion() throws IOException {
        Path log=tmp.resolve("runtime.log");
        byte[] output=("Sebastian Sch\u00f6nherr\r\n[WARNING] First\r\nWARN second\r\nHaploGrep file written to results.tsv\r\n")
                .getBytes(StandardCharsets.ISO_8859_1);
        Files.write(log,output);
        assertEquals(2,HaploGrepCli.verifyRuntimeLog(log,0));
        assertArrayEquals(output,Files.readAllBytes(log));
        assertThrows(IOException.class,()->HaploGrepCli.verifyRuntimeLog(log,1));
        Files.write(log,"Sch\u00f6nherr\n".getBytes(StandardCharsets.ISO_8859_1));
        assertThrows(IOException.class,()->HaploGrepCli.verifyRuntimeLog(log,0));
    }

    @Test void selectsReleaseSpecificDefaultsAndDoesNotSubstituteKimura() throws Exception {
        var old=HaploGrepCli.settings(Map.of("release","2.1.25","format","fasta","fix-nomenclature","true"));
        var modern=HaploGrepCli.settings(Map.of("release","2.4.0","format","vcf","het-level","0.8","chip","true"));
        assertEquals("17",old.tree());
        assertEquals("17_FU1",modern.tree());
        assertEquals("kulczynski",modern.metric());
        var first=HaploGrepCli.arguments(old,Path.of("input"),Path.of("result"));
        assertEquals("--in",first.get(0));
        assertTrue(first.contains("--fixNomenclature"));
        var second=HaploGrepCli.arguments(modern,Path.of("i n"),Path.of("report"));
        assertEquals("classify",second.get(0));
        assertTrue(second.contains("i n"));
        assertTrue(second.contains("--hetLevel"));
        assertTrue(second.contains("--chip"));
        assertThrows(IOException.class,()->HaploGrepCli.settings(Map.of("release","2.4.0","format","hsd","metric","kimura")));
        assertThrows(IOException.class,()->HaploGrepCli.settings(Map.of("release","2.1.25","format","vcf","het-level",".9")));
        assertThrows(IOException.class,()->HaploGrepCli.settings(Map.of("release","2.4.0","format","hsd","skip-alignment-rules","true")));
    }

    @Test void verifiesReleaseSpecificTreeAndMatchingWeights() throws Exception {
        Path j=tmp.resolve("subset.jar");
        try(var out=new JarOutputStream(Files.newOutputStream(j))) {
            for(String name:List.of("phylotree17.xml","weights17.txt","phylotree17_rsrs.xml",
                    "phylotree/phylotree17.xml","weights/weights17.txt")) {
                out.putNextEntry(new JarEntry(name));out.write(1);out.closeEntry();
            }
        }
        HaploGrepCli.treeResources(j,HaploGrepCli.settings(Map.of("release","2.4.0","format","hsd","phylotree","17")));
        HaploGrepCli.treeResources(j,HaploGrepCli.settings(Map.of("release","2.1.25","format","hsd")));
        assertThrows(IOException.class,()->HaploGrepCli.treeResources(j,
                HaploGrepCli.settings(Map.of("release","2.4.0","format","hsd","phylotree","17","rsrs","true"))));
    }

    @Test void readsGzipFastaHeadersAndRejectsNormalizationCollisions() throws Exception {
        Path f=tmp.resolve("object");
        try(var out=new GZIPOutputStream(Files.newOutputStream(f))) {
            out.write(">A|B full description\nACGTN\n>C description\nACGTT\n".getBytes(StandardCharsets.UTF_8));
        }
        var samples=HaploGrepFiles.stage(f,tmp.resolve("input.fasta"),"fasta",null);
        assertTrue(samples.gzip());
        assertEquals(Set.of("A_B","C"),samples.samples());
        Files.writeString(f,">A_B extra\nACG\n>A|B other\nACG\n");
        assertThrows(IOException.class,()->HaploGrepFiles.stage(f,tmp.resolve("another.fa"),"fasta",null));
        Files.writeString(f,">empty\n>other\nACGT\n");
        assertThrows(IOException.class,()->HaploGrepFiles.stage(f,tmp.resolve("empty.fa"),"fasta",null));
    }

    @Test void validatesVcfSampleAndMitochondrialContig() throws Exception {
        Path f=tmp.resolve("case.vcf");
        String header="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        String data="chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t0\t1\n";
        Files.writeString(f,header+data);
        var in=HaploGrepFiles.stage(f,tmp.resolve("m1.vcf"),"vcf",null);
        assertEquals(Set.of("A","B"),in.samples());
        assertEquals(1,in.records());
        Files.writeString(f,header+data.replace("chrM","chr1"));
        assertThrows(IOException.class,()->HaploGrepFiles.stage(f,tmp.resolve("bad.vcf"),"vcf",null));
        Files.writeString(f,header+data.replace("chrM","mito-consensus"));
        assertEquals(1,HaploGrepFiles.stage(f,tmp.resolve("m2.vcf"),"vcf","mito-consensus").records());
        Files.writeString(f,header);
        assertThrows(IOException.class,()->HaploGrepFiles.stage(f,tmp.resolve("none.vcf"),"vcf",null));
    }

    @Test void validatesCompleteOriginalRankSeries() throws Exception {
        var input=new HaploGrepFiles.Input(Set.of("human"),1,false);
        String header="\"SampleID\"\t\"Haplogroup\"\t\"Rank\"\t\"Quality\"\t\"Range\"\n";
        String first="\"human\"\t\"H100\"\t\"1\"\t\"0.8351\"\t\"1-16569\"\n";
        String second="\"human\"\t\"H\"\t\"2\"\t\"0.8054\"\t\"1-16569\"\n";
        Path report=tmp.resolve("results");
        Files.writeString(report,header+first+second);
        var checked=HaploGrepFiles.verify(report,input,3,false,false);
        assertEquals(2,checked.rows());
        assertEquals(1,checked.shortRankings());
        Files.writeString(report,header+first+second.replace("\"2\"","\"3\""));
        assertThrows(IOException.class,()->HaploGrepFiles.verify(report,input,3,false,false));
        Files.writeString(report,header+first.replace("0.8351","NaN"));
        assertEquals(1,HaploGrepFiles.verify(report,input,1,false,false).nonfiniteQualities());
        assertThrows(IOException.class,()->HaploGrepFiles.verify(report,new HaploGrepFiles.Input(Set.of("human","omitted"),2,false),1,false,false));
    }

    @Test void retainsPrinted216ScoreAndSingleHitSemantics() throws Exception {
        var s=HaploGrepCli.settings(Map.of("release","2.1.16","format","fasta","hits","1"));
        assertTrue(s.singleHit());
        assertEquals("17",s.tree());
        assertFalse(HaploGrepCli.arguments(s,Path.of("i"),Path.of("o")).contains("--hits"));
        assertThrows(IOException.class,()->HaploGrepCli.settings(Map.of("release","2.1.16","format","hsd","hits","2")));
        assertThrows(IOException.class,()->HaploGrepCli.settings(Map.of("release","2.1.16","format","fasta","fix-nomenclature","true")));
        var input=new HaploGrepFiles.Input(Set.of("H100"),1,false);
        Path report=tmp.resolve("single.tsv");
        String header="SampleID\tRange\tHaplogroup\tOverall_Rank\n";
        String row="H100\t1-16569;\tH100\t0.8351\n";
        Files.writeString(report,header+row);
        assertEquals(1,HaploGrepFiles.verify(report,input,1,false,true).samples());
        assertThrows(IOException.class,()->HaploGrepFiles.verify(report,input,1,false,false));
        Files.writeString(report,header+row+row);
        assertThrows(IOException.class,()->HaploGrepFiles.verify(report,input,1,false,true));
    }

    @Test void preservesHsdRangeAndInputIds() throws Exception {
        Path f=tmp.resolve("in.hsd");
        Files.writeString(f,"ID\tRange\tHaplogroup\tPolymorphisms\nname two\t1-500;600-800\t?\t263G\n");
        assertEquals(Set.of("name_two"),HaploGrepFiles.stage(f,tmp.resolve("one"),"hsd",null).samples());
        Files.writeString(f,"orange\t1-16569\t?\t263G\n");
        assertThrows(IOException.class,()->HaploGrepFiles.stage(f,tmp.resolve("two"),"hsd",null));
    }

    @Test void missingRuntimeIsSkippedAndExistingResultsAreProtected() throws Exception {
        Path f=tmp.resolve("input.hsd"),o=tmp.resolve("result");
        Files.writeString(f,"human\t1-16569\t?\t263G\n");
        String[] args={"classify-original","--input",f.toString(),"--release","2.4.0","--format","hsd",
                "--haplogrep-jar",tmp.resolve("absent.jar").toString(),"--out",o.toString()};
        try(var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,HaploGrepCli.run(args,quiet,quiet));
            assertFalse(Files.exists(o.resolve("classifications.tsv")));
            assertTrue(Files.readString(o.resolve("WARNINGS.md")).contains("SKIP3"));
            Files.writeString(o.resolve("keep"),"original");
            assertEquals(2,HaploGrepCli.run(args,quiet,quiet));
            assertEquals("original",Files.readString(o.resolve("keep")));
        }
    }
}
