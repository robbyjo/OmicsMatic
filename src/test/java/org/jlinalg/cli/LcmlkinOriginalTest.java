/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LcmlkinOriginalTest {
    @TempDir Path dir;
    private Path vcf(String format,String a,String b) throws IOException {
        Path p=dir.resolve("family.vcf");
        Files.writeString(p,"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tA\n1\t1\trs1\tA\tG\t.\t.\t.\t"+format+"\t"+a+"\t"+b+"\n");return p;
    }
    @Test void namespaceListsProviders() {
        var buf=new ByteArrayOutputStream();
        try(var ps=new PrintStream(buf)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"lcmlkin","--help","--no-config","--no-log"},ps,ps));
            for(String op:List.of("estimate-original","call-original","lcmlkin estimate "))assertTrue(buf.toString().contains(op),op);
            assertEquals(2,LcmlkinOriginal.run(new String[]{"invented"},ps,ps));
        }
    }
    @Test void declaredScalesAndMissingness() throws Exception {
        var panel=LcmlkinVcf.inspect(vcf("GT:GL","0/1:1,.5,0","./.:-9,-9,-9"),"raw");
        assertEquals(List.of("Z","A"),panel.samples());assertEquals(1,panel.rows());assertEquals(1,panel.polymorphic());
        assertEquals(1,LcmlkinVcf.inspect(vcf("GT:PL","0|0:1,0,30","1/1:30,10,0"),"phred").polymorphic());
        assertEquals(1,LcmlkinVcf.inspect(vcf("GT:GL","0/0:-10,0,-3","0/1:0,-4,-20"),"log").polymorphic());
    }
    @Test void rejectsMalformedRowsAndTargets() throws Exception {
        for(String[] v:new String[][]{{"GT","0/1","0/1"},{"GT:GL","1:1,0,0","0/1:0,1,0"},
                {"GT:GL","0/0:1,0","0/1:0,1,0"},{"GT:GL","0/0:-5,0,1","0/1:0,1,0"},
                {"GT:GL","./.:.","./.:."},{"GT:GL","0/.:1,0,0","0/0:0,1,0"}})
            assertThrows(IOException.class,()->LcmlkinVcf.inspect(vcf(v[0],v[1],v[2]),"raw"));
        Path f=dir.resolve("sites");Files.writeString(f,"1\t0\tA\tG\n");assertThrows(IOException.class,()->LcmlkinVcf.targets(f));
        Files.writeString(f,"1\t1\tA\tG\n");assertEquals(1,LcmlkinVcf.targets(f));
    }
    @Test void validatesRoundedPairsAndZeroSupport() throws Exception {
        var panel=new LcmlkinVcf.Panel(List.of("C","A","B"),6,5);Path q=dir.resolve("out.tsv");
        String h=LcmlkinOriginal.HEADER+"\n";
        String d="A\tB\t0.998\t0.001\t0.001\t0.002\t4\nC\tA\t0.333\t0.333\t0.333\t0.500\t0\nC\tB\t0.100\t0.500\t0.400\t0.650\t5\n";
        Files.writeString(q,h+d);assertEquals(1,LcmlkinOriginal.checkTable(q,panel));
        Files.writeString(q,h);assertThrows(IOException.class,()->LcmlkinOriginal.checkTable(q,panel));
        Files.writeString(q,h+d.replace("C\tB","B\tC"));assertThrows(IOException.class,()->LcmlkinOriginal.checkTable(q,panel));
        Files.writeString(q,h+d.replace("C\tB","C\tA"));assertThrows(IOException.class,()->LcmlkinOriginal.checkTable(q,panel));
        Files.writeString(q,h+d.replace("0.650","0.990"));assertThrows(IOException.class,()->LcmlkinOriginal.checkTable(q,panel));
    }
    @Test void helperUsesFirstNamedReadGroupAndAcceptsUnnamedLaterGroups() throws Exception {
        var h=new htsjdk.samtools.SAMFileHeader();
        assertThrows(IOException.class,()->LcmlkinOriginal.sampleFromHeader(h));
        var one=new htsjdk.samtools.SAMReadGroupRecord("RG1");
        var two=new htsjdk.samtools.SAMReadGroupRecord("RG2");
        one.setSample("ancient-A");h.addReadGroup(one);h.addReadGroup(two);
        assertEquals("ancient-A",LcmlkinOriginal.sampleFromHeader(h));
        two.setSample("ancient-B");assertThrows(IOException.class,()->LcmlkinOriginal.sampleFromHeader(h));
        one.setSample(null);assertThrows(IOException.class,()->LcmlkinOriginal.sampleFromHeader(h));
    }
    @Test void missingRuntimeAndBadOptionsProduceReceipts() throws Exception {
        var f=vcf("GT:GL","0/1:1,0,1","0/0:1,0,0");var d=dir.resolve("missing");
        try(var ps=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,LcmlkinOriginal.run(new String[]{"estimate-original","--vcf",f.toString(),"--executable",dir.resolve("absent").toString(),"--out",d.toString()},ps,ps));
            assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("--executable"));assertFalse(Files.exists(d.resolve("relatedness.tsv")));
            assertEquals(2,LcmlkinOriginal.run(new String[]{"estimate-original","--vcf",f.toString(),"--genotype","bad","--out",dir.resolve("invalid").toString()},ps,ps));
            assertEquals(3,LcmlkinOriginal.run(new String[]{"call-original","--bams",dir.resolve("absent-list").toString(),"--sites",f.toString(),"--script",f.toString(),"--out",dir.resolve("inputs").toString()},ps,ps));
        }
    }
}
