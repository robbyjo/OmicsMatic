/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FreeBayesObservationsTest {
    @TempDir Path p;
    private static final String BASES="ACGT".repeat(50);
    private void make(String variants,String... reads) throws Exception {
        Files.writeString(p.resolve("r.fa"),">h\n"+BASES+"\n");
        Files.writeString(p.resolve("r.fa.fai"),"h\t200\t3\t200\t201\n");
        Files.writeString(p.resolve("k.vcf"),"##fileformat=VCFv4.2\n##contig=<ID=h,length=200>\n"+
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"+variants);
        StringBuilder align=new StringBuilder("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:h\tLN:200\n@RG\tID:g\tSM:A\n");
        for(int i=0;i<reads.length;i++) align.append("r").append(i).append('\t').append(reads[i]).append("\tRG:Z:g\n");
        Files.writeString(p.resolve("a.sam"),align);
    }

    private static String row(int pos,String ref,String alt) {
        return "h\t"+pos+"\t.\t"+ref+"\t"+alt+"\t.\tPASS\t.\n";
    }
    private static String read(int flag,int start,String cigar,String seq) {
        return flag+"\th\t"+start+"\t60\t"+cigar+"\t*\t0\t0\t"+seq+"\t"+"I".repeat(seq.length());
    }
    private int run(String dest,String... more) {
        var args=new ArrayList<>(List.of("observations","--reference",p.resolve("r.fa").toString(),"--bam",p.resolve("a.sam").toString(),
            "--variants",p.resolve("k.vcf").toString(),"--out",p.resolve(dest).toString()));
        args.addAll(List.of(more));
        try(var log=new PrintStream(new ByteArrayOutputStream())) {return FreeBayesCli.run(args.toArray(String[]::new),log,log);}
    }
    @Test void countsAltIdentityStrandAndIndelAnchorWithoutInferringGenotypes() throws Exception {
        String sequence=BASES.substring(4,14);
        String alt=sequence.substring(0,4)+"G"+sequence.substring(5);
        String insert=sequence.substring(0,5)+"T"+sequence.substring(5);
        make(row(9,"A","C,G")+row(30,"C","G"),read(0,5,"10M",sequence),read(16,5,"10M",alt),
            read(512,5,"10M",alt),read(2048,5,"10M",alt),read(256,5,"10M",alt),
            read(1024,5,"10M",alt),read(0,5,"5M1I5M",insert));
        assertEquals(0,run("result"));
        var data=Files.readAllLines(p.resolve("result/observations.tsv"));
        var g=data.get(2).split("\t",-1);
        assertEquals("G",g[5]);assertEquals("A",g[6]);assertEquals("observed",g[7]);
        assertArrayEquals(new String[]{"1","3","1","0","2","1"},Arrays.copyOfRange(g,8,14));
        assertEquals("1",g[15]);
        assertEquals("no_full_observation",data.get(3).split("\t",-1)[7]);
        assertEquals("",data.get(3).split("\t",-1)[8]);
    }

    @Test void countsBothBoundedInsertionAndDeletionAlleles() throws Exception {
        String r=BASES.substring(0,35);
        // Base 9 is A. Insert C after it, or delete the following CG after base 21.
        make(row(9,"A","AC")+row(21,"ACG","A"),
            read(0,1,"35M",r),read(16,1,"9M1I26M",r.substring(0,9)+"C"+r.substring(9)),
            read(0,1,"21M2D12M",r.substring(0,21)+r.substring(23)),read(0,9,"1M","A"));
        assertEquals(0,run("indels"));
        var data=Files.readAllLines(p.resolve("indels/observations.tsv"));
        for(int i=1;i<=2;i++) {
            var fields=data.get(i).split("\t",-1);
            assertEquals("observed",fields[7]);assertEquals("2",fields[8]);assertEquals("1",fields[9]);
        }
        assertEquals("1",data.get(1).split("\t",-1)[15]);
    }

    @Test void routesMnpOverlapsAndAmbiguousAlignmentToOriginal() throws Exception {
        make(row(3,"GT","AC")+row(9,"A","AC")+row(10,"C","A")+row(21,"A","C"),
             read(0,15,"7M1I8M",BASES.substring(14,21)+"A"+BASES.substring(21,29)));
        assertEquals(0,run("ambiguous"));
        var lines=Files.readAllLines(p.resolve("ambiguous/observations.tsv"));
        for(var l:lines.subList(1,lines.size())) {
            var x=l.split("\t",-1);assertEquals("requires_original",x[7]);assertEquals("",x[8]);
        }
        assertTrue(Files.readString(p.resolve("ambiguous/WARNINGS.md")).contains("original"));
    }

    @Test void referenceErrorsFailAndMissingIndexSkipsWithoutNumericProducts() throws Exception {
        make(row(9,"G","T"),read(0,1,"10M",BASES.substring(0,10)));
        assertEquals(2,run("bad"));
        assertTrue(Files.readString(p.resolve("bad/WARNINGS.md")).contains("REF differs"));
        assertFalse(Files.exists(p.resolve("bad/observations.tsv")));
        Files.delete(p.resolve("r.fa.fai"));
        assertEquals(3,run("skip"));
        assertFalse(Files.exists(p.resolve("skip/observations.tsv")));
    }
}
