/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class DuoNovoCliTest {
    @TempDir Path dir;
    String header="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tparent\n";
    String row(int pos,String kid,String parent) {
        return "chr1\t"+pos+"\t.\tA\tC\t.\tPASS\t.\tGT:DP:GQ:PS\t"+kid+":20:30:1\t"+parent+":20:30:2\n";
    }
    String block(String candidates) {
        return row(1,"0|1","0|1")+row(2,"0|1","0|1")+candidates+
                row(11000,"0/0","0|1")+row(12000,"0/0","0|1");
    }
    String left() {return row(3001,"1|0","0/0");}
    int run(String rows,String... opts) throws IOException {
        var args=new ArrayList<>(List.of("classify","--vcf",dir.resolve("in.vcf").toString(),"--proband","kid",
                "--out",dir.resolve("out").toString()));
        if (rows!=null) Files.writeString(dir.resolve("in.vcf"),header+rows);
        args.addAll(Arrays.asList(opts));
        return DuoNovoCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    List<String> results() throws IOException {return Files.readAllLines(dir.resolve("out/candidates.tsv"));}
    @Test void help() {assertEquals(0,DuoNovoCli.run(new String[]{"--help"},System.out,System.err));}
    @Test void missing() throws IOException {assertEquals(3,run(null));}
    @Test void defaultDistance() throws IOException {
        assertEquals(0,run(block(left())));
        assertTrue(results().get(1).contains("\tuncertain\tNA\t0\t2\t0\t2\t2\tNA"));
    }
    @Test void strictDistance() throws IOException {
        assertEquals(0,run(block(left()),"--non-ibd","2"));
        assertTrue(results().get(1).contains("\tuncertain\t"));
    }
    @Test void leftDeNovo() throws IOException {
        assertEquals(0,run(block(left()),"--non-ibd","1"));
        assertTrue(results().get(1).contains("\tleft\t1\tde_novo\tNA\t0\t2\t0\t2\t2\t1"));
    }
    @Test void rightInherited() throws IOException {
        assertEquals(0,run(block(row(3001,"0|1","0/0")),"--non-ibd","1"));
        assertTrue(results().get(1).contains("\tright\t1\ton_other_parent_haplotype\t"));
    }
    @Test void referenceCandidate() throws IOException {
        assertEquals(0,run(block(row(3001,"0|1","1/1")),"--non-ibd","1","--test","both"));
        assertTrue(results().get(1).contains("\tleft\t0\tde_novo\t"));
    }
    @Test void phasedHomozygote() throws IOException {
        assertEquals(0,run(block(row(3001,"0|1","1|1")),"--test","both"));
        assertEquals(1,results().size());
    }
    @Test void sameSideExclusion() throws IOException {
        assertEquals(0,run(block(left()+row(5001,"1|0","0/0")),"--non-ibd","1"));
        assertEquals(3,results().size());
        assertTrue(results().subList(1,3).stream().allMatch(x->x.contains("on_multi_denovo_haplotype") && x.endsWith("\t2")));
    }
    @Test void boundary() throws IOException {
        assertEquals(0,run(block(row(2000,"1|0","0/0")+row(2001,"1|0","0/0")),"--non-ibd","1"));
        assertTrue(results().get(1).contains("in_haplotype_block_boundary"));
        assertTrue(results().get(2).contains("\tde_novo\t"));
    }
    @Test void strictWidth() throws IOException {
        assertEquals(0,run(block(left()),"--width","12000"));
        assertTrue(results().get(1).contains("in_small_haplotype_block"));
    }
    @Test void noOverlap() throws IOException {
        assertEquals(0,run(block("")+row(13000,"1|0","0/0").replace(":30:1",":30:.").replace(":30:2",":30:.")));
        assertTrue(results().get(1).contains("no_haplotype_block_overlap"));
    }
    @Test void depthOnly() throws IOException {
        assertEquals(0,run(block(left().replace(":20:30:1",":19:30:1"))));
        assertTrue(results().get(1).contains("\tfailed_QC\tlow_depth\t"));
    }
    @Test void invalidCutoffs() throws IOException {assertEquals(2,run(left(),"--ibd","40"));}
    @Test void overlappingRecords() throws IOException {assertEquals(2,run(block(left()+left())));}
    @Test void repeatedPhaseSet() throws IOException {
        assertEquals(2,run(block(left().replace(":30:1",":30:3"))));
    }
    @Test void missingQuality() throws IOException {assertEquals(2,run(block(left().replace(":30:1",":.:1"))));}
    @Test void exactId() throws IOException {header=header.replace("kid","kid1");assertEquals(2,run(block(left())));}
    @Test void bedInterval() throws IOException {
        Path p=Files.writeString(dir.resolve("ex.bed"),"chr1\t3000\t3001\n");
        assertEquals(0,run(block(left()),"--non-ibd","1","--exclude",p.toString()));
        assertTrue(results().get(1).contains("classified_de_novo_in_problematic_region"));
    }
}
