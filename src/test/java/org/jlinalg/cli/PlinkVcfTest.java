/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkVcfTest {
    @TempDir Path tmp;
    int trial;
    static final String FAM="F a 0 0 1 -9\nF b 0 0 2 -9\nG c 0 0 0 -9\nH d 0 0 1 -9\n";
    static final String BIM="1 u 0 10 G T\n1 v 0 20 A AG\n23 w 0 30 C T\n24 y 0 40 C A\n25 z 0 50 A C\n26 m 0 60 T G\n";
    static final String QC="rs_id chromosome position allele1_ref allele2_alt strand PC9 PC9 in_Phasing_Input\n"
            +"u 1 10 T G + 0 1 1\nv 1 20 A AG + 0 0 0\nw 23 30 C T + 1 1 1\n"
            +"y 24 40 A C + 0 0 0\nz 25 50 A C + 1 0 1\nm 26 60 G T + 0 1 0\n";
    @BeforeEach void init() throws IOException {
        Files.writeString(tmp.resolve("x.fam"),FAM);
        Files.writeString(tmp.resolve("x.bim"),BIM);
        Files.writeString(tmp.resolve("qc"),QC);
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,-28,0,-28,-44,0,-28});
    }

    Path run(int expected,String options) throws IOException {
        Path dir=tmp.resolve("out"+ ++trial);
        var args=new ArrayList<>(List.of("--task","vcf","--out",dir.toString()));
        for (String s:options.split(" ")) args.add(s.startsWith("$")?tmp.resolve(s.substring(1)).toString():s);
        var buf=new ByteArrayOutputStream();
        try (var out=new PrintStream(buf)) {
            assertEquals(expected,PlinkToolsCli.run(args.toArray(String[]::new),out,out),buf::toString);
        }
        if (expected!=0) {
            assertTrue(buf.toString().contains(expected==2?"FAIL2":"SKIP3"),buf::toString);
            if (Files.exists(dir)) try (var files=Files.list(dir)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".vcf") || p.endsWith("markers.tsv")));
            }
        }
        return dir;
    }

    static final String ARRAY="--bfile $x --genome-build GRCh37 --ukb-qc $qc --mode ";
    static final String INPUT="--bfile $x --genome-build GRCh38 --mode ";
    String read(Path dir,String name) throws IOException { return Files.readString(dir.resolve(name)); }

    @Test void resourceReferenceAndSeparatePaths() throws IOException {
        Path d=run(0,ARRAY.replace("--bfile $x","--bed $x.bed --fam $x.fam --bim $x.bim")+"r047");
        String v=read(d,"chr1.vcf");
        assertTrue(v.contains("FORMAT\ta\tb\tc\td\n"));
        assertTrue(v.contains("chr1\t10\tu\tT\tG\t.\t.\tPR\tGT\t1/1\t./.\t0/1\t0/0\n"));
        assertTrue(v.contains("chr1\t20\tv\tA\tAG\t.\t.\tPR\tGT\t0/0\t0/0\t0/0\t0/0\n"));
        assertTrue(read(d,"chrX.vcf").contains("GT\t0\t./.\t0/1\t1\n"));
        assertTrue(read(d,"chrY.vcf").contains("GT\t1\t.\t.\t0\n"));
        assertTrue(read(d,"chrM.vcf").contains("GT\t1/1\t./.\t0/1\t0/0\n"));
        assertTrue(read(d,"markers.tsv").contains("OMIT_XY"));
        assertFalse(Files.exists(d.resolve("chrXY.vcf")));
    }

    @Test void phasingSubset() throws IOException {
        Path d=run(0,ARRAY+"r036");
        String v=read(d,"1.vcf");
        assertTrue(v.contains("FORMAT\tF_a\tF_b\tG_c\tH_d\n"));
        assertTrue(v.contains("\tu\tT\tG\t"));
        assertFalse(v.contains("\tv\t"));
        assertTrue(v.contains("##contig=<ID=1,length=21>"));
        assertTrue(Files.isRegularFile(d.resolve("23.vcf")));
        assertFalse(Files.exists(d.resolve("24.vcf")));
        String log=read(d,"markers.tsv");
        for (String s:List.of("NOT_PHASING_INPUT","OUTSIDE_R036","OMIT_XY")) assertTrue(log.contains(s));
    }

    @Test void filteredXCallStillAffectsRecodingWidth() throws IOException {
        Files.writeString(tmp.resolve("x.bim"),"23 p 0 21 G C\n23 w 0 30 C T\n");
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,-26,-28});
        Files.writeString(tmp.resolve("qc"),QC+"p 23 21 C G + 1 0 0\n");
        Path dir=run(0,ARRAY+"r036");
        String x=read(dir,"23.vcf");
        assertTrue(x.contains("GT\t1/1\t./.\t0/1\t0/0\n"));
        assertFalse(x.contains("\tp\t"));
        assertTrue(read(dir,"WARNINGS.md").contains("excluded phasing markers"));
    }

    @Test void keepVersusFounderMajor() throws IOException {
        String major=read(run(0,INPUT+"major"),"genotypes.vcf");
        String keep=read(run(0,INPUT+"keep"),"genotypes.vcf");
        assertTrue(keep.contains("\tv\tAG\tA\t.\t.\tPR\tGT\t1/1"));
        assertTrue(major.contains("\tv\tA\tAG\t.\t.\tPR\tGT\t0/0"));
        Files.writeString(tmp.resolve("x.fam"),FAM.replace("F a 0","F a dad"));
        assertTrue(read(run(0,INPUT+"major"),"genotypes.vcf").contains("\tu\tT\tG\t"));
        Files.writeString(tmp.resolve("x.fam"),FAM.replace("H d 0","H d dad"));
        assertTrue(read(run(0,INPUT+"major"),"genotypes.vcf").contains("\tu\tG\tT\t"));
    }

    @Test void haploidExceptionsApplyToRecodeScope() throws IOException {
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,-28,0,-26,-44,0,-28});
        Path d=run(0,INPUT+"keep");
        assertTrue(read(d,"genotypes.vcf").contains("\ty\tA\tC\t.\t.\tPR\tGT\t1/1\t./.\t./.\t0/0"));
        assertTrue(read(d,"WARNINGS.md").contains("heterozygous male"));
        Path split=run(0,INPUT+"keep --layout split");
        assertTrue(read(split,"24.vcf").contains("GT\t1\t.\t.\t0\n"));
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,-28,0,-28,-48,0,-28});
        assertTrue(read(run(0,INPUT+"keep"),"WARNINGS.md").contains("1 Y calls"));
    }

    @ParameterizedTest @ValueSource(strings={"10 T G:11 T G","10 T G:10 A G","23 30:1 30",
            "G +:G -","w 23:u 23","PC9:strand","u 1:absent 1","G + 0 1 1:G + 0 1 NA"})
    void invalidResource(String replacement) throws IOException {
        var p=replacement.split(":");
        Files.writeString(tmp.resolve("qc"),QC.replace(p[0],p[1]));
        run(2,ARRAY+"r047");
    }

    @ParameterizedTest @ValueSource(strings={"keep --sample-id fid","keep --bed $x.bed","major --chr-style wrong",
            "major --layout unknown","keep --sample-id none","unknown","keep --ukb-qc $qc","r036 --ukb-qc $qc"})
    void rejectInvalidSettings(String mode) throws IOException { run(2,INPUT+mode); }

    @Test void noPartialExport() throws IOException {
        Files.writeString(tmp.resolve("x.bim"),BIM.replace("1 v","1 u"));
        run(2,INPUT+"keep");
        Files.writeString(tmp.resolve("x.bim"),BIM.replace("20 A","5 A"));
        run(2,INPUT+"keep");
        Files.writeString(tmp.resolve("x.bim"),BIM.replace("20 A","20 0"));
        run(2,INPUT+"keep");
        Files.writeString(tmp.resolve("x.bim"),BIM);
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,-28});
        run(2,INPUT+"major");
    }

    @Test void missingAndEmptySelectionSkip() throws IOException {
        run(3,ARRAY.replace("$qc","$absent")+"r047");
        Files.writeString(tmp.resolve("x.bim"),"25 z 0 50 A C\n");
        Files.write(tmp.resolve("x.bed"),new byte[]{108,27,1,0});
        run(3,ARRAY+"r036");
    }
}
