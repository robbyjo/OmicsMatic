/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class SiriCliTest {
    @TempDir Path dir;
    private static final String HEADER="@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:5000\n";

    private static String exon(int start,int end,String strand) {
        return "chr1\ts\texon\t"+start+"\t"+end+"\t.\t"+strand+"\t.\tgene_id \"g\"; transcript_id \"tx\";\n";
    }

    private static String read(int pos,int flag,String cigar,int nh) {
        return "r\t"+flag+"\tchr1\t"+pos+"\t60\t"+cigar+"\t*\t0\t0\t"+"A".repeat(100)+"\t*\tNH:i:"+nh+"\n";
    }

    private Path run(String strand,String lib,String left,String right,int code,String... extra) throws Exception {
        Files.writeString(dir.resolve("test.gtf"),exon(1,100,strand)+exon(251,500,strand)+exon(901,1100,strand));
        Files.writeString(dir.resolve("a.sam"),HEADER+left);
        Files.writeString(dir.resolve("b.sam"),HEADER+right);
        Path manifest=dir.resolve("samples.tsv");
        Files.writeString(manifest,"sample\talignment\n001\ta.sam\n1\tb.sam\n");
        Path folder=dir.resolve("output");
        var args=new ArrayList<>(List.of("siri","--input",manifest.toString(),"--gtf",dir.resolve("test.gtf").toString(),
                "--lib",lib,"--read","S","--length","100","--anchor","8","--out",folder.toString()));
        for (int i=0;i<extra.length;i+=2) args.set(args.indexOf(extra[i])+1,extra[i+1]);
        var err=new ByteArrayOutputStream();
        int status=StudyStatsCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),new PrintStream(err));
        assertEquals(code,status,err.toString());
        assertFalse(Files.exists(folder.resolve("counts.bin")));
        assertFalse(Files.exists(folder.resolve("work")));
        if (code!=0) {
            assertFalse(Files.exists(folder.resolve("intron.PI.txt")));
            assertFalse(Files.exists(folder.resolve("count_intron.txt")));
            assertTrue(Files.readString(folder.resolve("WARNINGS.md")).contains(code==2?"FAIL2":"SKIP3"));
        }
        return folder;
    }

    @Test void samplesAndCountsAreNotPooled() throws Exception {
        String skip=read(51,0,"50M150N50M",1);
        String body=read(101,0,"100M",1);
        Path out=run("+","second",skip+read(93,0,"100M",1)+read(94,0,"100M",1)+body,body,0);
        var rows=Files.readAllLines(out.resolve("intron.PI.txt"));
        assertEquals(3,rows.size());
        assertEquals(rows,Files.readAllLines(out.resolve("intron.U.txt")));
        var first=rows.get(1).split("\t");
        assertArrayEquals(new String[]{"1,0","1,0","2,1","170","85","235"},Arrays.copyOfRange(first,8,14));
        assertEquals("NA",first[14].split(",")[1]);
        assertEquals(1/3d,Double.parseDouble(first[14].split(",")[0]),1e-15);
        assertEquals(1.0,Double.parseDouble(first[15].split(",")[1]));
        assertTrue(rows.get(2).endsWith("\tNA,NA\tNA,NA"));
        assertTrue(Files.readAllLines(out.resolve("samples.tsv")).get(1).startsWith("1\t001\t"));
    }

    @Test void reverseStrandSwapsBoundaryColumns() throws Exception {
        String read=read(51,16,"100M",1);
        Path out=run("-","second",read,read(51,0,"100M",1),0);
        assertTrue(Files.readAllLines(out.resolve("count_intron.txt")).get(0)
                .endsWith("\t0\t0\t1\t0\t0\t0\t0\t0\t0\t0\t0\t0"));
    }

    @Test void countEachInteriorBlockAtBothAdjacentJunctions() throws Exception {
        String middle=read(21,16,"30M40N30M200N40M",1);
        Path out=run("+","first",middle,read(1,16,"100M",1),0);
        assertEquals("2,0",Files.readAllLines(out.resolve("intron.PI.txt")).get(1).split("\t")[8]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("multi-junction"));
    }

    @Test void unstrandedFilterAndPartialJunction() throws Exception {
        String align=read(51,16,"50M200N50M",1)+read(51,0,"100M",2)+read(51,0,"1S99M",1);
        Path out=run("+","unstrand",align,read(51,0,"50M150N50M",1),0);
        assertTrue(Files.readAllLines(out.resolve("count_intron.txt")).get(0)
                .endsWith("\t0\t1\t0\t0\t0\t0\t0\t1\t0\t1\t1\t0"));
        String[] audit=Files.readAllLines(out.resolve("samples.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"3","1","1","0","1"},Arrays.copyOfRange(audit,3,8));
    }

    @Test void missingAlignmentIsSkipped() throws Exception {
        run("+","second",read(1,0,"100M",1),read(2,0,"100M",1),3,"--gtf",dir.resolve("missing.gtf").toString());
    }

    @ParameterizedTest
    @ValueSource(strings={"noNH","wrongFlags","noSupport","badEncoding","malformed"})
    void failedSecondSamplePublishesNoPartialTable(String mode) throws Exception {
        String read=read(51,0,"100M",1);
        String bad=switch (mode) {
            case "noNH" -> read.replace("\tNH:i:1","");
            case "wrongFlags" -> read(51,256,"100M",1);
            case "noSupport" -> read(51,16,"100M",2);
            case "badEncoding" -> read(51,16,"100=",1);
            default -> "garbled\n";
        };
        run("+","second",read,bad,2);
    }

    @Test void rejectImpossibleAnchor() throws Exception {
        run("+","second","","",2,"--anchor","51");
    }

    @Test void fractionRetainsMissingAndAvoidsIntegerDivision() {
        assertEquals("NA",SiriCli.fraction(0,0,120,85));
        assertEquals("0.0",SiriCli.fraction(0,1,120,85));
        assertEquals("1.0",SiriCli.fraction(1,0,120,85));
        assertEquals(0.5,Double.parseDouble(SiriCli.fraction(120,85,120,85)));
    }
}
