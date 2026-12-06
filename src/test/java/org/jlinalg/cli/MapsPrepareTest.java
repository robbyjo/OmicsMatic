/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MapsPrepareTest {
    @TempDir Path temp;
    private MapsInputs.Preparation plan() throws IOException {
        Path peaks=Files.writeString(temp.resolve("peaks.bed"),"# peak intervals\nchr1\t1000\t5000\nchr1\t0\t2000\nchr1\t7001\t7900\n");
        StringBuilder f=new StringBuilder();
        for(int i=0;i<12;i++) f.append("chr1\t").append(i*1000).append('\t').append((i+1)*1000)
                .append('\t').append(i==4?0:100).append("\t0.5\t0.8\n");
        f.append("chr1\t7000\t8000\t0\t0.5\t0.8\nchr1\t7000\t8000\t400\t0.25\t0\n");
        Path features=Files.writeString(temp.resolve("features.tsv"),f.toString());
        var p=new MapsInputs.Preparation("d",1000,6000,1,"none",peaks,features,temp,temp,List.of("chr1"));
        Files.writeString(p.shortFile("chr1"),"chr1\t900\t1100\ta\nchr1\t1000\t1000\tb\nchr1\t7999\t8001\tc\n");
        return p;
    }
    private static String pair(int a,int b) {return "chr1\t"+(a*1000)+"\t"+(a*1000+10)+"\tchr1\t"+(b*1000)+"\t"+(b*1000+10)+"\n";}
    @Test void actualAnchorMembershipRangeUnfilteredQcAndDuplicateFeatureRows() throws Exception {
        var p=plan();
        Files.writeString(p.longFile("chr1"),pair(1,4)+pair(4,1)+pair(1,7)+pair(7,2)+pair(3,8)+pair(5,7)+pair(0,1)
                +pair(4,4)+pair(1,11)+pair(10,11)+"chr1\t10\t20\tchr2\t30\t40\n");
        MapsPrepare.write(p,temp);
        var qc=Files.readAllLines(temp.resolve(p.qcName()));
        assertEquals(List.of("AND_set\t4\tnumber of pairs in AND set at chromsome chr1",
                "XOR_set\t3\tnumber of pairs in XOR set at chromsome chr1","NOT_set\t3\tnumber of pairs in NOT set at chromsome chr1"),qc);
        var and=Files.readAllLines(temp.resolve(p.regName("chr1","and")));
        assertEquals(5,and.size());
        assertEquals(List.of("1","3","4","6"),and.subList(1,5).stream().map(s->s.split("\t")[0]).toList());
        var a=and.get(1).split("\t"); assertEquals("1000.0",a[1]);assertEquals("7000.0",a[2]);assertEquals("1",a[4]);assertEquals("1",a[5]);
        assertEquals(2.,Double.parseDouble(a[9]));assertEquals(0.,Double.parseDouble(a[13]));assertEquals(6.,Double.parseDouble(a[14]));
        assertEquals(Math.log(101.*101./1e6),Double.parseDouble(a[15]),1e-14);
        assertEquals(Math.log(.25),Double.parseDouble(a[16]),1e-14);assertEquals(Math.log(7./6),Double.parseDouble(a[18]),1e-14);
        assertEquals(0.,Double.parseDouble(a[19]));assertEquals("-inf",and.get(2).split("\t")[17]);
        var xor=Files.readAllLines(temp.resolve(p.regName("chr1","xor")));
        assertEquals(5,xor.size());
        assertEquals("1",xor.get(1).split("\t")[4]);assertEquals("0",xor.get(1).split("\t")[5]);
        assertEquals("0.0",xor.get(2).split("\t")[1]); // First 4-bin peak hack removes bin 0 even though the next peak overlaps it.
        assertEquals("1",xor.get(2).split("\t")[5]);
    }
    @Test void noCisContactsOmitsChromosomeAndEmptySourcesFail() throws Exception {
        var p=plan();
        Files.writeString(p.longFile("chr1"),"chr1\t10\t20\tchr2\t30\t40\n");
        assertTrue(MapsPrepare.write(p,temp).get("warnings").toString().contains("No intra-chromosomal"));
        assertFalse(Files.exists(temp.resolve(p.regName("chr1","and"))));
        assertEquals("",Files.readString(temp.resolve(p.qcName())));
        Files.writeString(p.shortFile("chr1"),"");
        assertThrows(IOException.class,()->MapsPrepare.write(p,temp));
    }
}
