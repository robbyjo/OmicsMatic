/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ThorinCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    final Map<String,Integer> names=Map.of("child",0,"a",1,"b",2,"c",3);
    final String group="child G1=b;a G2=c";
    final String header="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    int call(String... args) {
        var out=new PrintStream(messages);
        return ThorinCli.run(args,out,out);
    }
    void write(String name,String data) throws IOException { Files.writeString(dir.resolve(name),data); }
    int run(String profile) {
        return call("map","--input",dir.resolve("f").toString(),"--unrelated",dir.resolve("u").toString(),
                "--map",dir.resolve("m").toString(),"--groups",dir.resolve("g").toString(),
                "--chromosome","20","--profile",profile,"--out",dir.resolve("result").toString());
    }
    void fixture() throws IOException {
        String front=header+"child\ta\tb\tc\n", back=header+"ref\n";
        for (int i=1;i<=7;i++) {
            String row="20\t"+i+"\trs"+i+"\tA\tC\t.\tPASS\t.\tGT:DP\t";
            front+=row+"0|1:2\t0|0:3\t0/0:5\t1|1:6\n";
            back+=row+"1|0:2\n";
        }
        write("f",front);
        write("u",back);
        write("g",group+"\n");
        write("m","bp rate cm\n1 0 1\n7 0 3\n");
    }
    @Test void help(){assertEquals(0,call("--help"));}
    @Test void badCommand(){assertEquals(2,call("fit"));}
    @Test void missing(){
        assertEquals(3,run("paper"));
        assertTrue(messages.toString().contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("result/segments.tsv")));
    }
    @Test void paper() throws Exception {
        fixture();
        assertEquals(0,run("paper"),messages.toString());
        assertEquals(43,Files.readAllLines(dir.resolve("result/probabilities.tsv")).size());
        assertTrue(Files.readString(dir.resolve("result/scaffold.vcf")).contains("GT\t0/1"));
        assertEquals(0,Files.size(dir.resolve("result/scaffolded_samples.txt")));
    }
    @Test void pipeline() throws Exception {
        fixture();
        assertEquals(0,run("pipeline"),messages.toString());
        assertTrue(Files.readString(dir.resolve("result/scaffold.vcf")).contains("GT\t0|1"));
        assertEquals(0,Files.size(dir.resolve("result/scaffolded_samples.txt")));
    }
    @Test void invalidProfile() throws Exception {fixture();assertEquals(2,run("default"));}
    @Test void ambiguous() throws Exception {
        fixture();write("f",Files.readString(dir.resolve("f")).replace("0|1","0/1"));
        assertEquals(2,run("paper"));assertTrue(messages.toString().contains("FAIL2"));
    }
    @Test void missingGt() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("1|0",".|0"));
        assertEquals(2,run("paper"));
    }
    @Test void conflictingAlleles() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("\tC\t","\tG\t"));
        assertEquals(2,run("paper"));assertFalse(Files.exists(dir.resolve("result/scaffold.vcf")));
    }
    @Test void sharedSubject() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("ref","child"));
        assertEquals(2,run("paper"));
    }
    @Test void duplicatedTarget() throws Exception {
        fixture();write("g",group+"\n"+group+"\n");
        assertEquals(2,run("paper"));
    }
    @Test void noSharedSites() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("\n20\t","\n21\t"));
        assertEquals(2,run("paper"));
    }
    @Test void omittedSites() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("20\t2\trs2","21\t2\trs2"));
        assertEquals(0,run("paper"));assertTrue(messages.toString().contains("shared sites"));
    }
    @Test void order() throws Exception {
        var f=ThorinCli.family(group,names,1);
        assertArrayEquals(new int[]{2,3,4,5,6,7,8,9},f.donor());
        assertArrayEquals(new int[]{0,0,0,0,1,1,2,2},f.label());
    }
    @Test void rejectGroups() {
        for (String bad:List.of("other G1=a","child G2=a G1=b","child G1=a G2=a","child G1=b;child",
                "child G1=a;","child G1=z","child G3=b","child G1=a G1=c","child"))
            assertThrows(IOException.class,()->ThorinCli.family(bad,names,1),bad);
    }
    @Test void minimumRate() {
        double[] t=ThorinCli.transitions(new double[]{0,0,1,1},15000,100);
        assertEquals(t[0],t[2]);assertEquals(-Math.expm1(-.00006),t[0],1e-15);
        assertEquals(-Math.expm1(-6),t[1],1e-15);
    }
    @Test void mapInterpolation() throws Exception {
        List<ThorinCli.Marker> sites=new ArrayList<>();
        for (int bp:new int[]{10,20,30,40,70}) sites.add(new ThorinCli.Marker(bp,".","A","G",new BitSet()));
        var warnings=new ArrayList<String>();
        write("m","bp r cm\n20 . 1\n40 . 2\n60 . 5\n");
        assertArrayEquals(new double[]{0,1,1.5,2,6},ThorinCli.distances(dir.resolve("m"),sites,warnings),1e-9);
        assertEquals(1,warnings.size());
    }
    @Test void rejectMap() throws Exception {
        fixture();write("m","bp r cm\n1 . 4\n7 . 1\n");assertEquals(2,run("paper"));
    }
    @Test void cutoff() {
        var three=new ThorinCli.Segment(0,1,'A',3,"U");
        assertFalse(ThorinCli.phase(three,true));assertTrue(ThorinCli.phase(three,false));
        assertFalse(ThorinCli.listTarget(three,true));assertTrue(ThorinCli.listTarget(three,false));
        assertTrue(ThorinCli.phase(new ThorinCli.Segment(0,1,'B',3.0001,"U"),true));
        assertFalse(ThorinCli.phase(new ThorinCli.Segment(0,2,'D',10,"G2"),false));
    }
    @Test void singleG2Reverses() throws Exception {
        var f=ThorinCli.family("child G2=b",names,1);
        var s=ThorinCli.segments(f,new double[]{0,1,3,5},new float[]{1,0,0,1,0,1,1,0},
                new float[]{0,1,1,0,0,1,1,0});
        assertEquals(List.of('B','A','C','D'),s.stream().map(ThorinCli.Segment::state).toList());
        assertEquals(2,s.get(1).cm());assertEquals("G2",s.get(3).upd());
    }
    @Test void unchangedPositionsRejected() throws Exception {
        fixture();write("u",Files.readString(dir.resolve("u")).replace("20\t2\t","20\t1\t"));
        assertEquals(2,run("paper"));
    }
}
