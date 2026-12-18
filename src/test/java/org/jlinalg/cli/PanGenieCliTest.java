/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class PanGenieCliTest {
    @TempDir Path dir;
    final String header="##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX\n";
    String row(int pos,String gt) {
        return "chr1\t"+pos+"\t.\tA\tC,T\t.\tPASS\t.\tGT:PS\t"+gt+"\n";
    }
    PanGeniePanel.Panel prepare(String body) throws IOException {
        Path fa=Files.writeString(dir.resolve("ref"),">chr1\n"+"A".repeat(150)+"\n");
        Path v=Files.writeString(dir.resolve("input"),header+body);
        return PanGeniePanel.prepare(fa,v,dir.resolve("clean"),dir.resolve("flat"));
    }
    @Test void exactFlanks() throws IOException {
        var result=prepare(row(63,"1|2:1")+row(88,".|0:1"));
        assertEquals(2,result.records());
        Path v=dir.resolve("clean");
        assertTrue(Files.readString(v).contains("\tGT\t.|0\n"));
        assertEquals(result,PanGeniePanel.result(v,List.of("X")));
        assertThrows(IOException.class,()->PanGeniePanel.result(v,List.of("Y")));
        assertFalse(Files.exists(dir.resolve("flat")));
    }
    @ParameterizedTest @ValueSource(strings={"0/0:3","2|3:3","1|2|0:3","0|1:2","0|3","-1|0","0","1|2:3:3"})
    void rejectGt(String gt) {assertThrows(IOException.class,()->prepare(row(64,"0|0:3")+row(71,gt)));}
    @ParameterizedTest @ValueSource(ints={0,1,62,89,150})
    void outside(int pos) {assertThrows(IOException.class,()->prepare(row(pos,"0|1:3")));}
    @ParameterizedTest @ValueSource(strings={"<DEL>","C,A","C,C","*",".","t","N","C,"})
    void allele(String x) {assertThrows(IOException.class,()->prepare(row(64,"0|1:3").replace("C,T",x)));}
    @Test void overlap() {assertThrows(IOException.class,()->prepare(row(63,"0|1:1").repeat(2)));}
    @Test void badRef() {assertThrows(IOException.class,()->prepare(row(63,"0|1:1").replace("\tA\t","\tT\t")));}
    @Test void path() {assertThrows(IOException.class,()->prepare(row(63,"0|1:1").replace("chr1","../chr1")));}
    @Test void siteKeyCoversAlleleOrder() throws IOException {
        var a=prepare(row(63,"0|1:1"));
        Path v=Files.writeString(dir.resolve("vcf"),header+row(63,"0|1:1").replace("C,T","T,C"));
        assertNotEquals(a,PanGeniePanel.result(v,List.of("X")));
    }
    @Test void split() throws IOException {
        Path v=Files.writeString(dir.resolve("vcf"),header+row(63,"0|1:1").replace("C,T","C")+row(64,"0|2:1"));
        assertArrayEquals(new long[]{1,1},PanGenieWorkflow.classify(v,dir));
        assertTrue(Files.readString(dir.resolve("multiallelic.vcf")).endsWith(row(64,"0|2:1")));
        assertTrue(Files.readString(dir.resolve("bubble-map.tsv")).contains("2\tchr1\t64\t.\tmultiallelic\t1\t2"));
    }
    @Test void cmd() throws IOException {
        var opts=Map.of("sample","G","threads","19","count-threads","2","hash-size","3000000000");
        var cmd=PanGenieWorkflow.command(Path.of("PanGenie"),false,true,opts);
        assertEquals(List.of("PanGenie","-f","panel","-i","reads.fq","-s","G","-j","2","-t","19","-o","result","-e","3000000000"),cmd);
        assertEquals(List.of("PanGenie-index","-v","input.vcf","-r","ref.fa","-t","10","-o","panel"),
                PanGenieWorkflow.command(Path.of("PanGenie-index"),true,true,Map.of("threads","10")));
        assertFalse(PanGenieWorkflow.command(Path.of("PanGenie"),false,false,opts).contains("-f"));
    }
    @ParameterizedTest @ValueSource(strings={"",">a\nAC\n","@a\nAC\n+\nA\n","@a\nAC\nx\nAA\n","@a\nAGX\n+\nAAA\n"})
    void malformedReads(String s) throws IOException {
        Path f=Files.writeString(dir.resolve("reads"),s);
        assertThrows(IOException.class,()->PanGenieWorkflow.reads(f,new BufferedWriter(new StringWriter())));
    }
    @Test void pairOrder() throws IOException {
        String a="@a\nAC\n+\nII\n",b="@b\nGT\n+\nJJ\n";
        var t=new StringWriter();
        try (var w=new BufferedWriter(t)) {
            for (String x:List.of(a,b)) assertEquals(1,PanGenieWorkflow.reads(Files.writeString(dir.resolve("f"),x),w));
        }
        assertEquals(a+b,t.toString());
    }
    @ParameterizedTest @ValueSource(strings={"index","genotype","merge","summarize","compare"})
    void help(String cmd) {
        var sink=new ByteArrayOutputStream();
        assertEquals(0,PanGenieCli.run(new String[]{cmd,"--help"},new PrintStream(sink),System.err));
        assertTrue(sink.toString().contains("pangenie "+cmd));
        assertTrue(sink.toString().contains("SKIP3"));
    }
    @Test void wrongRelease() {assertThrows(IOException.class,()->PanGenieRun.archive("3.02"));}
}
