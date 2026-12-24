/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class BcfExomeVcfTest {
    private static final String HEADER = "##fileformat=VCFv4.2\n";
    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String ONE = HEADER+COLUMNS+"S\n";
    private static final String PREFIX = "1\t10\trs1\tA\tG\t40\tPASS\t.\t";
    private static final String GOOD = PREFIX+"GT:AD:DP\t0/1:7,3:10";
    @TempDir Path dir;

    private BcfExomeVcf open(String file) throws IOException {
        return new BcfExomeVcf(Files.writeString(dir.resolve("a.vcf"),file),"GRCh38");
    }

    @ParameterizedTest
    @ValueSource(strings = {".gz", ".bgz", ".bgzf"})
    void compressedInputRetainsPhaseAndClearsMissingFields(String extension) throws IOException {
        String text = HEADER+"##reference=GRCh38\n"+COLUMNS+"B\tA\tC\n"
                + PREFIX+"GT:GQ:DP:AD:PL\t1|0:40:9:4,5:0,9,10\t0/1:.:20:17,3\t0/0:1:0:0,0\n"
                + "chr22\t20\t.\tAG\tA\t.\t.\t.\tGT:AD:DP\t./1:.,3:.\t.|.:.\t.\n"
                + "22\t5\tv1;rs2\tC\tCA\t.\tPASS\t.\tGT:AD:DP\t1/.:1,.:1\t./.:.,.:.\t1|1:0,4:4";
        Path source = dir.resolve("a.vcf"+extension);
        try (var out = new GZIPOutputStream(Files.newOutputStream(source))) {
            out.write(text.replace("\n","\r\n").getBytes(UTF_8));
        }
        try (var in = new BcfExomeVcf(source,"GRCh38")) {
            assertEquals(List.of("B","A","C"),in.samples);
            assertTrue(in.next());
            assertTrue(in.snp);
            assertEquals("rs1",in.id);
            assertArrayEquals(new String[]{"1|0","0/1","0/0"},in.gt);
            assertArrayEquals(new int[]{9,20,0},in.dp);
            assertArrayEquals(new int[]{4,17,0},in.refDepth);
            assertArrayEquals(new int[]{5,3,0},in.altDepth);
            assertTrue(in.next());
            assertFalse(in.snp);
            assertEquals("chr22",in.chrom);
            assertEquals(20,in.pos);
            assertEquals("AG",in.ref);
            assertEquals("A",in.alt);
            assertArrayEquals(new String[]{"./1",".|.","."},in.gt);
            assertArrayEquals(new int[]{-1,-1,-1},in.dp);
            assertArrayEquals(new int[]{-1,-1,-1},in.refDepth);
            assertArrayEquals(new int[]{3,-1,-1},in.altDepth);
            assertTrue(in.next());
            assertFalse(in.snp);
            assertEquals("v1;rs2",in.id);
            assertArrayEquals(new String[]{"1/.","./.","1|1"},in.gt);
            assertArrayEquals(new int[]{1,-1,4},in.dp);
            assertArrayEquals(new int[]{1,-1,0},in.refDepth);
            assertArrayEquals(new int[]{-1,-1,4},in.altDepth);
            assertFalse(in.next());
        }
    }

    @Test void streamsLongRowsAndAcceptsMaximumIntegerDepth() throws IOException {
        String before = ONE+PREFIX+"GT:DP:AD:PL\t0/1:2147483647:0,2147483647:";
        String tail = "0,".repeat((65534-before.length())/2);
        String first = before+tail+"0".repeat(65535-before.length()-tail.length());
        // Put CR and LF on opposite sides of the reader's buffer.
        try (var in = open(first+"\r\n"+GOOD+"\n")) {
            assertTrue(in.next());
            assertEquals(Integer.MAX_VALUE,in.dp[0]);
            assertEquals(Integer.MAX_VALUE,in.altDepth[0]);
            assertTrue(in.next());
            assertEquals(10,in.dp[0]);
            assertFalse(in.next());
        }
    }

    private void reject(String text) {
        assertThrows(IOException.class, () -> {
            try (var in = open(text)) { while (in.next()) { /* validate the full stream */ } }
        }, text);
    }

    @Test void invalidHeadersAndBuilds() throws IOException {
        for (String sample : List.of("A\tA","A\t","A B",".","a"+(char)0+"b","A\rB")) reject(HEADER+COLUMNS+sample+"\n");
        for (String metadata : List.of("##reference=file:///ref/GRCh37.fa", "##assembly=hg19",
                "##contig=<ID=1,assembly=b37>", "##reference=hs37d5", "##fileformat=VCFv4.3"))
            reject(HEADER+metadata+"\n"+COLUMNS+"Z\n");
        reject(ONE.replace("VCFv4","VCFv3"));
        reject(HEADER);
        Path path = Files.writeString(dir.resolve("other.vcf"), HEADER+"##reference=hg38\n"+COLUMNS+"S\n");
        assertThrows(IOException.class, () -> new BcfExomeVcf(path,"GRCh37"));
        assertThrows(IOException.class, () -> new BcfExomeVcf(path,"unknown"));
    }

    @Test void requireBiallelicAutosomesAndValidColumns() throws IOException {
        for (String contig : List.of("X","MT","chrY","0","23","chr01","chr","chr2_random"))
            reject(ONE+contig+GOOD.substring(1));
        for (String pos : List.of("0","-1","+1","536870913","2147483648","."))
            reject(ONE+GOOD.replace("\t10\t","\t"+pos+"\t"));
        for (String alleles : List.of("A\tA","A\tG,T","A\t*","N\tA","A\tg","A\t<DEL>","AT\tTC","AC\tT"))
            reject(ONE+GOOD.replace("A\tG",alleles));
        reject(ONE+GOOD.replace("\t10\t","\t536870912\t").replace("A\tG","AG\tA"));
        for (String name : List.of("","a b","a;;b","a;a","a;.","a,b")) reject(ONE+GOOD.replace("rs1",name));
        reject(ONE+GOOD.replace("PASS","LowQual"));
        reject(ONE+GOOD.replace("\t40\t","\tNaN\t"));
        reject(ONE+GOOD+"\t.");
        reject(ONE+GOOD+"\r");
        reject(ONE+GOOD+"\r"+GOOD);
        reject(ONE+PREFIX+"GT:DP:AD");
        try (var in = open(ONE+GOOD.replace("\t10\t","\t536870912\t"))) {
            assertTrue(in.next());
            assertEquals(536870912,in.pos);
        }
    }

    @Test void malformedGenotypesAndDepthsFailClosed() {
        for (String gt : List.of("0","1","00","0|2","0/1/0","./","0\\1","1//",".|x","-1/0",""))
            reject(ONE+PREFIX+"GT:AD:DP\t"+gt+":7,3:10");
        for (String ad : List.of("1","1,","1,2,3",",1","-1,2","3,4.5","1,+1","2,2147483648","",".."))
            reject(ONE+PREFIX+"GT:AD:DP\t0/1:"+ad+":9");
        for (String dp : List.of("-1","+1","2147483648","1,1","0.7","1e9",""))
            reject(ONE+PREFIX+"GT:DP:AD\t0/1:"+dp+":1,0");
        for (String fmt : List.of("GT:AD","GT:DP","AD:GT:DP","GT:AD:DP:DP","GT::DP:AD","GT:AD:GT:DP"))
            reject(ONE+PREFIX+fmt+"\t.");
        reject(ONE+GOOD+":extra");
    }
}
