/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LushCallsTest {
    private static final String HEADER = "##fileformat=VCFv4.2\n##contig=<ID=1A,length=120>\n"+
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tw01\n";
    private static final String BLOCK = "1A\t1\t.\tA\t<NON_REF>\t.\t.\tEND=50\tGT:PL\t0/0:0,25,40\n";
    private static final String ALT = "1A\t51\t.\tC\tA,<NON_REF>\t32\t.\tDP=16\tGT:PL\t0/1:25,0,48,66,50,75\n";
    private static final String VCF = "1A\t51\t.\tC\tA\t32\tPASS\tDP=16\tGT:PL\t0/1:25,0,48\n";

    private LushCalls.Info read(String v,boolean g) throws IOException {
        return LushCalls.scan(new BufferedReader(new StringReader(v)),g);
    }
    private void bad(String rows) { assertThrows(IOException.class,()->read(HEADER+rows,true)); }
    @Test void gvcf() throws Exception {
        var info = read(HEADER+BLOCK+ALT,true);
        assertEquals(2,info.rows());
        assertEquals("w01",info.sample());
        assertEquals(120,info.contigs().get("1A"));
    }
    @Test void calls() throws Exception {
        assertEquals(1,read(HEADER+VCF,false).rows());
        assertEquals(0,read(HEADER,false).rows());
        bad("");
    }
    @Test void wrongKind() {
        bad(VCF);
        assertThrows(IOException.class,()->read(HEADER+ALT,false));
    }
    @Test void sampleCount() {
        for (String v : new String[]{"","a\tb",".","a b"})
            assertThrows(IOException.class,()->read(HEADER.replace("w01",v)+BLOCK,true));
    }
    @Test void bounds() {
        bad(BLOCK.replace("50","121"));
        bad(BLOCK.replace("END=50","."));
        bad(ALT.replace("51","0"));
        bad(ALT.replace("1A","1B"));
    }
    @Test void overlap() {
        bad(BLOCK+BLOCK);
        bad(BLOCK.replace("50","51")+ALT);
        bad(ALT+BLOCK);
    }
    @Test void genotype() {
        bad(ALT.replace("0/1","2/2"));
        bad(ALT.replace("0/1","1"));
        bad(ALT.replace("0/1","0/0/1"));
    }
    @Test void likelihoods() {
        bad(ALT.replace(",75",""));
        bad(BLOCK.replace("25","-25"));
        bad(BLOCK.replace("PL","XX"));
    }
    @Test void fields() {
        bad(ALT.replace("32","NaN"));
        bad(ALT.replace("A,","C,"));
        bad(BLOCK.replace("GT:PL","PL:GT"));
        bad(BLOCK.replace("GT:PL","GT:GT:PL"));
    }
    @Test void notBgzf(@TempDir Path dir) throws IOException {
        Path file = Files.writeString(dir.resolve("invalid.gz"),HEADER+BLOCK);
        assertThrows(IOException.class,()->LushCalls.read(file,true));
    }
}
