/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IbisNativeTest {
    @TempDir Path tmp;
    private int run(String... args) {
        return IbisNative.run(args,new PrintStream(OutputStream.nullOutputStream()),new PrintStream(OutputStream.nullOutputStream()));
    }
    @Test void absentAndMalformedBedLeaveActionableDiagnostics() throws Exception {
        Path prefix=tmp.resolve("data");
        assertEquals(3,run("detect","--bfile",prefix.toString(),"--out",tmp.resolve("absent").toString()));
        assertTrue(Files.readString(tmp.resolve("absent/WARNINGS.txt")).contains("SKIP3"));
        Files.writeString(tmp.resolve("data.fam"),"F A 0 0 1 -9\nF B 0 0 2 -9\n");
        Files.writeString(tmp.resolve("data.bim"),"22 rs1 10.0 100 A C\n");
        Files.write(tmp.resolve("data.bed"),new byte[]{0,0,0,0});
        assertEquals(2,run("detect","--bfile",prefix.toString(),"--out",tmp.resolve("invalid").toString()));
        assertTrue(Files.readString(tmp.resolve("invalid/WARNINGS.txt")).contains("SNP-major"));
        assertFalse(Files.exists(tmp.resolve("invalid/segments.tsv")));
    }
    @Test void chromosomeFilterAndSourceMapConversion() throws Exception {
        Path prefix=tmp.resolve("data");StringBuilder map=new StringBuilder();
        Files.writeString(tmp.resolve("data.fam"),"F A 0 0 1 -9\nF B 0 0 2 -9\n");
        for(int chr=1;chr<=2;chr++)for(int i=0;i<128;i++)
            map.append(chr+" snp"+i+" "+(i*.001)+" "+(100+i)+" C G\n");
        Files.writeString(tmp.resolve("data.bim"),map);
        byte[] bytes=new byte[259];bytes[0]=0x6c;bytes[1]=0x1b;bytes[2]=1;
        Files.write(tmp.resolve("data.bed"),bytes);
        assertEquals(0,run("detect","--bfile",prefix.toString(),"--chromosome","2","--min-markers","128","--out",tmp.resolve("out").toString()));
        var lines=Files.readAllLines(tmp.resolve("out/segments.tsv"));
        assertEquals(2,lines.size());assertTrue(lines.get(1).startsWith("A\tB\t2\t100\t227\tIBD1"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.txt")).contains("multiplied"));
        assertEquals(2,run("detect","--bfile",prefix.toString(),"--out",tmp.resolve("out").toString()));
        assertEquals(lines,Files.readAllLines(tmp.resolve("out/segments.tsv")));
    }
}
