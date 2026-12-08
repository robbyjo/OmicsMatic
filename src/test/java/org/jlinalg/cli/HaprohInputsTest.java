/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.io.IOException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class HaprohInputsTest {
    @TempDir Path dir;

    @Test void packedAndTextEigenstratSelectSameIndividualAcrossByteBoundary() throws Exception {
        String prefix=dir.resolve("target").toString();
        Files.writeString(Path.of(prefix+".ind"), "a U X\nb U X\nc U Y\nd U Y\ne U Y\n");
        Files.writeString(Path.of(prefix+".snp"), "s1 1 0 101 A G\ns2 2 0 201 C A\ns3 1 .1 102 G A\n");
        Path geno=Path.of(prefix+".geno");
        Files.writeString(geno,"00102\n99229\n10211\n");
        var plain=HaprohEigenstrat.read(prefix,"e","1");
        assertEquals(2,plain.get(101L).code()); assertEquals(1,plain.get(102L).code());
        byte[] packed=new byte[4*48];
        byte[] header="GENO       5       3 0000 0000".getBytes(StandardCharsets.US_ASCII);
        System.arraycopy(header,0,packed,0,header.length);
        packed[48+1]=(byte)0x80; packed[96+1]=(byte)0xc0; packed[144+1]=(byte)0x40;
        Files.write(geno,packed);
        assertEquals(plain,HaprohEigenstrat.read(prefix,"e","1"));
        Files.write(geno,Arrays.copyOf(packed,packed.length-1));
        assertThrows(IOException.class,()->HaprohEigenstrat.read(prefix,"e","1"));
    }

    @Test void malformedReferenceAndMapAreReported() throws Exception {
        Path panel=dir.resolve("panel.tsv");
        String header="pos\tmap\tref\talt\ttarget\thaplotypes\n";
        Files.writeString(panel,header+"1\t0\tA\tC\t1\t00N1\n");
        assertThrows(IOException.class,()->HaprohPanel.read(panel,HaprohInference.Mode.HAPLOID));
        Files.writeString(panel,header+"1\t.1\tA\tC\t1\t0011\n2\t.01\tA\tG\t0\t0101\n");
        assertThrows(IOException.class,()->HaprohPanel.read(panel,HaprohInference.Mode.HAPLOID));
    }
}
