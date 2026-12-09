/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class Germline2OriginalTest {
    @TempDir Path dir;
    @Test void missingRuntimeExplainsInstallation() throws Exception {
        Path input=Files.writeString(dir.resolve("input"),"placeholder\n");
        Path out=dir.resolve("results");
        assertEquals(3,Germline2Original.run(new String[]{"--haps",input.toString(),"--sample",input.toString(),
                "--map",input.toString(),"--g2",dir.resolve("no-g2").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("segments.tsv")));
    }
    @Test void invalidMafFailsBeforeExecution() throws Exception {
        Path out=dir.resolve("bad");
        assertEquals(2,Germline2Original.run(new String[]{"--maf","0.51","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--maf"));
    }
    @Test void binaryPreservesFamilyIdentifiersAndUnavailableFields() throws Exception {
        Path raw=Files.writeString(dir.resolve("raw"),"famA\ts1.0\t\tfamB\ts2.1\t\t100\t140\t1.23\n");
        Path out=dir.resolve("segments.tsv");
        assertEquals(1,Germline2Original.normalize(raw,out,true));
        assertEquals("s1.0\ts2.1\t100\t140\t1.23\tNA\tNA",Files.readAllLines(out).get(1));
        assertTrue(Files.readString(raw).startsWith("famA\t"));
    }
    @Test void validatesBinaryIndicesBeforeLaunchingUpstreamParser() throws Exception {
        Path markers=Files.writeString(dir.resolve("data.bmid"),"rs1\t10\t0\nrs2\t20\t1\n");
        Path samples=Files.writeString(dir.resolve("data.bsid"),"f\ts1\t\nf\ts2\t\n");
        Path pairs=dir.resolve("data.bmatch");
        var bytes=ByteBuffer.allocate(16).order(ByteOrder.nativeOrder());
        bytes.putInt(0).putInt(1).putInt(0).putInt(1);
        Files.write(pairs,bytes.array());
        assertEquals(1,Germline2Original.checkIndexes(pairs,markers,samples));
        bytes.putInt(12,2); Files.write(pairs,bytes.array());
        assertThrows(IOException.class,()->Germline2Original.checkIndexes(pairs,markers,samples));
        Files.write(pairs,new byte[15]);
        assertThrows(IOException.class,()->Germline2Original.checkIndexes(pairs,markers,samples));
    }
}
