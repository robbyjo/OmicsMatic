/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.Arrays;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AngsdOriginalTest {
    @TempDir Path temp;

    private Path counts(String name,byte[] bytes) throws IOException {
        Path file=temp.resolve(name);
        try(var out=new GZIPOutputStream(Files.newOutputStream(file))) {out.write(bytes);}
        return file;
    }

    @Test void validatesTheHistoricalTwentyByteRecords() throws Exception {
        var data=ByteBuffer.allocate(40).order(ByteOrder.LITTLE_ENDIAN);
        for(int value:new int[]{0,2,3,0,1,3100027,4,0,2,1}) data.putInt(value);
        assertEquals(2,AngsdOriginal.countRecords(counts("ok.gz",data.array())));
        assertThrows(IOException.class,()->AngsdOriginal.countRecords(counts("short.gz",Arrays.copyOf(data.array(),39))));
        data.putInt(20,0);
        assertThrows(IOException.class,()->AngsdOriginal.countRecords(counts("duplicate.gz",data.array())));
        data.putInt(20,1).putInt(32,-1);
        assertThrows(IOException.class,()->AngsdOriginal.countRecords(counts("negative.gz",data.array())));
        assertEquals(0,AngsdOriginal.countRecords(counts("empty.gz",new byte[0])));
    }

    @Test void missingRuntimeIsAnActionableSkip() throws Exception {
        Path out=temp.resolve("analysis");
        try(var msg=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,AngsdOriginal.run(new String[]{"--counts","input.gz","--hapmap","hapmap.gz",
                    "--runtime",temp.toString(),"--out",out.toString()},msg,msg));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_runtime.sh"));
        assertFalse(Files.exists(out.resolve("estimates.tsv")));
    }

    @Test void rejectsCountStageOptionsOnExistingCounts() throws Exception {
        Path out=temp.resolve("invalid");
        assertEquals(2,AngsdOriginal.run(new String[]{"--counts","input.gz","--min-baseq","30","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("BAM counting stage"));
    }
}
