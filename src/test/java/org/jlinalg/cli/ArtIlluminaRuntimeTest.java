/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class ArtIlluminaRuntimeTest {
    @TempDir Path tmp;
    private static final String LOG=ArtIlluminaRuntime.VERSION+
            "\n Paired-end sequencing simulation\nThe random seed for the run: 209951549\n";
    @Test void exactStudyCall() {
        var r=new ArtIlluminaSeeds.Run("HG00438",1,1,"0C839B3D",209951549);
        assertEquals(List.of("bin","-q","-ss","HS25","-m","500","-s","20","-l","150","-f","1","-na",
                "-rs","209951549","-i","hap1.fa","-o","h1_r01_"),ArtIlluminaRuntime.command(Path.of("bin"),r));
        assertEquals("h2_r15_",ArtIlluminaRuntime.prefix(new ArtIlluminaSeeds.Run("HG00438",2,15,"00000001",1)));
    }
    @Test void noRuntime() {
        assertThrows(ArtIlluminaRuntime.Unavailable.class,()->ArtIlluminaRuntime.check(null));
        assertThrows(ArtIlluminaRuntime.Unavailable.class,()->ArtIlluminaRuntime.check(tmp.toString()));
    }
    @Test void pairedAndSeedEvidence() throws Exception {
        Path f=Files.writeString(tmp.resolve("log"),LOG);
        ArtIlluminaRuntime.verifyLog(f,209951549);
        assertThrows(IOException.class,()->ArtIlluminaRuntime.verifyLog(f,1));
    }
    @ParameterizedTest @ValueSource(strings={"Paired-end","June 7","seed for the run","209951549"})
    void rejectIncompleteLog(String s) throws Exception {
        Path f=Files.writeString(tmp.resolve("log"),LOG.replace(s,"missing"));
        assertThrows(IOException.class,()->ArtIlluminaRuntime.verifyLog(f,209951549));
    }
    @Test void upstreamCanExitZeroOnOpenError() throws Exception {
        Path f=Files.writeString(tmp.resolve("log"),LOG+"Can not open output file: x\n");
        assertThrows(IOException.class,()->ArtIlluminaRuntime.verifyLog(f,209951549));
    }
    @Test void compressedHaplotypeIsStagedLosslessly() throws Exception {
        Path f=tmp.resolve("one"), t=tmp.resolve("two");
        byte[] b=(">HG00438#1#contig\n"+"A".repeat(12000)+"\n").getBytes(java.nio.charset.StandardCharsets.US_ASCII);
        try (var s=new GZIPOutputStream(Files.newOutputStream(f))) { s.write(b); }
        var w=new ArrayList<String>();
        assertEquals(12000,ArtIlluminaRuntime.stage(f,t,"HG00438",1,w));
        assertArrayEquals(b,Files.readAllBytes(t));
        assertTrue(w.isEmpty());
    }
    @ParameterizedTest @ValueSource(strings={">HG00438#2#ctg\nA\n",">NA00123#1#ctg\nA\n",">id\n",">id\nA\n>id\nG\n",">id\nX\n"})
    void rejectWrongAssembly(String sequence) throws Exception {
        Path f=Files.writeString(tmp.resolve("one"),sequence);
        assertThrows(IOException.class,()->ArtIlluminaRuntime.stage(f,tmp.resolve("two"),"HG00438",1,new ArrayList<>()));
    }
    @Test void avoidIdTruncation() throws Exception {
        Path f=Files.writeString(tmp.resolve("one"),">"+"g".repeat(251)+"\nA\n");
        assertThrows(IOException.class,()->ArtIlluminaRuntime.stage(f,tmp.resolve("two"),"HG00438",1,new ArrayList<>()));
    }
    @Test void shortUnlabeledContigNeedsReview() throws Exception {
        Path f=Files.writeString(tmp.resolve("one"),">ctg\nAAAA\n");
        var w=new ArrayList<String>();
        assertEquals(4,ArtIlluminaRuntime.stage(f,tmp.resolve("two"),"HG00438",1,w));
        assertEquals(2,w.size());
    }
}
