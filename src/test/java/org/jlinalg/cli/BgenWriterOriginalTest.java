/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BgenWriterOriginalTest {
    @TempDir Path temp;
    private int run(String op,String... args) {
        try(var stream=new PrintStream(new ByteArrayOutputStream())){return BgenWriterOriginal.run(op,args,stream,stream);}
    }
    @Test void exposesBothWritersAndTheReader() {
        assertTrue(BgenWriterOriginal.HELP.contains("impairment-original"));
        assertTrue(BgenWriterOriginal.HELP.contains("read-original"));
        assertEquals(0,run("write-original","--help"));
    }
    @Test void missingPythonNamesRecoverableInstallation() throws Exception {
        Path src=Files.writeString(temp.resolve("input.bgen"),"input prerequisite"),out=temp.resolve("skip");
        assertEquals(3,run("read-original","--bgen",src.toString(),"--python",temp.resolve("missing").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("probabilities.tsv")));
    }
    @Test void rejectsUnqualifiedVersionsBeforeStartingPython() throws Exception {
        Path src=Files.writeString(temp.resolve("input"),"unused"),out=temp.resolve("fail");
        assertEquals(2,run("read-original","--bgen",src.toString(),"--require-version","0.0","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Supported upstream versions"));
        assertFalse(Files.exists(out.resolve("header.json")));
    }
    @Test void badBitDepthAndExistingOutputsAreProtected() throws Exception {
        Path src=Files.writeString(temp.resolve("placeholder"),"unused"),out=temp.resolve("fail");
        assertEquals(2,run("write-original","--samples",src.toString(),"--variants",src.toString(),
                "--probabilities",src.toString(),"--bits","33","--out",out.toString()));
        Files.writeString(out.resolve("marker"),"preserved");
        assertEquals(2,run("read-original","--bgen",src.toString(),"--out",out.toString()));
        assertEquals("preserved",Files.readString(out.resolve("marker")));
    }
    @Test void absentStudyDataProducesSkipWithMissingPath() throws Exception {
        Path out=temp.resolve("absent"),missing=temp.resolve("scores.tsv");
        assertEquals(3,run("impairment-original","--scores",missing.toString(),"--genes",temp.resolve("genes.tsv").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("scores.tsv"));
        assertFalse(Files.exists(out.resolve("data.bgen")));
    }
}
