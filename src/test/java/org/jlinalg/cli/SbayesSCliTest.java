/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SbayesSCliTest {
    @TempDir Path tmp;
    private static final String PARAMETERS = " Parameter Mean SD\nPi .2 .1\nNnzSnp 20 1\nSigmaSq .01 .01\n"
            + "S -1 .05\nGenVar .4 .1\nResVar .6 .1\nhsq .4 .1\n";
    @Test void negativeSelectionParameter() throws Exception {
        Files.writeString(tmp.resolve("fit.parRes"),PARAMETERS);
        SbayesSCli.parameters(tmp);
        assertEquals("S\t-1.0\t0.05",Files.readAllLines(tmp.resolve("parameters.tsv")).get(4));
    }
    @Test void rejectsWrongModel() throws Exception {
        Files.writeString(tmp.resolve("fit.parRes"),PARAMETERS.replace("S -1","Pi1 1"));
        assertThrows(IOException.class,() -> SbayesSCli.parameters(tmp));
    }
    @Test void rejectsNonfinite() throws Exception {
        Files.writeString(tmp.resolve("fit.parRes"),PARAMETERS.replace("hsq .4","hsq NaN"));
        assertThrows(IOException.class,() -> SbayesSCli.parameters(tmp));
    }
    private void check(int code,int length) throws Exception {
        Path out = tmp.resolve("result");
        var log = new ByteArrayOutputStream();
        String[] args = {"fit","--gctb",tmp.resolve("gctb").toString(),"--ldm","a.ldm.full",
                "--summary","test.ma","--chain-length",""+length,"--out",out.toString()};
        assertEquals(code,SbayesSCli.run(args,System.out,new PrintStream(log)),log.toString());
        assertTrue(log.toString().contains(code==3?"SKIP3":"FAIL2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code==3?"Restore":"Check"));
        assertFalse(Files.exists(out.resolve("parameters.tsv")));
    }
    @Test void missingProvider() throws Exception { check(3,10000); }
    @Test void wrongProvider() throws Exception {
        Files.writeString(tmp.resolve("gctb"),"not GCTB");
        check(2,10000);
    }
    @Test void invalidBurnIn() throws Exception { check(2,2000); }
}
