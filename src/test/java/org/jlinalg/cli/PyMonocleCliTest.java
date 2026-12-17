/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PyMonocleCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    int call(String... args) {
        var s=new PrintStream(output);
        return PyMonocleCli.run(args,s,s);
    }
    PyMonocleCli.Selection select(String rows,int n) throws IOException {
        Files.writeString(dir.resolve("trials.tsv"),"trial\trow_index\troot\tpearson_r\n"+rows);
        return PyMonocleCli.select(dir,3,n);
    }
    void check(String rows) throws IOException {
        Files.writeString(dir.resolve("pseudotime.tsv"),"cell\tpseudotime\tscored\n"+rows);
        PyMonocleCli.checkTimes(dir,2,1,new PyMonocleCli.Selection(1,1,"b",.5,1));
    }
    @Test void signedMaximum() throws Exception {
        var result=select("1\t1\tb\t-0.93\n2\t0\ta\t-0.2\n",2);
        assertEquals(2,result.trial());
        assertEquals("a",result.root());
        assertEquals(-.2,result.score());
    }
    @Test void firstMaximum() throws Exception {
        var result=select("1\t0\tc\t0\n2\t2\ta\t.3\n3\t1\tb\t.3\n",3);
        assertEquals(2,result.trial());
        assertEquals(2,result.ties());
    }
    @Test void rejectDuplicates() {
        assertThrows(IOException.class,()->select("1\t1\tb\t0\n2\t1\ta\t1\n",2));
        assertThrows(IOException.class,()->select("1\t1\tb\t0\n2\t0\tb\t1\n",2));
    }
    @Test void badOrder() {
        assertThrows(IOException.class,()->select("2\t1\ta\t0\n",1));
    }
    @Test void noLostTrial() {
        assertThrows(IOException.class,()->select("1\t1\ta\t0\n",2));
    }
    @Test void noNan() {
        assertThrows(IOException.class,()->select("1\t1\ta\tNaN\n",1));
    }
    @Test void noImpossiblePearson() {
        assertThrows(IOException.class,()->select("1\t1\ta\t1.02\n",1));
    }
    @Test void noImpossibleIndex() {
        assertThrows(IOException.class,()->select("1\t3\ta\t1\n",1));
    }
    @Test void retainedUnscoredCells() throws Exception {
        check("a\t1\tFalse\nb\t0\tTrue\n");
    }
    @Test void wrongWinnerId() {
        assertThrows(IOException.class,()->check("a\t1\tFalse\nc\t0\tTrue\n"));
    }
    @Test void negativeOrMissingTimes() {
        assertThrows(IOException.class,()->check("a\t-1\tFalse\nb\t0\tTrue\n"));
        assertThrows(IOException.class,()->check("a\tInfinity\tFalse\nb\t0\tTrue\n"));
    }
    @Test void incorrectScoringMask() {
        assertThrows(IOException.class,()->check("a\t1\tTrue\nb\t0\tTrue\n"));
    }
    @Test void help() {
        assertEquals(0,call("--help"));
        assertTrue(output.toString().contains("noncommercial"));
    }
    @Test void profileIsRequired() {
        assertEquals(2,call("search","--out",dir.resolve("bad").toString()));
    }
    @Test void missingData() {
        assertEquals(3,call("search","--profile","paper","--input",dir.resolve("absent").toString(),
                "--out",dir.resolve("missing").toString()));
    }
    @Test void keepExistingDirectory() throws IOException {
        Files.writeString(dir.resolve("keep"),"existing");
        assertEquals(2,call("search","--out",dir.toString()));
        assertEquals("existing",Files.readString(dir.resolve("keep")));
    }
}
