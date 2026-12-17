/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SpotTrackerCliTest {
    @TempDir Path folder;
    final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    private int run(String... args) {
        var stream=new PrintStream(messages);
        return SpotTrackerCli.run(args,stream,stream);
    }
    private String out() {return folder.resolve("out").toString();}
    private Path table(String body) throws IOException {
        return Files.writeString(folder.resolve("track.tsv"),"frame\tx\ty\n"+body);
    }
    private int displacement(String body,String scale,String ref) throws IOException {
        return run("displacement","--input",table(body).toString(),"--pixel-um",scale,
                "--reference-frame",ref,"--out",out());
    }
    private int track(String plugin) throws IOException {
        return run("track","--input",table("1\t0\t1\n").toString(),
                "--plugin",folder.resolve(plugin).toString(),"--imagej","missing-ij.jar",
                "--seed","auto","--delta","4","--cost","1,0,0,0","--refine","no","--out",out());
    }
    private SpotTrackerCli.Settings config(String seed,String delta,String cost,String refine) throws IOException {
        return SpotTrackerCli.settings(Map.of("seed",seed,"delta",delta,"cost",cost,"refine",refine));
    }

    @Test void help() {assertEquals(0,run("--help"));assertTrue(messages.toString().contains("SKIP3"));}
    @Test void unknown() {assertEquals(2,run("force"));}
    @Test void missingMovie() {
        assertEquals(3,run("track","--input",folder.resolve("none.tif").toString(),"--out",out()));
        assertTrue(messages.toString().contains("SKIP3"));
    }
    @Test void missingPlugin() throws IOException {
        assertEquals(3,track("missing.jar"));
        assertTrue(Files.readString(Path.of(out(),"WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(Path.of(out(),"runtime")));
    }
    @Test void mismatch() throws IOException {
        assertEquals(2,track("track.tsv"));
        assertTrue(messages.toString().contains("checksum"));
        assertFalse(Files.exists(Path.of(out(),"track.tsv")));
    }
    @Test void scaleAndOrigin() throws IOException {
        assertEquals(0,displacement("1\t2.5\t4\n2\t5.5\t8\n3\t2.5\t12\n","0.25","2"));
        var lines=Files.readAllLines(Path.of(out(),"displacement.tsv"));
        assertEquals("1\t2.5\t4.0\t-0.75\t-1.0\t1.25\tNA\tum",lines.get(1));
        assertEquals("2\t5.5\t8.0\t0.0\t0.0\t0.0\t1.25\tum",lines.get(2));
        assertEquals("3\t2.5\t12.0\t-0.75\t1.0\t1.25\t1.25\tum",lines.get(3));
    }
    @Test void pixels() throws IOException {
        assertEquals(0,run("displacement","--input",table("1\t0\t0\n2\t6\t8\n").toString(),"--out",out()));
        assertTrue(Files.readString(Path.of(out(),"displacement.tsv")).contains("10.0\t10.0\tpixel"));
    }
    @Test void singleFrame() throws IOException {assertEquals(2,displacement("1\t1\t1\n","2","1"));}
    @Test void duplicate() throws IOException {assertEquals(2,displacement("1\t4\t1\n1\t2\t3\n","2","1"));}
    @Test void gap() throws IOException {assertEquals(2,displacement("1\t0\t0\n3\t0\t0\n","1","1"));}
    @Test void missingField() throws IOException {assertEquals(2,displacement("1\t1\n2\t1\t1\n","1","1"));}
    @Test void invalidOrigin() throws IOException {assertEquals(2,displacement("1\t1\t0\n2\t2\t0\n","1","3"));}
    @Test void negative() throws IOException {assertEquals(2,displacement("1\t-1\t0\n2\t2\t0\n","1","1"));}
    @Test void nan() throws IOException {assertEquals(2,displacement("1\tNaN\t0\n2\t2\t0\n","1","1"));}
    @Test void zeroScale() throws IOException {assertEquals(2,displacement("1\t1\t1\n2\t1\t1\n","0","1"));}
    @Test void overflow() throws IOException {
        assertEquals(2,displacement("1\t0\t0\n2\t9\t9\n","1e308","1"));
        assertTrue(messages.toString().contains("FAIL2"));
        assertFalse(Files.exists(Path.of(out(),"displacement.tsv")));
    }
    @Test void parseSettings() throws IOException {
        var s=config("4,0,0","5","1,0.05,0.1,0","yes");
        assertTrue(s.refine());assertEquals(5,s.delta());assertEquals(300,s.timeout());
        assertFalse(config("auto","1","1,0,0,0","no").refine());
    }
    @Test void seedValidation() {
        for (String bad:List.of("0,4,3","2,-1,1","1.5,1,1","1,5","1,7,1.5","1,0,2147483648"))
            assertThrows(IOException.class,()->config(bad,"1","1,0,0,0","yes"));
    }
    @Test void costValidation() {
        for (String bad:List.of("1,1,1","1,1,1,1,1","0,1,1,1","1,-1,1,1","1,NaN,0,0"))
            assertThrows(IOException.class,()->config("auto","1",bad,"yes"));
    }
    @Test void deltaAndRefinement() {
        assertThrows(IOException.class,()->config("auto","0","1,0,0,0","yes"));
        assertThrows(IOException.class,()->config("auto","1","1,0,0,0","subpixel"));
    }
}
