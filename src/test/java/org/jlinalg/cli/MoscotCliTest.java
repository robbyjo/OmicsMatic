/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MoscotCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    int call(String... args) {
        var s=new PrintStream(output);
        return MoscotCli.run(args,s,s);
    }
    @Test void help(){assertEquals(0,call("--help"));assertTrue(output.toString().contains("formula"));}
    @Test void invalidAction(){assertEquals(2,call("solve"));}
    @Test void optionTypo(){assertEquals(2,call("temporal","--iteration","12"));}
    @Test void rightClosed() throws IOException {
        int start=1;
        for(int b:new int[]{15,30,60,90,120,150,450})
            for(;start<=b;start++) assertEquals(b,MoscotCli.bin(start));
    }
    @Test void invalidAges() {
        for(int x:new int[]{-1,0,451}) assertThrows(IOException.class,()->MoscotCli.bin(x));
    }
    @Test void weight() throws IOException {
        assertEquals(Math.E,MoscotCli.weight(.75,.5),1e-14);
        assertEquals(1/Math.E,MoscotCli.weight(-.25,0),1e-14);
    }
    @Test void invalidScores() {
        for(double x:new double[]{Double.NaN,Double.POSITIVE_INFINITY,300,-300})
            assertThrows(IOException.class,()->MoscotCli.weight(0,x));
    }
    @Test void noSource(){
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                ()->MoscotCli.copyPackage(dir.resolve("absent"),dir.resolve("copy")));
    }
    @Test void mismatchedSource() throws IOException {
        Path src=Files.createDirectory(dir.resolve("source"));
        Files.writeString(src.resolve("__init__.py"),"raise Exception()");
        assertThrows(IOException.class,()->MoscotCli.copyPackage(src,dir.resolve("copy")));
    }
    String rows(){
        String s="cell\tday\tbin\tprolif\tapoptosis\tweight\tfraction\n";
        for(int day:new int[]{15,30,60,90,120,150,450}) s+="cell"+day+"\t"+day+"\t"+day+"\t0\t0\t1\t1\n";
        return s;
    }
    int check(String data) throws IOException {
        return MoscotCli.checkCells(Files.writeString(dir.resolve("cells.tsv"),data));
    }
    @Test void validCells() throws IOException {assertEquals(7,check(rows()));}
    @Test void duplicate(){assertThrows(IOException.class,()->check(rows().replace("cell30","cell15")));}
    @Test void wrongBin(){assertThrows(IOException.class,()->check(rows().replace("\t30\t30","\t31\t30")));}
    @Test void wrongWeight(){assertThrows(IOException.class,()->check(rows().replace("\t1\t1","\t2\t1")));}
    @Test void incomplete(){assertThrows(IOException.class,()->check(rows().split("cell450")[0]));}
    @Test void badFraction(){assertThrows(IOException.class,()->check(rows().replace("\t1\n","\tNaN\n")));}
}
