/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MixerPowerTest {
    @TempDir Path dir;
    private String model(String curve,String extra) {
        return "{\"analysis\":\"univariate\",\"options\":{\"trait1_nval\":100},\"power\":"+curve+extra+"}";
    }
    private int run(String destination,String input,String threshold) throws Exception {
        Path file=Files.writeString(dir.resolve("input.json"),input);
        try (var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return MixerCli.run(new String[]{"power","--input",file.toString(),"--threshold",threshold,"--out",
                    dir.resolve(destination).toString()},quiet,quiet);
        }
    }

    @Test void currentFractionAndProjectionInterpolateOnLogSampleSize() throws Exception {
        String a="{\"nvec\":[10,1000],\"svec\":[0.2,1.0]}";
        String b="{\"nvec\":[10,1000],\"svec\":[0.4,1.0]}";
        assertEquals(0,run("ok",model(a,",\"power_ci\":["+a+","+b+"]"),"0.8"));
        var fields=Files.readAllLines(dir.resolve("ok/power.tsv")).get(1).split("\t");
        assertEquals(.6,Double.parseDouble(fields[1]),1e-14);
        assertEquals(Math.pow(10,2.5),Double.parseDouble(fields[3]),1e-11);
        assertEquals(2,Integer.parseInt(fields[5]));
        double other=Math.pow(10,1+2*(.8-.4)/.6);
        assertEquals(Math.abs(Math.pow(10,2.5)-other)/2,Double.parseDouble(fields[6]),1e-11);
    }

    @Test void unsortedAxesAndExactDuplicateKnotUseStableRightmostValue() throws Exception {
        String data=model("{\"nvec\":[1000,10,100],\"svec\":[0.8,0.2,0.8]}","");
        assertEquals(0,run("knots",data,"0.8"));
        String[] fields=Files.readAllLines(dir.resolve("knots/power.tsv")).get(1).split("\t");
        assertEquals("0.8",fields[1]);assertEquals(100,Double.parseDouble(fields[3]),1e-12);
        assertEquals("NA",fields[6]);
    }

    @Test void missingCurveSkipsAndOutOfGridThresholdFailsWithoutAnExtrapolatedResult() throws Exception {
        assertEquals(3,run("absent",model("{}",""),"0.9"));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("test1"));
        assertEquals(2,run("range",model("{\"nvec\":[10,1000],\"svec\":[0.1,0.3]}",""),"0.9"));
        assertFalse(Files.exists(dir.resolve("range/power.tsv")));
        assertTrue(Files.readString(dir.resolve("range/WARNINGS.md")).contains("outside"));
    }
}
