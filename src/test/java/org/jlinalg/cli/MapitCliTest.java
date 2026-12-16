/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MapitCliTest {
    @TempDir Path tmp;
    private static final String DATA = """
            sample\ttrait\trs1\trs2\trs3\trs4
            one\t1.3\t1\t0\t0\t1
            two\t-.4\t0\t1\t2\t0
            three\t1.1\t1\t1\t0\t0
            four\t0\t0\t0\t0\t1
            five\t-.7\t2\t1\t1\t0
            six\t1.7\t0\t2\t1\t1
            seven\t-1\t1\t1\t1\t1
            eight\t.8\t1\t1\t1\t0
            nine\t.05\t0\t1\t1\t0
            ten\t.8\t0\t0\t1\t2
            """;

    private Path run(int expected, String data, String op, String... options) throws IOException {
        Path in = tmp.resolve("data.tsv"), out = tmp.resolve("results");
        if (data != null) Files.writeString(in,data);
        var cmd = new ArrayList<>(List.of(op,"--input",in.toString(),"--out",out.toString()));
        cmd.addAll(List.of(options));
        var err = new ByteArrayOutputStream();
        int code = MapitCli.run(cmd.toArray(String[]::new),System.out,new PrintStream(err));
        assertEquals(expected,code,err.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        assertTrue(Files.exists(out.resolve("WARNINGS.md")));
        if (expected != 0) {
            assertTrue(err.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertFalse(Files.exists(out.resolve("runtime.tsv")));
        }
        return out;
    }

    @Test void originalModelOne() throws Exception {
        var out = run(0,DATA,"normal");
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(5,rows.size());
        // Computed with the upstream MAPIT1_Normal routine at 5d28d1c.
        double[][] estimates = {
            {-.08304079970121209,.18663914500687048,.6563724911202331,-.09756864761832323},
            {-.00859691995155354,.4626438562682017,.9851744384460046,-.009396044024503374},
            {-.15158643122578042,.33941139386083785,.6551526132204739,-.21394749885602343},
            {-.41112304868074112,.3272246728044384,.20897323000773149,-.554374875884754}
        };
        for (int i = 0; i < 4; i++) {
            var fields = rows.get(i+1).split("\t");
            assertEquals("rs"+(i+1),fields[0]);
            assertEquals("normal",fields[1]);
            for (int k = 0; k < 4; k++) assertEquals(estimates[i][k],Double.parseDouble(fields[k+2]),1e-12);
        }
        var time = Files.readAllLines(out.resolve("runtime.tsv")).get(1);
        assertTrue(time.startsWith("java-normal\t10\t4\t"));
        assertTrue(Double.parseDouble(time.split("\t")[3]) >= 0);
    }

    @Test void absentInput() throws Exception { run(3,null,"normal"); }
    @Test void duplicateSample() throws Exception { run(2,DATA.replace("two","one"),"normal"); }
    @Test void duplicateMarker() throws Exception { run(2,DATA.replace("rs3","rs4"),"normal"); }
    @Test void missingTrait() throws Exception { run(2,DATA.replace("-.4","NaN"),"normal"); }
    @Test void invalidDosage() throws Exception { run(2,DATA.replace("1.3\t1","1.3\t2.1"),"normal"); }
    @Test void constantMarker() throws Exception { run(2,DATA.replaceAll("[0-2]\n","1\n"),"normal"); }
    @Test void binaryTrait() throws Exception {
        run(2,DATA.replaceAll("(?m)^([a-z]+\\t)[^\\t]+","$10").replace("one\t0","one\t1"),"normal");
    }
    @Test void badThreshold() throws Exception { run(2,DATA,"benchmark","--threshold","-1"); }
    @Test void badMode() throws Exception { run(2,DATA,"benchmark","--test","fame"); }
    @Test void missingProgram() throws Exception {
        run(3,DATA,"benchmark","--rscript",tmp.resolve("missing").toString(),"--source",tmp.toString());
    }
    @Test void incompatibleSource() throws Exception {
        Files.writeString(tmp.resolve("MAPIT.R"),"wrong version");
        run(3,DATA,"benchmark","--rscript",Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java").toString(),"--source",tmp.toString());
    }
    @Test void rankDeficient() throws Exception {
        run(2,"sample\ttrait\tx\ty\n1\t2\t0\t0\n2\t3\t1\t1\n3\t4\t2\t2\n4\t5\t1\t1\n5\t6\t0\t0\n","normal");
    }
}
