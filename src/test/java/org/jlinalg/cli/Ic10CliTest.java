/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.nio.charset.StandardCharsets.UTF_8;

final class Ic10CliTest {
    @TempDir Path dir;
    private static final String HEADER = "sample\tintclust\tp1\tp2\tp3\tp4\tp5\tp6\tp7\tp8\tp9\tp10\n";
    private static final String OK = "id\t10\t0.25\t0\t0\t0\t0\t0\t0\t0\t0\t0.75\n";

    private String run(int exit, String... args) throws Exception {
        var result = new ByteArrayOutputStream();
        try (var stream = new PrintStream(result,true,UTF_8)) {
            int code = Ic10Cli.run(args,stream,stream);
            String s = result.toString(UTF_8);
            assertEquals(exit,code,s);
            return s;
        }
    }

    private String reject(int exit, String name, String... args) throws Exception {
        Path out = dir.resolve(name);
        var list = new ArrayList<>(List.of("--out",out.toString()));
        list.addAll(Arrays.asList(args));
        String report = run(exit,list.toArray(String[]::new));
        assertTrue(report.contains(exit==3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(exit==3 ? "SKIP3" : "FAIL2"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
        assertFalse(Files.exists(out.resolve("published-counts.tsv")));
        return report;
    }

    @Test void helpAndWorkerAvailable() throws Exception {
        assertTrue(run(0,"--help").contains("ic10 --published"));
        try (var resource = Ic10Cli.class.getResourceAsStream("/org/jlinalg/ic10/classify.R")) {
            assertNotNull(resource);
            assertTrue(new String(resource.readAllBytes(), UTF_8).contains("iC10::iC10("));
        }
    }

    @Test void unavailableRuntimeAndFile() throws Exception {
        Path f = Files.writeString(dir.resolve("counts.tsv"),"feature\tid\nPPIH\t0.2\n");
        String absent = dir.resolve("absent").toString();
        reject(3,"a","--cn",absent);
        reject(3,"b","--published",absent);
        assertTrue(reject(3,"c","--expression",f.toString(),"--rscript",absent).contains("installed executable"));
    }

    @Test void rejectMixedOrInapplicableOptions() throws Exception {
        reject(2,"a","--published","x","--seed","1");
        reject(2,"b","--cn","x","--normalize","scale");
        reject(2,"c","--expression","x","--ref","hg38");
        reject(2,"d","--cn","x","--cn-format","gene","--ref","hg18");
        reject(2,"e","--cn","x","--samples","intersection");
        reject(2,"f","--cn","x","--seed","-1");
        reject(2,"g","--cn","x","--version","latest");
        reject(2,"h");
        reject(2,"i","--published",Files.writeString(dir.resolve("bad.xlsx"),"wrong").toString());
    }

    @Test void posteriorMustMatchSampleAndClass() throws Exception {
        Path file = dir.resolve("predictions.tsv");
        assertEquals(1,Ic10Cli.validate(Files.writeString(file,HEADER+OK)));
        for (String body : List.of("",OK+OK,OK.replace("10\t","1\t"),OK.replace("10\t","11\t"),
                OK.replace("0.75","NaN"),OK.replace("0.75","0.70"),OK.replace("0.25","-0.01"))) {
            Files.writeString(file,HEADER+body);
            assertThrows(IOException.class,() -> Ic10Cli.validate(file));
        }
    }
}
