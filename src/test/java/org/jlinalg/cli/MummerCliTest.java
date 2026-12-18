/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MummerCliTest {
    @TempDir Path tmp;
    private final Map<String,Long> refs = Map.of("R",500L), queries = Map.of("Q",800L);

    @Test void distinguishProfileOptions() throws IOException {
        var paper = MummerCli.profile("p102-paper");
        var script = MummerCli.profile("p102-script");
        assertEquals(List.of("--mum","--noextend","-L","1000"),paper.nucmer());
        assertEquals(paper.nucmer(),script.nucmer());
        assertEquals(List.of("-1","-l","50","-i","95"),paper.filter());
        assertEquals(List.of("-1","-i","95"),script.filter());
        assertEquals("4.0.0beta2",MummerCli.profile("p102-anchor").version());
        assertTrue(MummerCli.profile("p102-centromere").nucmer().isEmpty());
        var col = MummerCli.profile("p102-collinearity");
        assertEquals(List.of("-c","100","-L","1000"),col.nucmer());
        assertTrue(col.filter().isEmpty());
        var cucumber = MummerCli.profile("p248");
        assertEquals("4.0.0",cucumber.version());
        assertEquals(List.of("--mum","-c","100","-l","50","-g","500"),cucumber.nucmer());
        assertEquals(List.of("-1"),cucumber.filter());
        assertThrows(IOException.class,() -> MummerCli.profile("p102"));
    }
    @Test void missingRuntime() throws IOException {
        Path a = Files.writeString(tmp.resolve("A"),">R\nACGT\n");
        Path b = Files.writeString(tmp.resolve("B"),">Q\nACGT\n");
        Path result = tmp.resolve("result");
        String[] args = {"align","--profile","p248","--reference",a.toString(),"--query",b.toString(),
                "--out",result.toString()};
        assertEquals(3,run(args));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(result.resolve("alignments.coords")));
        assertFalse(Files.exists(result.resolve("run")));
        assertEquals(2,run(args));
    }
    @Test void rejectSameFile() throws IOException {
        String path = Files.writeString(tmp.resolve("A"),">R\nACGT\n").toString();
        assertEquals(2,run("align","--profile","p102-anchor","--reference",path,"--query",path,
                "--out",tmp.resolve("out").toString()));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("FAIL2"));
    }
    @Test void badArguments() {
        assertEquals(0,run("align","--help"));
        assertEquals(2,run("align","--unexpected","0"));
        assertEquals(2,run("align","--profile","p248","--threads","0","--out",tmp.resolve("bad").toString()));
    }
    @Test void checkCoordinateLayouts() throws IOException {
        String values = "11\t20\t20\t11\t10\t10\t99.90\t";
        Path p = tmp.resolve("coords");
        MummerCli.coordinates(Files.writeString(p,values+"R\tQ\n"),false,1,refs,queries);
        assertThrows(IOException.class,() -> MummerCli.coordinates(p,true,1,refs,queries));
        MummerCli.coordinates(Files.writeString(p,values+"1\t-1\tR\tQ\n"),true,1,refs,queries);
        assertThrows(IOException.class,() -> MummerCli.coordinates(p,true,2,refs,queries));
        MummerCli.coordinates(Files.writeString(p,""),true,0,refs,queries);
    }
    @Test void invalidRows() throws IOException {
        String valid = "100\t114\t21\t35\t15\t15\t100.00\t1\t1\tR\tQ\n";
        Path p = tmp.resolve("coords");
        MummerCli.coordinates(Files.writeString(p,valid),true,1,refs,queries);
        for (String line : List.of(valid.strip(),valid.replace("R","other"),valid.replace("Q","missing"),
                valid.replace("100.00","NaN"),valid.replace("100.00","100.01"),valid.replace("35","36"),
                valid.replace("114","115"),valid.replace("114","999999"),valid.replace("21","zero"),
                valid.replace("\t1\t1\t","\t1\t-1\t"))) {
            Files.writeString(p,line);
            assertThrows(IOException.class,() -> MummerCli.coordinates(p,true,1,refs,queries));
        }
    }
    private static int run(String... args) {
        var log = new PrintStream(new ByteArrayOutputStream());
        return MummerCli.run(args,log,log);
    }
}
