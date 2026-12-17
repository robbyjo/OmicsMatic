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

class SeqPatternCliTest {
    @TempDir Path tmp;
    private static final String INPUT = "series\tposition\tcount\n";
    private static final String LAYOUT = "series\tspan\n";
    private static final String EVENTS = "id\tseries\tposition\n";
    private static final String IDS = "id\nr1\nr2\nr3\nr4\n";

    private Path run(int code,String source,String layout,String records,String... flags) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"case"), out = dir.resolve("result");
        Path file = dir.resolve("in.tsv.gz"), table = dir.resolve("series.tsv"), names = dir.resolve("ids.tsv");
        if (source != null) {
            try (var zip = new GZIPOutputStream(Files.newOutputStream(file))) {
                zip.write(source.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        if (layout != null) Files.writeString(table,layout);
        if (records != null) Files.writeString(names,records);
        var args = new ArrayList<>(List.of(records == null ? "average" : "events","--input",file.toString(),
                "--out",out.toString(),"--series",table.toString()));
        if (records == null) args.addAll(List.of("--population","4"));
        else args.addAll(List.of("--records",names.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,SeqPatternCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var children = Files.list(out)) {
                assertTrue(children.noneMatch(p -> p.toString().matches(".*\\.(tsv|svg)")));
            }
        }
        return out;
    }

    @Test void partialLastWindowAndDuplicateBins() throws Exception {
        var d = run(0,INPUT+"a\t1\t1\na\t1\t1\na\t3\t1\na\t5\t1\na\t8\t1\n",
                LAYOUT+"a\t4",null,"--length","11","--up","5","--window","3");
        var rows = Files.readAllLines(d.resolve("profile.tsv"));
        assertEquals(4,rows.size());
        assertEquals("a\t1\t3\t-4.0\t3\t0.25",rows.get(1));
        assertEquals("a\t4\t6\t-1.0\t1\t"+1./12,rows.get(2));
        assertEquals("a\t7\t8\t1.5\t1\t0.125",rows.get(3));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("repeated"));
    }

    @Test void sameAverageFromEventsIncludesZeroRecords() throws Exception {
        String layout = LAYOUT+"b\t2\na\t1\n";
        var d = run(0,EVENTS+"r1\ta\t3\nr1\ta\t3\nr1\tb\t1\nr2\tb\t1",layout,IDS,"--length","4","--window","10");
        var e = run(0,INPUT+"a\t3\t2\nb\t1\t2",layout,null,"--length","4","--window","10");
        for (var name : List.of("positions.tsv","profile.tsv","profile.svg")) {
            assertEquals(-1L,Files.mismatch(d.resolve(name),e.resolve(name)),name);
        }
        assertEquals(List.of("id\ttotal","r1\t3","r2\t1","r3\t0","r4\t0"),Files.readAllLines(d.resolve("records.tsv")));
        assertEquals(9,Files.readAllLines(d.resolve("record-series.tsv")).size());
        assertFalse(Files.exists(e.resolve("records.tsv")));
        assertEquals("b\t1\t3\t-1.0\t2\t"+.5/3,Files.readAllLines(d.resolve("profile.tsv")).get(1));
    }

    @Test void roundedHalfToEvenAndDefaultWindow() throws Exception {
        for (int length : List.of(1,3,5,7,9,11)) {
            var d = run(0,INPUT,LAYOUT+"a\t1",null,"--length",String.valueOf(length));
            var rows = Files.readAllLines(d.resolve("profile.tsv"));
            assertEquals(1+length,rows.size());
            int up = (length+1)/2;
            if ((up&1)==1) up--;
            assertEquals("a\t1\t1\t"+(double)-up+"\t0\t0.0",rows.get(1));
            assertTrue(Files.readString(d.resolve("profile.svg")).contains("polyline"));
        }
    }

    @Test void oneWindowNoOverflow() throws Exception {
        var d = run(0,INPUT+"x\t1\t20",LAYOUT+"x\t1",null,
                "--length","10","--up","0","--window","2147483647");
        assertEquals("x\t1\t10\t4.5\t20\t0.5",Files.readAllLines(d.resolve("profile.tsv")).get(1));
    }

    @ParameterizedTest @ValueSource(strings={"b\t1\t2","a\t0\t2","a\t4\t1","a\t1\t-2","a\t1\t0.5",
            "a\t1\tNaN","a\t1\t","a\t1","a\t2\t3\textra","a\t1\t9223372036854775808",
            "a\t1\t9223372036854775807\na\t1\t1","a\t1\t9223372036854775807\na\t2\t1"})
    void invalidCounts(String bad) throws Exception {
        run(2,INPUT+bad,LAYOUT+"a\t2",null,"--length","4","--window","3");
    }

    @ParameterizedTest @ValueSource(strings={"","a\t0","a\t5","a\t1\na\t2","\t1","a\t","a\t2.2"})
    void invalidSeries(String bad) throws Exception { run(2,INPUT,LAYOUT+bad,null,"--length","4"); }

    @ParameterizedTest @ValueSource(strings={"id\n","id\nr1\nr1","id\nr2","wrong\nr1"})
    void invalidPopulation(String bad) throws Exception {
        run(2,EVENTS+"r1\ta\t1",LAYOUT+"a\t2",bad,"--length","4");
    }

    @Test void skipped() throws Exception {
        run(3,null,LAYOUT+"a\t1",null,"--length","4");
        run(3,INPUT,null,null,"--length","4");
    }

    @Test void invalidDimensions() throws Exception {
        for (String[] f : List.of(new String[]{"--length","0"},new String[]{"--length","5","--up","6"},
                new String[]{"--length","3","--window","0"},new String[]{"--length","2000001"})) {
            run(2,INPUT,LAYOUT+"a\t1",null,f);
        }
    }
}
