/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.sql.DriverManager;
import java.util.*;
import org.jlinalg.pipeline.BgenVariantSource;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BgenixCliTest {
    @TempDir Path dir;

    private Path make(String mode) throws Exception {
        Path f = dir.resolve("file #1 " + mode + ".bgen");
        BgenLayout2.write(f, List.of("a","b"), List.of(
                new BgenLayout2.Variant("one","rs1","2",12,"A","G"),
                new BgenLayout2.Variant("two","rs2","10",49,"T","C"),
                new BgenLayout2.Variant("three","rs3","2",13,"T","C"),
                new BgenLayout2.Variant("four","rs4","2",14,"G","C")),
                "metadata", 12, mode, true, (i,b) -> {
                    b.add(0.25, 0.25, 0.5);
                    b.add(Double.NaN, Double.NaN, Double.NaN);
                });
        return f;
    }

    private int run(String op, Path input, String out, String... args) {
        var cmd = new ArrayList<>(List.of("bgenix",op,"--input",input.toString(),"--out",dir.resolve(out).toString()));
        cmd.addAll(List.of(args));
        return JLinAlgCli.run(cmd.toArray(String[]::new), System.out, System.err);
    }

    private String text(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name), data).toString();
    }

    @Test void unionThenExcludeAndRoundTripRawBlocks() throws Exception {
        for (String mode : List.of("zlib", "zstd", "none")) {
            Path input = make(mode);
            String idx = "idx #1 " + mode;
            assertEquals(0, run("index", input, idx));
            Path bgi = dir.resolve(idx + "/data.bgen.bgi");
            byte[] before = Files.readAllBytes(bgi);
            assertEquals(0, run("extract",input,mode,"--index",bgi.toString(),
                    "--include-ranges",text("ranges","2:12-14\n2:11-13\n"),
                    "--include-rsids",text("ids","rs2\nrs3\nrs2\n"),
                    "--exclude-ranges",text("omit","2:13-13\n"),
                    "--exclude-rsids",text("drop","rs4\n")));
            assertArrayEquals(before, Files.readAllBytes(bgi));
            Path f = dir.resolve(mode + "/data.bgen");
            var lines = Files.readAllLines(dir.resolve(mode + "/variants.tsv"));
            assertEquals(3, lines.size());
            assertTrue(lines.get(1).startsWith("10\t49\trs2\t"));
            assertTrue(lines.get(2).startsWith("2\t12\trs1\t"));
            try (var source = new BgenVariantSource(f).open(null)) {
                assertEquals(2, source.read(10).variants().size());
                assertNull(source.read(1));
            }
            byte[] full = Files.readAllBytes(input), cut = Files.readAllBytes(f);
            try (var src = new BgenixIndex(input)) {
                int at = (int)src.begin;
                for (String line : lines.subList(1,3)) {
                    String[] v = line.split("\t");
                    int start = Integer.parseInt(v[6]), len = Integer.parseInt(v[7]);
                    assertArrayEquals(Arrays.copyOfRange(full,start,start+len), Arrays.copyOfRange(cut,at,at+len));
                    at += len;
                }
                assertEquals(cut.length, at);
            }
        }
    }

    @Test void missingAndInvalidIndexesDoNotReleaseProducts() throws Exception {
        Path f = make("none");
        assertEquals(3, run("list", f, "missing", "--index", dir.resolve("absent.bgi").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        assertEquals(0, run("index", f, "idx"));
        String idx = dir.resolve("idx/data.bgen.bgi").toString();
        assertEquals(2, run("list",f,"reverse","--index",idx,"--include-ranges",text("inv","2:5-4\n")));
        assertEquals(0, run("extract",f,"empty","--index",idx,"--include-rsids",text("none","rs999\n")));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("Zero variants"));
        try (var c = DriverManager.getConnection("jdbc:sqlite:" + idx); var s = c.createStatement()) {
            s.execute("UPDATE Variant SET size_in_bytes=size_in_bytes+1 WHERE rsid='rs4'");
        }
        assertEquals(2, run("extract",f,"stale","--index",idx));
        assertFalse(Files.exists(dir.resolve("stale/data.bgen")));
        assertFalse(Files.exists(dir.resolve("stale/variants.tsv")));
        try (var file = new RandomAccessFile(f.toFile(),"rw")) { file.setLength(file.length()-1); }
        assertEquals(2, run("list",f,"mismatch","--index",idx));
        assertEquals(2, run("index",f,"truncated"));
        assertFalse(Files.exists(dir.resolve("truncated/data.bgen.bgi")));
    }
}
