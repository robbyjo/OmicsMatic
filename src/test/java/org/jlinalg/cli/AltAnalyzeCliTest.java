/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AltAnalyzeCliTest {
    @TempDir Path temp;
    private static final String GROUPS = "sample\tgroup\nb\tB\na\tA\nc\tA\nd\tB\n";
    private static final String HEADER = "gene\tsymbol\ta\tb\tc\td\n";
    private static final String REF = "cell\tgroup\tx\ty\nr1\tX\t3\t1\nr2\tY\t4\t1\n";

    private Path file(String name, String text) throws IOException {
        return Files.writeString(temp.resolve(name),text);
    }

    private Path run(int status, String... args) throws Exception {
        Path dest = temp.resolve("new");
        var a = new ArrayList<>(List.of(args));
        a.addAll(List.of("--out",dest.toString()));
        var err = new ByteArrayOutputStream();
        assertEquals(status, AltAnalyzeCli.run(a.toArray(String[]::new), System.out, new PrintStream(err)), err.toString());
        if (status != 0) {
            assertTrue(err.toString().contains(status == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(dest.resolve("markers.tsv")));
            assertFalse(Files.exists(dest.resolve("projection.tsv")));
            assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
        }
        return dest;
    }

    private Path markers(int status, String lines) throws Exception {
        return run(status,"markers","--expression",file("e",HEADER + lines).toString(),
                "--groups",file("g",GROUPS).toString());
    }

    @Test void replicateTemplatesSymbolTieAndRank() throws Exception {
        var dest = markers(0, "a\tA\t8\t0\t8\t0\nz\tA\t8\t0\t8\t0\ny\tB\t0\t8\t0\t8\n");
        var result = Files.readAllLines(dest.resolve("markers.tsv"));
        assertEquals(3, result.size());
        assertTrue(result.get(1).startsWith("A\t1\tz\tA\t"));
        assertTrue(result.get(2).startsWith("B\t1\ty\tB\t"));
        assertEquals(5,Files.readAllLines(dest.resolve("pca.tsv")).size());
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("1 of 3"));
    }

    @Test void constantsAndNoPass() throws Exception {
        var d = markers(0,"a\tA\t1\t1\t1\t1\nb\tB\t0\t0\t1\t1\n");
        assertTrue(Files.readString(d.resolve("correlations.tsv")).contains("NA\tNA\tconstant"));
        assertEquals(1,Files.readAllLines(d.resolve("markers.tsv")).size());
        assertFalse(Files.exists(d.resolve("pca.tsv")));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("No passing markers"));
    }

    @Test void nonfinite() throws Exception { markers(2, "a\tA\t0\t0\t1\tNaN\n"); }
    @Test void duplicateGene() throws Exception { markers(2, "a\tA\t0\t1\t0\t1\na\tB\t0\t0\t1\t1\n"); }
    @Test void unmatched() throws Exception {
        run(2,"markers","--expression",file("e",HEADER.replace("\td","\tz")+"a\tA\t1\t0\t1\t0\n").toString(),
                "--groups",file("g",GROUPS).toString());
    }
    @Test void missing() throws Exception {
        run(3,"markers","--expression",temp.resolve("unknown").toString(),"--groups",file("g",GROUPS).toString());
    }
    @Test void randomStream() {
        var r = new AltAnalyzePcg64(42);
        assertEquals("14276969152011380360", Long.toUnsignedString(r.raw()));
        assertEquals("8095878257575067585", Long.toUnsignedString(r.raw()));
        assertEquals("15838336090824644132", Long.toUnsignedString(r.raw()));
    }

    private Path project(int code,String profile,String query) throws Exception {
        return run(code,"project","--profile",profile,"--reference",file("r",REF).toString(),"--seed","42",
                "--jitter","0","--query",file("q","cell\tgroup\n"+query).toString());
    }

    @Test void queryOrder() throws Exception {
        var d = project(0,"study","a\tY\nb\tX\n");
        var lines = Files.readAllLines(d.resolve("projection.tsv"));
        assertEquals("a\tY\tr2\t\t0.0\t0.0\t4.0\t1.0",lines.get(1));
        assertTrue(lines.get(2).startsWith("b\tX\tr1\t"));
    }
    @Test void denseAtFiveButNotFour() throws Exception {
        var d = project(0,"altanalyze3","a\tX\nb\tX\nc\tX\nd\tX\ne\tY\nf\tY\ng\tY\nh\tY\ni\tY\n");
        var lines = Files.readAllLines(d.resolve("projection.tsv"));
        assertTrue(lines.get(1).startsWith("a\tX\tr1\t\t"));
        assertTrue(lines.get(9).startsWith("i\tY\tr2\tr2\t"));
    }
    @Test void studyUsesOneRegardlessOfDensity() throws Exception {
        var d = project(0,"study","a\tX\nb\tX\nc\tX\nd\tX\ne\tX\n");
        assertTrue(Files.readAllLines(d.resolve("projection.tsv")).get(5).startsWith("e\tX\tr1\t\t"));
    }
    @Test void duplicateQuery() throws Exception { project(2,"study","a\tX\na\tY\n"); }
    @Test void unknownGroup() throws Exception { project(2,"study","a\tZ\n"); }
    @Test void invalidProfile() throws Exception { project(2,"legacy","a\tX\n"); }
}
