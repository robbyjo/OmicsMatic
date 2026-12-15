/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CcplotrOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var s = new PrintStream(new ByteArrayOutputStream());
        return CcplotrOriginal.run(args,s,s);
    }

    private Path data() throws IOException {
        return Files.writeString(temp.resolve("pairs.tsv"),"source\ttarget\tligand\treceptor\tscore\nA\tB\tL\tR\t2\n");
    }

    @Test void requiredExpressionHasActionableSkip() throws IOException {
        Path out = temp.resolve("skip");
        assertEquals(3,run("--interactions",data().toString(),"--option","C","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--expression"));
        assertFalse(Files.exists(out.resolve("plot.pdf")));
    }

    @Test void missingInterpreterAndLibraryAreSkipped() throws IOException {
        Path d = data();
        assertEquals(3,run("--interactions",d.toString(),"--rscript",temp.resolve("absent-R").toString(),"--out",temp.resolve("interpreter").toString()));
        assertEquals(3,run("--interactions",d.toString(),"--library",temp.resolve("absent-lib").toString(),"--out",temp.resolve("lib").toString()));
    }

    @Test void invalidOptionsFailBeforeRuntime() throws IOException {
        Path d = data();
        assertEquals(2,run("--option","D","--interactions",d.toString(),"--out",temp.resolve("mode").toString()));
        assertEquals(2,run("--option","B","--interactions",d.toString(),"--expression",d.toString(),"--out",temp.resolve("expr").toString()));
        assertEquals(2,run("--interactions",d.toString(),"--top","0","--out",temp.resolve("bad-top").toString()));
        assertEquals(2,run("--interactions",d.toString(),"--plot-width","-1","--out",temp.resolve("width").toString()));
    }

    @Test void existingDirectoryIsPreserved() throws IOException {
        Path d = data(), out = Files.createDirectory(temp.resolve("resident"));
        Path file = Files.writeString(out.resolve("existing-results"),"keep");
        assertEquals(2,run("--interactions",d.toString(),"--out",out.toString()));
        assertEquals("keep",Files.readString(file));
    }

    @Test void truncatedOriginalTablesAndMissingPlotFail() throws IOException {
        Files.writeString(temp.resolve("runtime.tsv"),"key\tvalue\nCCPlotR\t0.99.3\noption\tA\ninput_rows\t5\nlink_rows\t2\nchord_rows\t2\ndrawn_sectors\t2\n");
        Files.writeString(temp.resolve("chords.tsv"),"rn\tcn\tvalue1\tvalue2\to1\to2\tx1\tx2\nA\tB\t2\t2\t1\t1\t2\t2\nB\tA\t3\t3\t2\t2\t5\t5\n");
        Files.writeString(temp.resolve("sector-layout.tsv"),"sector\tminimum\tmaximum\tstart_degree\tend_degree\nA\t0\t5\t360\t181\nB\t0\t5\t180\t1\n");
        Files.writeString(temp.resolve("links.tsv"),"source\ttarget\tcount\nA\tB\t2\n");
        assertThrows(IOException.class,() -> CcplotrOriginal.verify(temp,"A"));
        Files.writeString(temp.resolve("links.tsv"),"source\ttarget\tcount\nA\tB\t2\nB\tA\t3\n");
        assertThrows(IOException.class,() -> CcplotrOriginal.verify(temp,"A"));
    }

    @Test void unrelatedEditionCannotPassScientificReadback() throws IOException {
        Files.writeString(temp.resolve("runtime.tsv"),"key\tvalue\nCCPlotR\t1.0.0\noption\tC\n");
        assertThrows(IOException.class,() -> CcplotrOriginal.verify(temp,"C"));
    }
}
