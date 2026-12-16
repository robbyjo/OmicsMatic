/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BedopsNeighborsTest {
    @TempDir Path dir;

    private Path file(String name, String text) throws Exception {
        return Files.writeString(dir.resolve(name), text);
    }

    private int run(String... args) {
        return BedopsNeighbors.run(args, System.out, System.err);
    }

    @Test void everythingKeepsRepeatedInputsAndAdditionalColumns() throws Exception {
        file("a.bed","chr1\t0\t1\tb\nchr2\t1\t4\tz\n");
        file("b.bed","chr1\t0\t1\ta\nchr10\t0\t3\ty\n");
        Path roster=file("inputs","a.bed\nb.bed\na.bed\n"), out=dir.resolve("merge");
        assertEquals(0,run("everything","--inputs",roster.toString(),"--out",out.toString()));
        assertEquals("chr1\t0\t1\ta\nchr1\t0\t1\tb\nchr1\t0\t1\tb\nchr10\t0\t3\ty\nchr2\t1\t4\tz\nchr2\t1\t4\tz\n",
                Files.readString(out.resolve("everything.bed")));
    }

    @Test void signedDistanceHandlesTiesAbutmentAndMissingChromosomes() throws Exception {
        Path ref=file("ref","a\t10\t11\nb\t1\t2\n"), map=file("map","a\t7\t10\tL\na\t11\t15\tR\n");
        Path both=dir.resolve("both"), single=dir.resolve("single");
        assertEquals(0,run("closest-features","--reference",ref.toString(),"--map",map.toString(),
                "--dist","true","--no-overlaps","true","--out",both.toString()));
        assertEquals("a\t10\t11|a\t7\t10\tL|-1|a\t11\t15\tR|1\nb\t1\t2|NA|NA|NA|NA\n",
                Files.readString(both.resolve("closest.tsv")));
        assertEquals(0,run("closest-features","--reference",ref.toString(),"--map",map.toString(),
                "--dist","true","--closest","true","--delimiter","\\t","--out",single.toString()));
        assertEquals("a\t10\t11\ta\t7\t10\tL\t-1\nb\t1\t2\tNA\tNA\n",Files.readString(single.resolve("closest.tsv")));
    }

    @Test void tabDelimiterUsesARealFieldSeparator() throws Exception {
        Path ref=file("ref","a\t10\t11\n"), map=file("map","b\t1\t2\n"), out=dir.resolve("out");
        assertEquals(0,run("closest-features","--reference",ref.toString(),"--map",map.toString(),
                "--dist","true","--closest","true","--delimiter","tab","--out",out.toString()));
        assertEquals("a\t10\t11\tNA\tNA\n", Files.readString(out.resolve("closest.tsv")));
    }

    @Test void replayMatchesStockPruningWithNestedMapIntervals() throws Exception {
        Path ref=file("ref","a\t4\t5\na\t10\t11\n");
        Path map=file("map","a\t0\t10\tlong\na\t2\t3\tshort\na\t5\t6\tlast\n"), out=dir.resolve("out");
        assertEquals(0,run("closest-features","--reference",ref.toString(),"--map",map.toString(),
                "--no-overlaps","true","--dist","true","--out",out.toString()));
        assertEquals("a\t4\t5|a\t2\t3\tshort|-2|a\t5\t6\tlast|1\na\t10\t11|a\t5\t6\tlast|-5|NA|NA\n",
                Files.readString(out.resolve("closest.tsv")));
    }

    @Test void originalPrintsCanonicalCoordinatesAndRejectsSigns() throws Exception {
        Path input=file("data.bed","chr1\t00001\t0007\tA\n"), list=file("inputs","data.bed\n");
        Path out=dir.resolve("good");
        assertEquals(0,run("everything","--inputs",list.toString(),"--out",out.toString()));
        assertEquals("chr1\t1\t7\tA\n",Files.readString(out.resolve("everything.bed")));
        Files.writeString(input,"chr1\t+1\t7\tA\n");
        Path failed=dir.resolve("failed");
        assertEquals(2,run("everything","--inputs",list.toString(),"--out",failed.toString()));
        assertFalse(Files.exists(failed.resolve("everything.bed")));
    }

    @Test void unsortedTailPublishesDiagnosticWithoutPartialResults() throws Exception {
        Path ref=file("ref","a\t1\t2\n"), map=file("map","b\t0\t1\nc\t0\t1\nb\t0\t1\n"), out=dir.resolve("out");
        assertEquals(2,run("closest-features","--reference",ref.toString(),"--map",map.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sort-bed"));
        assertFalse(Files.exists(out.resolve("closest.tsv")));
    }
}
