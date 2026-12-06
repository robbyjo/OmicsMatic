/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TreeAnnotatorCliTest {
    @TempDir Path dir;
    private int run(String... args) {
        var stream=new PrintStream(new ByteArrayOutputStream());
        return TreeAnnotatorCli.run(args,stream,stream);
    }
    private Path input() throws IOException {
        return Files.writeString(dir.resolve("input.trees"),"((A:1,B:1):1,C:2);\n((A:1.1,B:1.1):0.9,C:2);\n");
    }
    @Test void missingRuntimeIsRecoverableAndDoesNotPublishTree() throws Exception {
        Path out=dir.resolve("skip");
        assertEquals(3,run("summarize-original","--trees",input().toString(),"--beast-jar",dir.resolve("missing.jar").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("annotated.tree")));
    }
    @Test void changedOriginalRuntimeIsRejectedBeforeItCanRun() throws Exception {
        Path fake=Files.writeString(dir.resolve("beast.jar"),"unverified");
        Path out=dir.resolve("wrong");
        assertEquals(3,run("summarize-original","--trees",input().toString(),"--release","2.6.0","--beast-jar",fake.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SHA-256"));
        assertFalse(Files.exists(out.resolve("runtime.log")));
    }
    @Test void invalidOptionsFailWithoutScientificOutput() throws Exception {
        Path trees=input();
        Path out=dir.resolve("invalid");
        assertEquals(2,run("summarize-original","--trees",trees.toString(),"--burnin-percent","100","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("failed"));
        assertFalse(Files.exists(out.resolve("annotated.tree")));
        Path other=dir.resolve("inconsistent");
        assertEquals(2,run("summarize-original","--trees",trees.toString(),"--no-hpd2d","true","--hpd2d","0.7","--out",other.toString()));
    }
    @Test void occupiedResultsDirectoryIsPreserved() throws Exception {
        Path out=Files.createDirectory(dir.resolve("existing"));
        Path keep=Files.writeString(out.resolve("keep"),"saved");
        assertEquals(2,run("summarize-original","--trees",input().toString(),"--out",out.toString()));
        assertEquals("saved",Files.readString(keep));
        assertFalse(Files.exists(out.resolve("manifest.yaml")));
    }
    @Test void nativeSummaryRunsThroughPublicDispatcher() throws Exception {
        Path out=dir.resolve("native");
        var stream=new PrintStream(new ByteArrayOutputStream());
        assertEquals(0,JLinAlgCli.run(new String[]{"treeannotator","summarize","--trees",input().toString(),"--out",out.toString()},stream,stream));
        assertTrue(Files.size(out.resolve("tree-scores.tsv"))>20);
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("maximum_log_clade_credibility"));
    }
}
