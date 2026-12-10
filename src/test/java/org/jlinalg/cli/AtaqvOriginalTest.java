/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AtaqvOriginalTest {
    @TempDir Path temp;
    private int run(String op,String... args) {
        try(var stream=new PrintStream(new ByteArrayOutputStream())){return AtaqvOriginal.run(op,args,stream,stream);}
    }
    @Test void describesOriginalBamAndViewerEntryPoints() {
        assertEquals(0,run("qc-original","--help"));
        assertEquals(0,run("report-original","--help"));
        assertTrue(AtaqvOriginal.HELP.contains("--ignore-read-groups"));
        assertTrue(AtaqvOriginal.HELP.contains("viewer/index.html"));
    }
    @Test void missingBamCreatesAnActionableSkip() throws Exception {
        Path out=temp.resolve("qc");
        assertEquals(3,run("qc-original","--bam",temp.resolve("missing.bam").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("missing.bam"));
        assertFalse(Files.exists(out.resolve("metrics.json")));
    }
    @Test void missingReferenceInRepeatedListProducesNoReport() throws Exception {
        var first=Files.writeString(temp.resolve("one.json"),"[]");
        var out=temp.resolve("report");
        assertEquals(3,run("report-original","--metrics",first.toString(),"--metrics",temp.resolve("two.json").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("two.json"));
        assertFalse(Files.exists(out.resolve("viewer")));
    }
    @Test void rejectsEmptyViewerAndOutOfRangeOptions() throws Exception {
        var out=temp.resolve("empty");
        assertEquals(2,run("report-original","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--metrics"));
        assertEquals(2,run("qc-original","--bam","f","--threads","0","--out",temp.resolve("threads").toString()));
    }
    @Test void shortWindowCannotCoverTheOriginalFlanks() throws Exception {
        Path out=temp.resolve("short-window");
        assertEquals(2,run("qc-original","--bam","input.bam","--tss","tss.bed","--tss-extension","49","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("at least 50"));
    }
    @Test void excludesAndPoolingAreQualityControlOptions() {
        assertEquals(2,run("report-original","--ignore-read-groups","--out",temp.resolve("invalid").toString()));
        assertEquals(2,run("qc-original","--ignore-read-groups","--ignore-read-groups"));
        assertEquals(2,run("qc-original","--exclude"));
    }
}
