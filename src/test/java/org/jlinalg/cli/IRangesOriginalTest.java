/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IRangesOriginalTest {
    @TempDir Path tmp;

    private int run(String... options) throws Exception {
        var args=new ArrayList<>(List.of(options));
        args.addAll(List.of("--out",tmp.resolve("output").toString()));
        try (var out=new PrintStream(new ByteArrayOutputStream())) {
            return IRangesCli.run(args.toArray(String[]::new),out,out);
        }
    }

    @Test void familyHelpAndPackagedWorker() throws Exception {
        for (String op:List.of("resize-original","overlaps-original","promoters-original")) {
            var dst=new ByteArrayOutputStream();
            try (var text=new PrintStream(dst)) {
                assertEquals(0,IRangesCli.run(new String[]{op,"--help"},text,text));
                assertTrue(dst.toString().contains("--r-library"));
            }
        }
        try (var source=IRangesOriginal.class.getResourceAsStream(IRangesOriginal.WORKER)) {
            assertNotNull(source);
            assertTrue(source.readAllBytes().length>0);
        }
    }

    @Test void missingRangeFileSkipsWithoutGeometry() throws Exception {
        assertEquals(3,run("resize-original","--input",tmp.resolve("missing").toString(),"--width","160"));
        assertTrue(Files.readString(tmp.resolve("output/WARNINGS.md")).contains("--input"));
        assertFalse(Files.exists(tmp.resolve("output/ranges.tsv")));
    }

    @Test void missingRuntimeSkipsWithRecovery() throws Exception {
        var input=Files.writeString(tmp.resolve("ranges.tsv"),"id\tstart\tend\nsite\t2\t2\n");
        assertEquals(3,run("overlaps-original","--query",input.toString(),"--subject",input.toString(),
                "--rscript",tmp.resolve("absent-Rscript").toString()));
        assertTrue(Files.readString(tmp.resolve("output/WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(tmp.resolve("output/iranges-worker.R")));
    }

    @Test void wrongEditionFailsBeforeLaunchingR() throws Exception {
        assertEquals(2,run("resize-original","--runtime-version","2.32.0"));
        assertTrue(Files.readString(tmp.resolve("output/WARNINGS.md")).contains("2.40.0"));
    }

    @Test void rejectsOptionForWrongOriginalMethod() throws Exception {
        assertEquals(2,run("overlaps-original","--width","160"));
        assertFalse(Files.exists(tmp.resolve("output/hits.tsv")));
    }
}
