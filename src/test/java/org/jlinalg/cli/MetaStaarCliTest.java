/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetaStaarCliTest {
    @TempDir Path dir;

    @Test void unavailableRuntimeSkipsWithoutPublishingScores() throws Exception {
        Path input=Files.writeString(dir.resolve("input"),"placeholder");
        Path dest=dir.resolve("worker");
        var errors=new ByteArrayOutputStream();
        int code=MetaStaarCli.run(new String[]{"--method","worker","--gds",input.toString(),"--samples",input.toString(),
                "--study","A","--trait","T","--family","gaussian","--build","GRCh37","--chr","22","--start","1",
                "--end","100","--rscript",dir.resolve("absent-R").toString(),"--out",dest.toString()},System.out,new PrintStream(errors));
        assertEquals(3,code);
        assertTrue(errors.toString().contains("SKIPPED."));
        assertTrue(Files.isRegularFile(dest.resolve("WARNINGS.md")));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void alteredCohortFileFailsBeforeTheFit() throws Exception {
        Path a=Files.createDirectory(dir.resolve("cohort-a"));
        Files.writeString(a.resolve("worker.tsv"),"changed result");
        Files.writeString(a.resolve("worker-files.sha256"),"0".repeat(64)+"  worker.tsv\n");
        Path cohorts=Files.writeString(dir.resolve("cohorts.tsv"),"results\ncohort-a\ncohort-b\n");
        Path sets=Files.writeString(dir.resolve("sets.tsv"),"set\tchr\tpos\tref\talt\n");
        Path dest=dir.resolve("meta");
        assertEquals(2,MetaStaarCli.run(new String[]{"--method","meta","--sets",sets.toString(),
                    "--cohorts",cohorts.toString(),"--out",dest.toString()},System.out,System.err));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Worker file changed"));
        assertFalse(Files.exists(dest.resolve("results")));
    }
}
