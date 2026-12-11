/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PyCisTargetCliTest {
    @TempDir Path tmp;

    @Test void globalHelpExposesEveryOperation() {
        var bytes=new ByteArrayOutputStream();
        var stream=new PrintStream(bytes);
        for (String op:new String[]{"map","dem","study","original"}) {
            assertEquals(0,JLinAlgCli.run(new String[]{"pycistarget",op,"--help","--no-config","--no-log"},stream,stream));
            assertTrue(bytes.toString().contains("pycistarget "+op),op);
            bytes.reset();
        }
    }

    @Test void missingOriginalInterpreterSkipsThroughTheGlobalEntryPoint() throws Exception {
        var bytes=new ByteArrayOutputStream();
        var stream=new PrintStream(bytes);
        Path missing=tmp.resolve("missing"),output=tmp.resolve("result");
        int exit=JLinAlgCli.run(new String[]{"pycistarget","original","--method","dem","--sets",missing.toString(),
                "--database",missing.toString(),"--annotations",missing.toString(),"--python",tmp.resolve("no-python").toString(),
                "--out",output.toString(),"--no-config","--no-log"},stream,stream);
        assertEquals(3,exit,bytes.toString());
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(output.resolve("summary.tsv")));
    }
}
