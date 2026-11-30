/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WhatsHapDispatchTest {
    @TempDir Path temporary;
    @Test void publicHelpReachesTheOriginalCohortInterface() {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"whatshap-tools","--help"},new PrintStream(out),new PrintStream(err)),err.toString());
        String text=out.toString(StandardCharsets.UTF_8);assertTrue(text.contains("WhatsHap"));assertTrue(text.contains("--request"));assertTrue(text.contains("SKIP3/exit3"));
    }
    @Test void publicSetupExportPreservesEveryPackagedAssetAndRunsNoAnalysis() throws Exception {
        Path target=temporary.resolve("setup");var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"whatshap-tools","--export-setup",target.toString()},new PrintStream(out),new PrintStream(err)),err.toString());
        for(String name:List.of("PROFILES.json","prepare_runtime.py","workflow_transport.py","request-example.json","LICENSE-WhatsHap.txt"))assertArrayEquals(WhatsHapRuntime.asset(name),Files.readAllBytes(target.resolve(name)));
        assertFalse(Files.exists(target.resolve("COMPLETED.json")));assertTrue(Files.exists(target.resolve("EXPORT.json")));
    }
    @Test void publicInvalidRequestPreservesFailureAndNoCompletedPrefix() throws Exception {
        Path request=temporary.resolve("request.json"),output=temporary.resolve("failed");Files.writeString(request,"{invalid}");var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(2,JLinAlgCli.run(new String[]{"whatshap-tools","--request",request.toString(),"--out",output.toString()},new PrintStream(out),new PrintStream(err)));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2 - NO COMPLETE RESULT"));assertFalse(Files.exists(output.resolve("COMPLETED.json")));
    }
}
