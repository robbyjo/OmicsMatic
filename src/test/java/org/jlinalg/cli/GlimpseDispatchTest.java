/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseDispatchTest {
    @TempDir Path temporary;
    @Test void regularCommandReachesTheOriginalCohortInterfaceAndDevelopmentWarning() {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"glimpse-tools","--help"},new PrintStream(out),new PrintStream(err)),err.toString());
        String text=out.toString(StandardCharsets.UTF_8);
        assertTrue(text.contains("GLIMPSE"));assertTrue(text.contains("under development"));assertTrue(text.contains("--request"));assertTrue(text.contains("SKIP3/exit3"));assertTrue(text.contains("FAIL2/exit2"));
    }
    @Test void regularHelpListsTheNewCommand() {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"--help"},new PrintStream(out),new PrintStream(err)),err.toString());
        assertTrue(out.toString(StandardCharsets.UTF_8).contains("glimpse-tools --help"));
    }
    @Test void publicExportContainsEveryOriginalPinnedSetupAssetAndBothRequests()throws Exception {
        Path destination=temporary.resolve("setup");var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(0,JLinAlgCli.run(new String[]{"glimpse-tools","--export-setup",destination.toString()},new PrintStream(out),new PrintStream(err)),err.toString());
        for(String name:List.of("PROFILES.json","prepare_runtime.py","LICENSE-GLIMPSE-1.1.1.txt","LICENSE-GLIMPSE-2.0.1.txt","request-1.1.1-example.json","request-2.0.1-example.json"))
            assertArrayEquals(GlimpseRuntime.asset(name),Files.readAllBytes(destination.resolve(name)));
        assertTrue(Files.isRegularFile(destination.resolve("EXPORT.json")));assertFalse(Files.exists(destination.resolve("COMPLETED.json")));
    }
    @Test void latePublicRequestParsingFailureRetainsClearActionAndNoCompletedPrefix()throws Exception {
        Path request=temporary.resolve("request.json"),output=temporary.resolve("failed");Files.writeString(request,"{invalid}");
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        assertEquals(2,JLinAlgCli.run(new String[]{"glimpse-tools","--request",request.toString(),"--out",output.toString()},new PrintStream(out),new PrintStream(err)));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2 - NO COMPLETE RESULT"));
        assertTrue(Files.isRegularFile(output.resolve("FAILURE.json")));assertFalse(Files.exists(output.resolve("COMPLETED.json")));
    }
}
