/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseToolsCliTest {
    @TempDir Path temporary;
    private int run(String... args) { return GlimpseToolsCli.run(args,new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream())); }
    @Test void helpAndSetupExportDoNotInstallOrAnalyze()throws Exception {
        assertEquals(0,run("--help"));Path out=temporary.resolve("setup");assertEquals(0,run("--export-setup",out.toString()));
        assertTrue(Files.isRegularFile(out.resolve("EXPORT.json")));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertFalse(Files.exists(out.resolve("runtime-binding.json")));
        for(String edition:List.of("1.1.1","2.0.1")) {
            String raw=Files.readString(out.resolve("request-"+edition+"-example.json"));Object data=NextflowParameters.parse(raw,5000000,1000000);var request=GlimpseRequest.parse(paths(data));assertEquals(edition,request.edition());assertEquals(1,request.tasks().size());
        }
    }
    private Object paths(Object value) {
        if(value instanceof String s&&s.startsWith("/"))return temporary.resolve("literal").resolve(s.substring(1)).toAbsolutePath().normalize().toString();
        if(value instanceof Map<?,?> map) { var result=new LinkedHashMap<String,Object>();for(var entry:map.entrySet())result.put((String)entry.getKey(),paths(entry.getValue()));return result; }
        if(value instanceof List<?> list)return list.stream().map(this::paths).toList();return value;
    }
    @Test void existingOutputAndUniqueLocalFilesAreNeverOverwritten()throws Exception {
        Path out=Files.createDirectory(temporary.resolve("existing"));Files.writeString(out.resolve("unique.txt"),"keep");assertEquals(2,run("--export-setup",out.toString()));assertEquals("keep",Files.readString(out.resolve("unique.txt")));
    }
    @Test void malformedRequestsProduceProminentFailureAndNoCompletedPrefix()throws Exception {
        Path req=temporary.resolve("bad.json"),out=temporary.resolve("failed");Files.writeString(req,"{}");assertEquals(2,run("--request",req.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md"),StandardCharsets.UTF_8).contains("FAIL2 - NO COMPLETE RESULT"));assertTrue(Files.isRegularFile(out.resolve("FAILURE.json")));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
    }
    @Test void duplicateOrUnknownOptionsDoNotCreateAnOutput() {
        Path out=temporary.resolve("not-created");assertEquals(2,run("--request","a","--out",out.toString(),"--request","b"));assertFalse(Files.exists(out));
    }
}
