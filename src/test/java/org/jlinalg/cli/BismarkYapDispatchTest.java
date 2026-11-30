/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.junit.jupiter.api.Assertions.*;

class BismarkYapDispatchTest {
    @TempDir Path temp;
    record Invocation(int code,String out,String error) { }
    private static Invocation invoke(String...args){var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();int code=JLinAlgCli.run(args,new PrintStream(out),new PrintStream(err));return new Invocation(code,out.toString(StandardCharsets.UTF_8),err.toString(StandardCharsets.UTF_8));}
    @Test void publicHelpExactlyMatchesQualifiedStandaloneCommands() {
        for(String tool:List.of("bismark-tools","yap168-tools")) {
            var bytes=new ByteArrayOutputStream();var errors=new ByteArrayOutputStream();
            int code=tool.equals("bismark-tools")?BismarkToolsCli.run(new String[]{"--help"},new PrintStream(bytes),new PrintStream(errors)):Yap168ToolsCli.run(new String[]{"--help"},new PrintStream(bytes),new PrintStream(errors));
            var result=invoke(tool,"--help");assertEquals(code,result.code);assertEquals(bytes.toString(StandardCharsets.UTF_8),result.out);assertEquals(errors.toString(StandardCharsets.UTF_8),result.error);assertTrue(invoke("--help").out.contains(tool+" --help"));
        }
    }
    @Test void publicExampleKeepsExactTypedSourceProtocol()throws Exception {
        var result=invoke("yap168-tools","--example");assertEquals(0,result.code);assertArrayEquals(Yap168Runtime.asset("mapping-request-example.json"),result.out.getBytes(StandardCharsets.UTF_8));assertEquals("DEPOSITED_TEMPLATE",object(SimpleJson.parse(result.out)).get("engine_basis"));
        assertEquals(2,invoke("bismark-tools","--unknown").code);assertEquals(2,invoke("yap168-tools","--unknown").code);
    }
    @Test void publicSetupExportsExactSourcesWithoutInstalling()throws Exception {
        Path bismark=temp.resolve("bismark"),yap=temp.resolve("yap");assertEquals(0,invoke("bismark-tools","--export-setup",bismark.toString()).code);assertEquals(0,invoke("yap168-tools","--export-setup",yap.toString()).code);
        assertArrayEquals(BismarkRuntime.asset("prepare_runtime.py"),Files.readAllBytes(bismark.resolve("prepare_runtime.py")));assertArrayEquals(Yap168Runtime.asset("prepare_runtime.py"),Files.readAllBytes(yap.resolve("yap168-runtime/prepare_runtime.py")));
        for(Path root:List.of(bismark,yap)){assertFalse(Files.exists(root.resolve("COMPLETED.json")));assertEquals(false,object(json(root.resolve("EXPORT.json"),1000000)).get("analysis_performed"));}
    }
    @Test void missingPrerequisitesSkipWholeAnalysisAndExistingOutputRemainsUntouched()throws Exception {
        Path request=temp.resolve("missing.json"),result=temp.resolve("unavailable");Files.write(request,BismarkRuntime.asset("mapping-request-example.json"));var skipped=invoke("bismark-tools","--request",request.toString(),"--out",result.toString());assertEquals(3,skipped.code,skipped.error);assertTrue(skipped.error.contains("SKIP3"));assertFalse(Files.exists(result.resolve("COMPLETED.json")));
        Path existing=Files.createDirectory(temp.resolve("existing"));Files.writeString(existing.resolve("keep"),"unique");assertEquals(2,invoke("yap168-tools","--request",request.toString(),"--out",existing.toString()).code);assertEquals("unique",Files.readString(existing.resolve("keep")));assertFalse(Files.exists(existing.resolve("FAILURE.json")));
    }
}
