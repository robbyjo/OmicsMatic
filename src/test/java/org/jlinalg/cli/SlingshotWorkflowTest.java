package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;
class SlingshotWorkflowTest {
    @TempDir Path temp;
    @SuppressWarnings("unchecked") Map<String,Object> request()throws Exception{return new LinkedHashMap<>((Map<String,Object>)SimpleJson.parse(new String(SlingshotRuntime.resource("request-example.json"),java.nio.charset.StandardCharsets.UTF_8)));}
    @Test void sourceProfilePinsAllThreeOriginalEditionsAndTheMissingRuntimeDependencies()throws Exception{
        var lock=object(SimpleJson.parse(new String(SlingshotRuntime.resource("LOCK.json"),java.nio.charset.StandardCharsets.UTF_8)));var entry=object(object(lock.get("editions")).get("2.10.0"));
        for(var row:object(entry.get("archives")).values()){var a=object(row);assertEquals(SlingshotRuntime.asset(text(a.get("name"))),fingerprint(a,8_388_608));}
        var packages=object(entry.get("packages"));assertEquals("2.10.0",packages.get("slingshot"));assertEquals("1.10.1",packages.get("TrajectoryUtils"));assertEquals("2.1.6",packages.get("princurve"));assertEquals("1.24.0",packages.get("DelayedMatrixStats"));assertEquals("1.14.0",packages.get("sparseMatrixStats"));
    }
    @Test void setupExportsEveryAssetWithoutInstallingOrRunningAnalysis()throws Exception{
        Path out=temp.resolve("setup");assertEquals(0,SlingshotToolsCli.run(new String[]{"--export-setup",out.toString()},System.out,System.err));for(String n:SlingshotToolsCli.ASSETS)assertArrayEquals(SlingshotRuntime.resource(n),Files.readAllBytes(out.resolve(n)));assertFalse(Files.exists(out.resolve("bundle")));assertFalse(Files.exists(out.resolve("runtime-binding.json")));
    }
    @Test void missingRuntimeReturnsProminentSkipWithRequiredAction()throws Exception{
        var r=request();r.put("runtime_binding","/missing/slingshot-binding.json");r.put("embedding_labels_rds","/missing/whole-input.rds");Path p=temp.resolve("request.json");writeJson(p,r);Path out=temp.resolve("skipped");assertEquals(3,SlingshotToolsCli.run(new String[]{"--request",p.toString(),"--out",out.toString()},System.out,System.err));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(Files.exists(out.resolve("FAILURE.json")));
    }
    @Test void unknownOrPartialSettingsCannotChangeScientificBehavior()throws Exception{
        var r=request();r.put("silently_increase_iterations",true);var unknown=r;assertThrows(IOException.class,()->SlingshotRequest.validate(unknown));r=request();r.remove("start_clusters");var partial=r;assertThrows(IOException.class,()->SlingshotRequest.validate(partial));r=request();r.put("start_clusters",List.of("a","a"));var dup=r;assertThrows(IOException.class,()->SlingshotRequest.validate(dup));r=request();r.put("convergence_threshold",0);var zero=r;assertThrows(IOException.class,()->SlingshotRequest.validate(zero));
    }
    @Test void unqualifiedEditionOrMetricIsSkippedExplicitly()throws Exception{
        var r=request();r.put("edition","2.12.0");var edition=r;assertThrows(NextflowProcess.Unavailable.class,()->SlingshotRequest.validate(edition));r=request();r.put("distance_method","mnn");var metric=r;assertThrows(NextflowProcess.Unavailable.class,()->SlingshotRequest.validate(metric));
    }
    @Test void invalidSavedCaptureCannotReportCompletion()throws Exception{
        Path source=Files.createDirectory(temp.resolve("unsealed")),scratch=temp.resolve("verification");assertEquals(2,SlingshotToolsCli.run(new String[]{"--verify",source.toString(),"--scratch",scratch.toString()},System.out,System.err));assertFalse(Files.exists(scratch.resolve("COMPLETED.json")));assertTrue(Files.exists(scratch.resolve("FAILURE.json")));
    }
}
