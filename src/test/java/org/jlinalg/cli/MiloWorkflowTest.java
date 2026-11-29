package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;
class MiloWorkflowTest {
    @TempDir Path temp;
    @SuppressWarnings("unchecked") Map<String,Object> request()throws Exception {return new LinkedHashMap<>((Map<String,Object>)SimpleJson.parse(new String(MiloRuntime.resource("request-example.json"),java.nio.charset.StandardCharsets.UTF_8)));}
    @Test void sourceProfilesContainBothExactOriginalArchives()throws Exception {
        var lock=object(SimpleJson.parse(new String(MiloRuntime.resource("LOCK.json"),java.nio.charset.StandardCharsets.UTF_8)));
        for(String version:List.of("1.8.1","2.0.0")){var entry=object(object(lock.get("editions")).get(version));assertEquals(MiloRuntime.asset("miloR_"+version+".tar.gz"),fingerprint(entry.get("archive"),8_388_608));assertEquals(version,object(entry.get("packages")).get("miloR"));}
    }
    @Test void setupExportsEveryRequiredAssetWithoutRunningAnalysis()throws Exception {
        Path out=temp.resolve("setup");assertEquals(0,MiloToolsCli.run(new String[]{"--export-setup",out.toString()},System.out,System.err));
        for(String n:MiloToolsCli.ASSETS)assertArrayEquals(MiloRuntime.resource(n),Files.readAllBytes(out.resolve(n)));assertFalse(Files.exists(out.resolve("bundle")));assertFalse(Files.exists(out.resolve("runtime-binding.json")));
    }
    @Test void missingRuntimeHasProminentSkipAndRequiredAction()throws Exception {
        var r=request();r.put("runtime_binding","/missing/milo-binding.json");r.put("sce_rds","/missing/sce.rds");Path p=temp.resolve("request.json");writeJson(p,r);Path out=temp.resolve("skipped");
        assertEquals(3,MiloToolsCli.run(new String[]{"--request",p.toString(),"--out",out.toString()},System.out,System.err));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(Files.exists(out.resolve("FAILURE.json")));
    }
    @Test void unknownScientificArgumentsAndNonfiniteOrPartialSettingsAreRefused()throws Exception {
        var r=request();r.put("silently_disable_offset",true);var unknown=r;assertThrows(IOException.class,()->MiloRequest.validate(unknown));
        r=request();r.put("proportion",0);var zero=r;assertThrows(IOException.class,()->MiloRequest.validate(zero));
        r=request();r.put("model_contrast","system('whoami')");var code=r;assertThrows(IOException.class,()->MiloRequest.validate(code));
        r=request();r.put("model_contrast","Sys.sleep(100)");var call=r;assertThrows(IOException.class,()->MiloRequest.validate(call));
    }
    @Test void glmmAndUnqualifiedEditionsSkipRatherThanPretendToFit()throws Exception {
        var r=request();r.put("edition","2.4.0");var edition=r;assertThrows(NextflowProcess.Unavailable.class,()->MiloRequest.validate(edition));
        r=request();r.put("design_formula","~Condition+(1|Patient)");var mixed=r;assertThrows(NextflowProcess.Unavailable.class,()->MiloRequest.validate(mixed));
    }
    @Test void invalidSavedBundleCannotReportCompletion()throws Exception {
        Path bundle=Files.createDirectory(temp.resolve("unsealed")),scratch=temp.resolve("verification");assertEquals(2,MiloToolsCli.run(new String[]{"--verify",bundle.toString(),"--scratch",scratch.toString()},System.out,System.err));assertFalse(Files.exists(scratch.resolve("COMPLETED.json")));assertTrue(Files.exists(scratch.resolve("FAILURE.json")));
    }
}
