package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class ScranWorkflowTest {
    @TempDir Path temporary;
    @SuppressWarnings("unchecked") Map<String,Object> request()throws Exception {
        return (Map<String,Object>)SimpleJson.parse(utf8(ScranRuntime.resource("request-example.json")));
    }
    int run(String...args)throws Exception {return ScranToolsCli.run(args,new PrintStream(new ByteArrayOutputStream()),new PrintStream(new ByteArrayOutputStream()));}

    @Test void exactSeparateSourceProfileAndAllExportAssetsArePresent()throws Exception {
        for(String name:ScranToolsCli.ASSETS)assertTrue(ScranRuntime.asset(name).bytes()>0,name);
        var lock=object(SimpleJson.parse(utf8(ScranRuntime.resource("LOCK.json"))));
        var edition=object(object(lock.get("editions")).get("1.34.0"));
        assertEquals("4.4.3",edition.get("r_version"));assertEquals(130,object(edition.get("packages")).size());
        assertEquals("1.34.0",object(edition.get("packages")).get("scran"));
        assertFalse(object(edition.get("packages")).containsKey("scDblFinder"));
        var archive=object(object(edition.get("archives")).get("scran"));
        assertEquals(ScranRuntime.asset("scran_1.34.0.tar.gz"),fingerprint(archive,8_388_608));
        assertEquals("3b7b4e1d827e79f063aed2c79b58f54106e059008c9dac4bcac89fb5cad625be",ScranRuntime.asset("scran_1.34.0.tar.gz").sha256());
    }
    @Test void setupExportWritesNewCompleteFilesWithoutInstallingOrOverwriting()throws Exception {
        Path out=temporary.resolve("setup");assertEquals(0,run("--export-setup",out.toString()));
        assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3/exit3"));
        for(String name:ScranToolsCli.ASSETS)assertArrayEquals(ScranRuntime.resource(name),Files.readAllBytes(out.resolve(name)));
        assertEquals(2,run("--export-setup",out.toString()));
    }
    @Test void originalVarianceRequestIsAcceptedWithExplicitPatientBlock()throws Exception {
        var d=request();assertDoesNotThrow(()->ScranRequest.validate(d));
        assertEquals("patient",d.get("block_column"));assertTrue(object(d.get("model_arguments")).isEmpty());
    }
    @Test void missingAndExtraRequestFieldsAreRefused()throws Exception {
        var missing=request();missing.remove("block_column");assertThrows(IOException.class,()->ScranRequest.validate(missing));
        var extra=request();extra.put("automatic_design",true);assertThrows(IOException.class,()->ScranRequest.validate(extra));
    }
    @Test void reportedOlderEditionsAreSkippedWithoutSilentVersionSubstitution()throws Exception {
        for(String version:List.of("1.28.2","1.30.2","1.99")) {
            var d=request();d.put("edition",version);assertThrows(NextflowProcess.Unavailable.class,()->ScranRequest.validate(d));
        }
    }
    @Test void sourceCallbacksAndExternalFeatureSubsetsAreExplicitlyUnsupported()throws Exception {
        for(String key:List.of("BPPARAM","subset.row","subset.fit")) {
            var d=request();d.put("model_arguments",Map.of(key,1));assertThrows(NextflowProcess.Unavailable.class,()->ScranRequest.validate(d));
        }
    }
    @Test void blockAndDesignCannotBeCombinedOrSilentlyRepaired()throws Exception {
        var d=request();d.put("design_columns",List.of("sv_group"));assertThrows(IOException.class,()->ScranRequest.validate(d));
        d.put("block_column",null);assertDoesNotThrow(()->ScranRequest.validate(d));
    }
    @Test void graphRequiresAWholeNamedReductionAndItsOwnOptions()throws Exception {
        var d=request();d.put("operation","SNN_GRAPH");d.put("assay",null);d.put("block_column",null);d.put("hvg_arguments",Map.of());d.put("reduced_dimension","PCA");d.put("graph_arguments",Map.of("k",10,"type","jaccard"));
        assertDoesNotThrow(()->ScranRequest.validate(d));d.put("assay","logcounts");assertThrows(IOException.class,()->ScranRequest.validate(d));
    }
    @Test void markerGroupsAndDirectionAreExplicitAndDoNotInferAuthorDesign()throws Exception {
        var d=request();d.put("operation","MARKERS");d.put("hvg_arguments",Map.of());d.put("groups_column","cell_type");d.put("marker_arguments",Map.of("direction","up"));assertDoesNotThrow(()->ScranRequest.validate(d));
        d.put("groups_column",null);assertThrows(IOException.class,()->ScranRequest.validate(d));
    }
    @Test void missingOrUnqualifiedExecutionPrerequisiteIsSkipWithProminentRemedy()throws Exception {
        Path file=temporary.resolve("request.json"),out=temporary.resolve("analysis");writeJson(file,request());
        var err=new ByteArrayOutputStream();assertEquals(3,ScranToolsCli.run(new String[]{"--request",file.toString(),"--out",out.toString()},new PrintStream(new ByteArrayOutputStream()),new PrintStream(err)));
        assertTrue(err.toString().contains("REQUIRED ACTION"));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("skip dependent analysis"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));
    }
    @Test void helpExplainsUnqualifiedScopeAndDoesNotStartR()throws Exception {
        var output=new ByteArrayOutputStream();assertEquals(0,ScranToolsCli.run(new String[]{"--help"},new PrintStream(output),new PrintStream(new ByteArrayOutputStream())));
        assertTrue(output.toString().contains("under qualification"));assertTrue(output.toString().contains("SKIP3/exit3"));
    }
}
