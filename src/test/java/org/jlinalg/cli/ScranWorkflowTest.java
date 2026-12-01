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
        var editions=object(lock.get("editions"));assertEquals(ScranRuntime.EDITIONS,editions.keySet());
        for(String version:ScranRuntime.EDITIONS) {
            var edition=object(editions.get(version));
            assertEquals("4.4.3",edition.get("r_version"));assertEquals(version.equals("1.34.0")?130:132,object(edition.get("packages")).size());
            assertEquals(version,object(edition.get("packages")).get("scran"));
            assertFalse(object(edition.get("packages")).containsKey("scDblFinder"));
            var archive=object(object(edition.get("archives")).get("scran"));
            assertEquals("scran_"+version+".tar.gz",archive.get("name"));
            assertEquals(ScranRuntime.asset("scran_"+version+".tar.gz"),fingerprint(archive,8_388_608));
            if(!version.equals("1.34.0")) {
                assertEquals("1.28.1",object(edition.get("packages")).get("DelayedMatrixStats"));
                assertEquals("1.18.0",object(edition.get("packages")).get("sparseMatrixStats"));
                assertEquals(List.of("sparseMatrixStats","DelayedMatrixStats"),strings(edition.get("source_dependency_install_order")));
            }
        }
        assertEquals("adcae27f5a2411c86b5781c9d3d8fef4ecfd675e4e004fd1957a6747822e45d1",ScranRuntime.asset("scran_1.28.2.tar.gz").sha256());
        assertEquals("7adf3d32a8dabecc4ebe08bc076604d98a372a5330b8cef5eac8a2d63c296419",ScranRuntime.asset("scran_1.30.2.tar.gz").sha256());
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
    @Test void allReportedEditionsAreExplicitAndUnknownEditionsAreSkipped()throws Exception {
        for(String version:ScranRuntime.EDITIONS) {
            var d=request();d.put("edition",version);assertDoesNotThrow(()->ScranRequest.validate(d));
            assertEquals(version,d.get("edition"));
        }
        var d=request();d.put("edition","9.99.0");assertThrows(NextflowProcess.Unavailable.class,()->ScranRequest.validate(d));
    }
    @Test void runtimeBindingCannotSubstituteAnotherReportedEdition()throws Exception {
        var declaration=new LinkedHashMap<String,Object>();
        declaration.put("kind","BOUND_ORIGINAL_SCRAN_R_WORKFLOW");
        declaration.put("rscript","/private/contained/bin/Rscript");declaration.put("runtime_home","/private/contained");
        declaration.put("runtime_files",Map.of());declaration.put("host_files",Map.of());
        declaration.put("probe",Map.of("bytes",1,"sha256","0".repeat(64)));
        declaration.put("installation_performed",false);declaration.put("old_reports_refreshed",false);
        var assets=new HashMap<String,Object>();
        for(String name:List.of("LOCK.json","bind_runtime.py","probe.R","original_guard.R")) {
            var identity=ScranRuntime.asset(name);assets.put(name,Map.of("bytes",identity.bytes(),"sha256",identity.sha256()));
        }
        declaration.put("profile",assets.get("LOCK.json"));declaration.put("binder",assets.get("bind_runtime.py"));
        declaration.put("probe_assets",Map.of("probe.R",assets.get("probe.R"),"original_guard.R",assets.get("original_guard.R")));
        for(String requested:ScranRuntime.EDITIONS)for(String bound:ScranRuntime.EDITIONS) {
            declaration.put("edition",bound);
            if(requested.equals(bound))assertDoesNotThrow(()->ScranRuntime.verifyDeclaration(declaration,requested));
            else assertThrows(NextflowProcess.Unavailable.class,()->ScranRuntime.verifyDeclaration(declaration,requested));
            assertEquals(bound,declaration.get("edition"));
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
