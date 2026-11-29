package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProSetupTest {
    @TempDir Path temporary;
    @Test void exportContainsCompleteFrozenFamiliesAndNoInstallationOrAnalysis()throws Exception{HicProSetup.exportInto(temporary,()->{});assertEquals(260,Files.readAllLines(temporary.resolve("DEPENDENCIES.explicit")).size());assertEquals(5,Files.readAllLines(temporary.resolve("BUILD_HELPERS.explicit")).size());assertEquals(HicProRuntime.LOCK_PIN,NextflowFiles.pin(temporary.resolve("LOCK.json"),1048576,()->{}));var manifest=NextflowFiles.object(NextflowFiles.json(temporary.resolve("SETUP-MANIFEST.json"),1048576));assertEquals(false,manifest.get("analysis_executed"));assertEquals(false,manifest.get("software_downloaded_or_installed"));assertEquals(false,manifest.get("old_reports_refreshed"));assertTrue(Files.readString(temporary.resolve("SETUP.md")).contains("SKIP3"));}
    @Test void exportNeverOverwritesExistingUniqueLocalBytes()throws Exception{Files.writeString(temporary.resolve("LOCK.json"),"unique existing bytes\n");assertThrows(IOException.class,()->HicProSetup.exportInto(temporary,()->{}));assertEquals("unique existing bytes\n",Files.readString(temporary.resolve("LOCK.json")));}
    @Test void setupExportWorksOnEitherHostWithoutStartingRuntime()throws Exception{Path output=temporary.resolve("export");int result=HicProToolsCli.run(new String[]{"--export-setup",output.toString()},new PrintStream(OutputStream.nullOutputStream()),System.err);assertEquals(0,result);assertTrue(Files.isRegularFile(output.resolve("bind_runtime.py")));assertTrue(Files.readString(output.resolve("COMPLETED.json")).contains("PASS_HICPRO_SETUP_EXPORT_ONLY"));}
    @Test void exportedCompleteExampleSchemaParsesPortablyWithoutExecutingAnAnalysis()throws Exception{HicProSetup.exportInto(temporary,()->{});var request=HicProRequest.portable(temporary.resolve("request-example.json"),temporary);assertEquals(HicProRequest.Protocol.DNASE,request.science().protocol());assertEquals(2,request.samples().size());assertEquals(3,request.samples().stream().mapToInt(s->s.libraries().size()).sum());assertTrue(request.reference().label().startsWith("EXAMPLE ONLY:"));}
}
