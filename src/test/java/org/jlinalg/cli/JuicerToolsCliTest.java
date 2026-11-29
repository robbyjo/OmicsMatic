/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class JuicerToolsCliTest {
    @TempDir Path temporary;
    @Test void helpMakesMissingAndUnreportableAnalysesExplicit(){
        var output=new ByteArrayOutputStream();assertEquals(0,JuicerToolsCli.run(new String[]{"--help"},new PrintStream(output),System.err));String text=output.toString(StandardCharsets.UTF_8);assertTrue(text.contains("SKIP3/exit3"));assertTrue(text.contains("FAIL2/exit2"));assertTrue(text.contains("identical retained producing JAR"));assertTrue(text.contains("Default GPU HiCCUPS is skipped"));
    }
    @Test void publicDispatcherReachesTheTypedSourceWorkflow(){
        var output=new ByteArrayOutputStream();assertEquals(0,JLinAlgCli.run(new String[]{"juicer-tools","--help"},new PrintStream(output),System.err));assertTrue(output.toString(StandardCharsets.UTF_8).contains("Original BWA0.7.17-r1188"));
        output.reset();assertEquals(0,JLinAlgCli.run(new String[]{"--help"},new PrintStream(output),System.err));assertTrue(output.toString(StandardCharsets.UTF_8).contains("juicer-tools --help"));
    }
    @Test void exportedSetupContainsExactAssetsWithoutAnInstallation()throws Exception{
        Path out=temporary.resolve("setup");assertEquals(0,JuicerToolsCli.run(new String[]{"--export-setup",out.toString()},System.out,System.err));assertArrayEquals(JuicerRuntime.resource("LOCK.json"),Files.readAllBytes(out.resolve("LOCK.json")));assertEquals(JuicerRuntime.LOCK_PIN,NextflowFiles.pin(out.resolve("LOCK.json"),2097152,()->{}));assertTrue(Files.readString(out.resolve("SETUP-MANIFEST.json")).contains("\"installation_or_analysis_performed\":false"));assertTrue(Files.readString(out.resolve("WARNINGS.md")).startsWith("# SETUP EXPORT ONLY"));assertTrue(Files.readString(out.resolve("SETUP.md")).contains("Never install into that prefix again"));
    }
    @Test void existingOutputAndOriginalBytesArePreserved()throws Exception{
        Path out=Files.createDirectory(temporary.resolve("existing")),input=temporary.resolve("original.json");Files.writeString(input,"original\n");Files.writeString(out.resolve("unique.txt"),"keep\n");assertEquals(2,JuicerToolsCli.run(new String[]{"--request",input.toString(),"--out",out.toString()},System.out,new PrintStream(OutputStream.nullOutputStream())));assertEquals("original\n",Files.readString(input));assertEquals("keep\n",Files.readString(out.resolve("unique.txt")));assertFalse(Files.exists(out.resolve("FAILURE.json")));
    }
    @Test void unknownOrRepeatedOptionsCannotLaunchOrCreateOutputs(){
        Path out=temporary.resolve("not-created");var error=new ByteArrayOutputStream();assertEquals(2,JuicerToolsCli.run(new String[]{"--request","input","--out",out.toString(),"--out",out.toString()},System.out,new PrintStream(error)));assertFalse(Files.exists(out));assertTrue(error.toString(StandardCharsets.UTF_8).contains("REQUIRED ACTION"));
    }
    @Test void invalidSavedEvidenceProducesProminentFailureAndNoCompleteMarker()throws Exception{
        Path saved=Files.createDirectory(temporary.resolve("saved")),request=saved.resolve("request.json"),out=temporary.resolve("check");Files.writeString(request,"{}\n");var error=new ByteArrayOutputStream();assertEquals(2,JuicerToolsCli.run(new String[]{"--verify",saved.toString(),"--scratch",out.toString()},System.out,new PrintStream(error)));assertEquals("{}\n",Files.readString(request));assertTrue(Files.readString(out.resolve("WARNINGS.md")).startsWith("# FAIL2_NO_COMPLETE_JUICER_RESULT"));assertFalse(Files.exists(out.resolve("COMPLETED.json")));assertTrue(error.toString(StandardCharsets.UTF_8).contains("REQUIRED ACTION"));
    }
    @Test void portableRequestKeepsWholeDataAndOriginalDuplicateMode()throws Exception{
        Path request=temporary.resolve("request.json");Files.write(request,JuicerRuntime.resource("request-example.json"));var parsed=JuicerRequest.portable(request,temporary);assertEquals(JuicerRequest.Mode.FASTQ_TO_RAW_BP_MAPS,parsed.mode());assertEquals(1,parsed.libraries().size());assertEquals("HindIII",parsed.enzyme());var command=JuicerWorkflow.command(parsed,"/analysis","/runtime");assertFalse(command.contains("-S"));assertFalse(command.contains("-e"));assertFalse(command.contains("-f"));assertTrue(command.contains("/analysis/workspace/reference/fasta/complete-reference.fa"));assertTrue(command.contains("/analysis/workspace/sample"));
        Files.writeString(request,Files.readString(request).replace("WOBBLE4","EXACT"));var exact=JuicerWorkflow.command(JuicerRequest.portable(request,temporary),"/analysis","/runtime");assertEquals("-j",exact.get(exact.size()-1));
        Files.writeString(request,Files.readString(request).replace("FASTQ_TO_RAW_BP_MAPS","FASTQ_TO_NORMALIZED_BP_MAPS"));assertEquals(JuicerRequest.Mode.FASTQ_TO_NORMALIZED_BP_MAPS,JuicerRequest.portable(request,temporary).mode());
    }
    @Test void requestedUnqualifiedBranchesAreSkippedWithoutChangingTheRequest()throws Exception{
        Path request=temporary.resolve("unsupported.json");String original=new String(JuicerRuntime.resource("request-example.json"),StandardCharsets.UTF_8).replace("\"include_fragment_maps\": false","\"include_fragment_maps\": true");Files.writeString(request,original);assertThrows(NextflowProcess.Unavailable.class,()->JuicerRequest.portable(request,temporary));assertEquals(original,Files.readString(request));
        original=new String(JuicerRuntime.resource("request-example.json"),StandardCharsets.UTF_8).replace("FASTQ_TO_RAW_BP_MAPS","HICCUPS_CPU");Files.writeString(request,original);assertThrows(NextflowProcess.Unavailable.class,()->JuicerRequest.portable(request,temporary));assertEquals(original,Files.readString(request));
        original=new String(JuicerRuntime.resource("request-example.json"),StandardCharsets.UTF_8).replace("HindIII","NcoI");Files.writeString(request,original);assertThrows(NextflowProcess.Unavailable.class,()->JuicerRequest.portable(request,temporary));assertEquals(original,Files.readString(request));
    }
}
