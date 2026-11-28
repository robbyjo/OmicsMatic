/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.io.CleanupMode;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionCliTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    record Run(int code,String out,String err) { }
    private Run run(String... args){var output=new ByteArrayOutputStream();var error=new ByteArrayOutputStream();int code=CaddPredictionCli.run(args,new PrintStream(output,true,StandardCharsets.UTF_8),new PrintStream(error,true,StandardCharsets.UTF_8));return new Run(code,output.toString(StandardCharsets.UTF_8),error.toString(StandardCharsets.UTF_8));}
    @Test void packagedCommandRouteDescribesSetupPredictionImmutableVerificationAndReplay(){
        var output=new ByteArrayOutputStream();var error=new ByteArrayOutputStream();int code=JLinAlgCli.run(new String[]{"cadd-prediction-tools","--help"},new PrintStream(output),new PrintStream(error));assertEquals(0,code);String text=output.toString(StandardCharsets.UTF_8);
        for(String option:new String[]{"--prepare-runtime","--prepare-reference","--request","--verify","--replay"})assertTrue(text.contains(option));assertTrue(text.contains("analysis never installs"));assertTrue(text.contains("saved private bundle unchanged"));
    }
    @Test void incompleteRepeatedOrUnknownOptionsFailBeforeCreatingAnyOutput(){
        for(String[] args:new String[][]{{},{"--request","a"},{"--request","a","--request","b","--out",temp.resolve("out").toString()},{"--request","a","--out",temp.resolve("out").toString(),"--drop-missing","true"}}){var r=run(args);assertEquals(2,r.code());assertTrue(r.err().contains("FAIL2"));}assertFalse(Files.exists(temp.resolve("out")));
    }
    @Test void existingDirectoryAndUnrelatedContentsArePreserved()throws Exception {
        Path out=Files.createDirectory(temp.resolve("existing")),original=out.resolve("original.txt");Files.writeString(original,"retain exact bytes");var r=run("--request","missing.json","--out",out.toString());assertEquals(2,r.code());assertEquals("retain exact bytes",Files.readString(original));assertEquals(1,Files.list(out).count());assertFalse(Files.exists(out.resolve("INVOCATION.json")));
    }
    @Test void missingOrForbiddenExactPrerequisiteIsSkip3WithProminentCauseAndAction()throws Exception {
        Path request=temp.resolve("request.json"),out=temp.resolve("skipped");var options=CaddPredictionRequestTest.request();options.put("input_vcf","/omicsmatic-test-missing-input-"+java.util.UUID.randomUUID()+".vcf");writeJson(request,options);var r=run("--request",request.toString(),"--out",out.toString());assertEquals(3,r.code());assertTrue(r.err().contains("SKIP3_DEPENDENT_PREDICTION_SKIPPED"));assertTrue(r.err().contains("WARNINGS / REQUIRED ACTIONS"));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("REQUIRED ACTION"));assertEquals(false,object(json(out.resolve("analysis-status.json"),1048576)).get("results_admitted"));assertFalse(Files.exists(out.resolve("capture-files.json")));
    }
    @Test void failedPortableVerificationPreservesSavedEvidenceAndUsesNewScratch()throws Exception {
        Path saved=Files.createDirectory(temp.resolve("incomplete-saved")),original=saved.resolve("original.txt"),scratch=temp.resolve("verification");Files.writeString(original,"unmodified failed evidence");Pin before=pin(original,100,()->{});var r=run("--verify",saved.toString(),"--scratch",scratch.toString());assertEquals(2,r.code());assertEquals(before,pin(original,100,()->{}));assertEquals(1,Files.list(saved).count());assertTrue(Files.isRegularFile(scratch.resolve("FAILURE.json")));assertTrue(Files.isRegularFile(scratch.resolve("WARNINGS.md")));assertTrue(Files.isRegularFile(scratch.resolve("verification/FAIL2.json")));
    }
}
