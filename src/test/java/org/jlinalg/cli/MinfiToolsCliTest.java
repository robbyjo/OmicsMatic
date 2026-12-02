/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MinfiToolsCliTest {
    @TempDir Path temp;
    private record Reply(int code,String output,String errors) { }
    private Reply run(String...args) throws Exception {
        var out=new ByteArrayOutputStream();var err=new ByteArrayOutputStream();
        try(var output=new PrintStream(out,true,StandardCharsets.UTF_8);var errors=new PrintStream(err,true,StandardCharsets.UTF_8)) {
            int code=JLinAlgCli.run(args,output,errors);return new Reply(code,out.toString(StandardCharsets.UTF_8),err.toString(StandardCharsets.UTF_8));
        }
    }
    @Test void rootCommandDocumentsOfflineExecutionAndFailureActions() throws Exception {
        Reply reply=run("minfi-tools","--help");assertEquals(0,reply.code());
        for(String expected:new String[]{"--export-preparation","--replay-original","--verify","SKIP3","FAIL2","No analysis command downloads or installs"})assertTrue(reply.output().contains(expected),expected);
    }
    @Test void exportContainsCompleteFrozenReferencesAndOriginalBridge() throws Exception {
        Path output=temp.resolve("preparation");Reply reply=run("minfi-tools","--export-preparation",output.toString());assertEquals(0,reply.code(),reply.errors());
        for(String name:new String[]{"prepare_runtime.py","prepare_runtime.R","preprocess.py","preprocess.R","RUNTIME-BASE.json","REFERENCES.json","REFERENCE-GCS.json","README.md"}) {
            byte[] expected=MinfiToolsCli.class.getResourceAsStream("/org/jlinalg/omics/minfi140/"+name).readAllBytes();assertArrayEquals(expected,Files.readAllBytes(output.resolve(name)),name);
        }
        assertFalse(Files.exists(output.resolve("library")));assertFalse(Files.exists(output.resolve("COMPLETED.json")));
        assertEquals(2,run("minfi-tools","--export-preparation",output.toString()).code());
    }
    @Test void duplicateUnknownAndIncompleteRequestsDoNotCreateOutputs() throws Exception {
        Path output=temp.resolve("not-created");
        assertEquals(2,run("minfi-tools","--profile","raw","--profile","noob","--out",output.toString()).code());
        assertEquals(2,run("minfi-tools","--unknown","x","--out",output.toString()).code());
        assertEquals(2,run("minfi-tools","--runtime").code());assertFalse(Files.exists(output));
    }
    @Test void noCompletionMarkerMeansNoPortableAdmission() throws Exception {
        Path output=Files.createDirectory(temp.resolve("incomplete"));
        Reply reply=run("minfi-tools","--verify",output.toString());assertEquals(2,reply.code());assertTrue(reply.errors().contains("FAIL2"));
        assertFalse(Files.exists(output.resolve("COMPLETED.json")));
    }
}
