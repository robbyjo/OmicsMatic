/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionBundleTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path temp;
    @Test void exactMemberCapacityReservesSealAndRemainsIdenticalBeforeAndAfterSealing()throws Exception {
        var options=CaddPredictionRequestTest.request();var process=new LinkedHashMap<String,Object>();for(var item:object(options.get("process_limits")).entrySet())process.put(text(item.getKey()),item.getValue());process.put("file_count",4);options.put("process_limits",process);var r=CaddPredictionRequest.parse(options);
        Path root=Files.createDirectory(temp.resolve("bundle"));Files.createDirectory(root.resolve("empty"));Files.writeString(root.resolve("original"),"complete original bytes");var before=CaddPredictionBundle.files(root,r,()->{});CaddPredictionBundle.seal(root,r,()->{});assertEquals(before,CaddPredictionBundle.files(root,r,()->{}));
        Files.writeString(root.resolve("unlisted"),"extra");assertThrows(IOException.class,()->CaddPredictionBundle.files(root,r,()->{}));
    }
    @Test void portableVerificationNeverCreatesScratchInsideSavedEvidence()throws Exception {
        Path root=Files.createDirectory(temp.resolve("saved")),original=root.resolve("original");Files.writeString(original,"preserve exact bytes");Pin before=pin(original,100,()->{});assertThrows(IOException.class,()->CaddPredictionBundle.verify(root,root.resolve("scratch"),()->{}));assertFalse(Files.exists(root.resolve("scratch")));assertEquals(before,pin(original,100,()->{}));
    }
    @Test void integritySealBytesCannotExceedTheWholeRetainedEvidenceBudget()throws Exception {
        var options=CaddPredictionRequestTest.request();options.put("maximum_workspace_bytes",3);var r=CaddPredictionRequest.parse(options);Path root=Files.createDirectory(temp.resolve("exact-byte-boundary"));Files.write(root.resolve("original"),new byte[]{1,2,3});
        assertEquals(1,CaddPredictionBundle.files(root,r,()->{}).size());var failure=assertThrows(IOException.class,()->CaddPredictionBundle.seal(root,r,()->{}));assertTrue(failure.getMessage().contains("including its integrity seal"));assertFalse(Files.exists(root.resolve("capture-files.json")));assertArrayEquals(new byte[]{1,2,3},Files.readAllBytes(root.resolve("original")));
    }
}
