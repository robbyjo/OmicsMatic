/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.NextflowFiles.*;

class CaddPredictionPayloadTest {
    @TempDir(cleanup=CleanupMode.NEVER) Path directory;
    Map<String,Path> roots()throws IOException {
        var result=new TreeMap<String,Path>();
        for(String name:List.of("science","engine","manager")){Path root=Files.createDirectory(directory.resolve(name));Files.createDirectory(root.resolve("empty"));Files.write(root.resolve("payload"),new byte[]{0,1,2,3});result.put(name,root);}
        return result;
    }
    static CaddPredictionPayload.Limits limits(){return new CaddPredictionPayload.Limits(10000,10000,100);}
    @Test void includesEveryRoleFileByteAndEmptyDirectory()throws Exception {
        var roots=roots();var snapshot=CaddPredictionPayload.capture(roots,limits(),()->{});
        assertEquals(Set.of("science","engine","manager"),snapshot.keySet());
        for(Object role:snapshot.values())assertEquals(2,list(object(role).get("entries")).size());
        CaddPredictionPayload.verify(roots,snapshot,limits(),()->{});
    }
    @Test void sameLengthByteChangeAndNewCodeCannotPassSavedBinding()throws Exception {
        var roots=roots();var snapshot=CaddPredictionPayload.capture(roots,limits(),()->{});
        Files.write(roots.get("science").resolve("payload"),new byte[]{0,1,2,4});
        assertThrows(IOException.class,()->CaddPredictionPayload.verify(roots,snapshot,limits(),()->{}));
        Files.write(roots.get("science").resolve("payload"),new byte[]{0,1,2,3});Files.writeString(roots.get("engine").resolve("unexpected.py"),"shadow module");
        assertThrows(IOException.class,()->CaddPredictionPayload.verify(roots,snapshot,limits(),()->{}));
    }
    @Test void missingPayloadAndEmptyDirectoriesCannotPassSavedBinding()throws Exception {
        var roots=roots();var snapshot=CaddPredictionPayload.capture(roots,limits(),()->{});
        Files.delete(roots.get("science").resolve("empty"));assertThrows(IOException.class,()->CaddPredictionPayload.verify(roots,snapshot,limits(),()->{}));
        Files.createDirectory(roots.get("science").resolve("empty"));Files.delete(roots.get("manager").resolve("payload"));assertThrows(IOException.class,()->CaddPredictionPayload.verify(roots,snapshot,limits(),()->{}));
    }
    @Test void wholePopulationFileAndByteCapacitiesRefuseRatherThanSubset()throws Exception {
        var roots=roots();
        for(var cap:List.of(new CaddPredictionPayload.Limits(3,100,100),new CaddPredictionPayload.Limits(100,11,100),new CaddPredictionPayload.Limits(100,100,5)))
            assertThrows(IOException.class,()->CaddPredictionPayload.capture(roots,cap,()->{}));
    }
    @Test void omittedAndOverlappingRuntimeRolesAreRejected()throws Exception {
        var roots=roots();var omitted=new TreeMap<>(roots);omitted.remove("manager");assertThrows(IOException.class,()->CaddPredictionPayload.capture(omitted,limits(),()->{}));
        var overlap=new TreeMap<>(roots);overlap.put("manager",roots.get("science").resolve("empty"));assertThrows(IOException.class,()->CaddPredictionPayload.capture(overlap,limits(),()->{}));
    }
    @Test void cancellationCannotReturnPartialCompleteCensus()throws Exception {
        var roots=roots();int[] checks={0};assertThrows(IllegalStateException.class,()->CaddPredictionPayload.capture(roots,limits(),()->{if(++checks[0]>3)throw new IllegalStateException("cancelled");}));
    }
}
