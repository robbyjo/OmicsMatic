/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
class MsmcOriginalTest {
    @TempDir Path root;
    @Test void classicalSupportsPaperDefaultsAndPopulationLabels() throws Exception {
        assertEquals(List.of("-r","0.88","-I","0,1,4,5","-P","0,0,1,1","-R","-s"),
                MsmcOriginal.arguments(MsmcOriginal.CLASSIC, Map.of("rho-over-mu","0.88","fixed-recombination","true",
                        "indices","0,1,4,5","subpop-labels","0,0,1,1","skip-ambiguous","true"),8));
        assertThrows(IOException.class,()->MsmcOriginal.arguments(MsmcOriginal.CLASSIC,Map.of("indices","0-2,1-3"),4));
        assertThrows(IOException.class,()->MsmcOriginal.arguments(MsmcOriginal.CLASSIC,Map.of("quantile-boundaries","true"),4));
    }
    @Test void secondReleaseHandlesCrossPairsAndPreventsDuplicateOrUnobservablePairs() throws Exception {
        assertEquals(List.of("-i","2","-t","1","-p","3*2","-I","0-2,1-3","--quantileBoundaries"),
                MsmcOriginal.arguments(MsmcOriginal.SECOND,Map.of("iterations","2","threads","1","segments","3*2",
                        "indices","0-2,1-3","quantile-boundaries","true"),4));
        assertEquals(List.of("--fixedRecombination"),MsmcOriginal.arguments(MsmcOriginal.SECOND,Map.of("fixed-recombination","true"),4));
        for(String bad:List.of("0-2,2-0","1-1","0-4","2","0,0","0-2,1"))
            assertThrows(IOException.class,()->MsmcOriginal.arguments(MsmcOriginal.SECOND,Map.of("indices",bad),4));
        assertThrows(IOException.class,()->MsmcOriginal.arguments(MsmcOriginal.SECOND,Map.of("subpop-labels","0,0,1,1"),4));
    }
    @Test void dataChecksPositionsCallableBasesAndAlternativePhases() throws Exception {
        Path p=root.resolve("chr1.txt");
        Files.writeString(p,"1\t7\t5\t0011,1100\n1\t19\t11\t01?N\n");
        assertEquals(new MsmcOriginal.Input(4,2,1,1),MsmcOriginal.check(p));
        for(String invalid:List.of("1 4 5 01","1 4 1 01\n1 3 1 10","1 3 3 0011,010","1 3 3 01\n2 5 2 10")) {
            Files.writeString(p,invalid+"\n");
            assertThrows(IOException.class,()->MsmcOriginal.check(p));
        }
        Files.writeString(p,"");assertThrows(VariantScoreAnalysis.Unavailable.class,()->MsmcOriginal.check(p));
    }
    @Test void invalidTableAndUndefinedIntervalAreDistinguished() throws Exception {
        Path f=root.resolve("inference.final.txt");var warnings=new ArrayList<String>();
        String header="time_index\tleft_time_boundary\tright_time_boundary\tlambda_00\n";
        Files.writeString(f,header+"0\t0\t0.01\t2.3\n1\t0.01\tinf\tnan\n");
        assertEquals(2,MsmcOriginal.validateFinal(f,warnings));assertEquals(1,warnings.size());
        Files.writeString(f,header.replace("lambda_00","lambda")+"0\t0\tinf\t1.1\n");
        assertEquals(1,MsmcOriginal.validateFinal(f,warnings));
        Files.writeString(f,header);
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->MsmcOriginal.validateFinal(f,warnings));
        Files.writeString(f,header+"3\t0\tinf\t2\n");
        assertThrows(IOException.class,()->MsmcOriginal.validateFinal(f,warnings));
    }
    @Test void sourceBuildReceiptBindsSourceAndFullBinaryHash() throws Exception {
        String hash="a".repeat(64);
        Path p=root.resolve("PROVENANCE.json");
        Files.writeString(p,"""
                {"edition":"msmc-0.1.0","source_commit":"26733ca6e40e2995fdeb8a11e626a33db298c4b9",
                 "source_archive_sha256":"edfeb99680add89a6597707d8c523e1630ba1fc787ab6b71c28308a49e353b9c","sha256":"%s"}
                """.formatted(hash));
        MsmcOriginal.verifyBuildReceipt(p,hash,hash);
        assertThrows(IOException.class,()->MsmcOriginal.verifyBuildReceipt(p,hash,"b".repeat(64)));
        Files.writeString(p,"{}");
        assertThrows(IOException.class,()->MsmcOriginal.verifyBuildReceipt(p,hash,hash));
    }
    @Test void missingRuntimeHasActionableSkipWithoutFittedFiles() throws Exception {
        Path folder=root.resolve("new");
        try(var log=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,MsmcOriginal.run(new String[]{"infer-original","--edition",MsmcOriginal.CLASSIC,
                    "--input-list","x","--out",folder.toString()},log,log));
        }
        assertTrue(Files.readString(folder.resolve("WARNINGS.md")).contains("--executable"));
        assertFalse(Files.exists(folder.resolve("inference.final.txt")));
    }
}
