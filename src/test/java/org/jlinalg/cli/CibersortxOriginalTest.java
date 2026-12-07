/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CibersortxOriginalTest {
    @TempDir Path temp;
    @Test void batchOptionsRetainRealSourceGepAndPermutationInputs() {
        var o = Map.of("signature","sig","mixture","mix","source-geps","singlecell","mode","B","permutations","100");
        var args = CibersortxOriginal.arguments(false,o);
        assertEquals("/src/data/sourceGEPs.txt",args.get(args.indexOf("--sourceGEPs")+1));
        assertEquals("100",args.get(args.indexOf("--perm")+1));
        assertEquals("TRUE",args.get(args.indexOf("--rmbatchBmode")+1));
        assertEquals("FALSE",args.get(args.indexOf("--QN")+1));
        var p148 = CibersortxOriginal.arguments(false,Map.of("signature","sig","mixture","mix","mode","B"));
        assertEquals("/src/data/signature.txt",p148.get(p148.indexOf("--sourceGEPs")+1));
        assertThrows(IllegalArgumentException.class,() -> CibersortxOriginal.arguments(false,Map.of("signature","s","mixture","m","source-geps","g")));
    }
    @Test void signatureOptionsAreBoundedAndSingleCell() {
        var args=CibersortxOriginal.arguments(true,Map.of("reference","cells"));
        assertEquals("TRUE",args.get(args.indexOf("--single_cell")+1));
        assertEquals("0.75",args.get(args.indexOf("--fraction")+1));
        assertThrows(IllegalArgumentException.class,() -> CibersortxOriginal.arguments(true,Map.of("reference","cells","max-genes","2")));
    }
    @Test void bindExistingImageAndSupplyCredentialsOnlyAtRuntime() throws Exception {
        var opts=List.of("--mixture","/src/data/mixture.txt");
        var docker=CibersortxOriginal.command(true,"docker","test-scope",temp,temp,CibersortxOriginal.IMAGE,opts);
        assertTrue(docker.contains("--pull=never"));
        assertTrue(docker.contains("--log-driver=none"));
        assertTrue(docker.contains(CibersortxOriginal.IMAGE));
        assertTrue(docker.contains("-i"));
        assertFalse(CibersortxOriginal.builder(docker).environment().keySet().stream()
            .anyMatch(k->k.toUpperCase(Locale.ROOT).contains("CIBERSORTX")));
        if (temp.toAbsolutePath().toString().contains(":")) {
            assertThrows(java.io.IOException.class,()->CibersortxOriginal.command(false,"apptainer","unused",temp,temp,"trusted.sif",opts));
            return;
        }
        var sif=CibersortxOriginal.command(false,"apptainer","unused",temp,temp,"trusted.sif",opts);
        assertTrue(sif.contains("--cleanenv"));
        assertTrue(sif.contains("trusted.sif"));
        assertFalse(sif.contains("--pull=never"));
    }
}
