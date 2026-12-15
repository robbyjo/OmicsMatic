/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class HarmonyPytorchOriginalTest {
    @TempDir Path temp;

    @Test void defaultsToStudyEditionAndPreservesJointBatchOrder() {
        var flags=HarmonyPytorchOriginal.arguments(Map.of("batch-cols","donor, site","h5ad","atlas.h5ad"));
        assertEquals("0.1.7",flags.get(flags.indexOf("--edition")+1));
        assertEquals("donor,site",flags.get(flags.indexOf("--batch-cols")+1));
        assertEquals("X_pca",flags.get(flags.indexOf("--use-rep")+1));
        assertFalse(flags.contains("--n-clusters"));
        assertFalse(flags.contains("--use-gpu"));
    }

    @Test void passesOriginalCorrectionAndStochasticSettingsAsSeparateArguments() {
        var flags=HarmonyPytorchOriginal.arguments(Map.of("edition","0.1.8","batch-cols","batch","cell-col","barcode",
                "n-clusters","3","n-jobs","1","random-state","29","correction-method","original","use-gpu","true"));
        assertEquals("0.1.8",flags.get(flags.indexOf("--edition")+1));
        assertEquals("barcode",flags.get(flags.indexOf("--cell-col")+1));
        assertEquals("original",flags.get(flags.indexOf("--correction-method")+1));
        assertEquals("29",flags.get(flags.indexOf("--random-state")+1));
        assertTrue(flags.contains("--use-gpu"));
    }

    @Test void rejectsInvalidNumericsEditionsAndMixedInputSources() {
        for (var change:java.util.List.of(Map.of("edition","0.1.6"),Map.of("batch-cols","donor,donor"),Map.of("batch-cols","batch,"),
                Map.of("n-jobs","0"),Map.of("sigma","0"),Map.of("block-proportion","1.1"),Map.of("tol-harmony","NaN"),
                Map.of("n-clusters","0"),Map.of("correction-method","unknown"),Map.of("h5ad","foo","metadata","m"),
                Map.of("use-rep","X_pca"))) {
            var options=new HashMap<String,String>();options.put("batch-cols","batch");options.putAll(change);
            assertThrows(IllegalArgumentException.class,()->HarmonyPytorchOriginal.arguments(options));
        }
    }

    @Test void pairedClassifierInputsAndFixedFiveVotersPreserveTheReferenceContract() {
        var good=Map.of("batch-cols","donor","reference","r","levels","l","n-neighbors","15","weights","distance");
        var args=HarmonyPytorchOriginal.arguments(good);
        assertEquals("15",args.get(args.indexOf("--n-neighbors")+1));
        assertEquals("distance",args.get(args.indexOf("--weights")+1));
        assertThrows(IllegalArgumentException.class,()->HarmonyPytorchOriginal.arguments(Map.of("batch-cols","x","reference","r")));
        assertThrows(IllegalArgumentException.class,()->HarmonyPytorchOriginal.arguments(Map.of("batch-cols","x","weights","uniform")));
        var small=new HashMap<>(good);small.put("n-neighbors","4");
        assertThrows(IllegalArgumentException.class,()->HarmonyPytorchOriginal.arguments(small));
    }

    @Test void missingRuntimeSkipsWithoutLeavingAnIncompleteEmbedding() throws Exception {
        var dir=Files.createDirectory(temp.resolve("workspace"));
        Path x=Files.writeString(temp.resolve("x.tsv"),"cell\td1\nA\t1\n");
        Path m=Files.writeString(temp.resolve("m.tsv"),"cell\tbatch\nA\tX\n");
        var options=Map.of("batch-cols","batch","embedding",x.toString(),"metadata",m.toString(),"python",temp.resolve("absent").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->HarmonyPytorchOriginal.run(options,dir,new HashMap<>(),new ArrayList<>()));
        try(var files=Files.list(dir)){assertEquals(0,files.count());}
    }
}
