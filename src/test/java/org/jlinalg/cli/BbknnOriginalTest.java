/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class BbknnOriginalTest {
    @TempDir Path temp;

    @Test void leavesEditionDefaultsWithTheOriginalAndPreservesExplicitZeros() {
        assertEquals(List.of("--edition","1.4.1"),BbknnOriginal.arguments(Map.of("edition","1.4.1")));
        var flags=BbknnOriginal.arguments(Map.of("edition","1.5.1","trim","0","set-op-mix-ratio","0",
                "local-connectivity","0.5","approx","false","use-faiss","false"));
        for (String flag:List.of("--trim","--set-op-mix-ratio","--local-connectivity","--approx","--use-faiss"))
            assertTrue(flags.contains(flag));
        assertEquals("0",flags.get(flags.indexOf("--trim")+1));
        assertEquals("0.0",flags.get(flags.indexOf("--set-op-mix-ratio")+1));
        assertEquals("0.5",flags.get(flags.indexOf("--local-connectivity")+1));
    }

    @Test void refusesUnavailableVersionsAndInvalidSearchControls() {
        for(var options:List.of(Map.of("edition","1.6.0"),Map.of("edition","1.4.1","use-annoy","false"),
                Map.of("edition","1.5.1","set-op-mix-ratio","1.5"),Map.of("edition","1.5.1","local-connectivity","NaN"),
                Map.of("edition","1.4.1","neighbors-within-batch","0"),Map.of("edition","1.5.1","approx","maybe")))
            assertThrows(IllegalArgumentException.class,()->BbknnOriginal.arguments(options));
    }

    @Test void distinguishesMissingRuntimeFromInvalidInputCombination() throws Exception {
        Path work=Files.createDirectory(temp.resolve("work"));
        Path sample=Files.writeString(temp.resolve("existing.h5ad"),"test");
        assertThrows(IllegalArgumentException.class,()->BbknnOriginal.run(
                Map.of("edition","1.5.1","h5ad",sample.toString(),"metadata","cells.tsv"),
                work,new LinkedHashMap<>(),new ArrayList<>()));
        var manifest=new LinkedHashMap<String,Object>();
        var error=assertThrows(VariantScoreAnalysis.Unavailable.class,()->BbknnOriginal.run(
                Map.of("edition","1.5.1","h5ad",sample.toString(),"python",temp.resolve("missing-python").toString()),
                work,manifest,new ArrayList<>()));
        assertTrue(error.getMessage().contains("--python"));
        assertEquals(FollowupSupport.hash(sample),manifest.get("h5ad_sha256"));
        try(var files=Files.list(work)) {assertEquals(0,files.count());}
    }
}
