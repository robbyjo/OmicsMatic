/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PheatmapOriginalTest {
    @TempDir Path dir;
    @Test void originalDefaultsAndSourcePalette() throws Exception {
        var d=PheatmapOriginal.settings(Map.of());
        assertEquals("none",d.get("scale"));
        assertEquals(true,d.get("cluster-rows"));
        assertEquals(true,d.get("cluster-columns"));
        assertEquals("euclidean",d.get("row-distance"));
        assertEquals("270",d.get("angle-col"));
        assertEquals("45",PheatmapOriginal.settings(Map.of("angle-col","45")).get("angle-col"));
        assertFalse((boolean)d.get("display-numbers"));
        var p=PheatmapOriginal.settings(Map.of("cluster-rows","false","cluster-columns","false","palette","p040","title","PC_S3_DF"));
        assertEquals("p040",p.get("palette"));
        assertEquals(false,p.get("cluster-rows"));
    }
    @Test void checksConflictingOrInvalidOptions() {
        for (Map<String,String> o:List.of(Map.of("colors","x","palette","p040"),
                Map.of("width","0"), Map.of("row-distance","edgelist"), Map.of("annotation-colors","x"),
                Map.of("row-numeric","age"),Map.of("angle-col","30"),Map.of("clustering-method","unknown")))
            assertThrows(IOException.class,()->PheatmapOriginal.settings(o));
    }
    @Test void missingExecutableIsActionableAndTemporaryRequestIsRemoved() throws Exception {
        var in=Files.writeString(dir.resolve("input.tsv"),"id\tx\ty\nr1\t3\t4\nr2\t7\t6\n");
        var e=assertThrows(VariantScoreAnalysis.Unavailable.class,()->PheatmapOriginal.run(
                Map.of("matrix",in.toString(),"rscript",dir.resolve("absent-rscript").toString()),dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(e.getMessage().contains("Cannot start"));
        try (var paths=Files.list(dir)) { assertFalse(paths.anyMatch(p->p.getFileName().toString().startsWith("original-work-"))); }
    }
}
