/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GeneOverlapOriginalTest {
    @TempDir Path temp;
    @Test void defaultUsesP085EditionAndLeavesOriginalGenomeSelectionIntact() {
        assertEquals(List.of("--mode","matrix","--edition","1.34.0"),GeneOverlapOriginal.arguments(Map.of()));
        var pair=GeneOverlapOriginal.arguments(Map.of("mode","pair","sets-b","b.tsv","spec","hg19.gene","edition","0.99.3"));
        assertTrue(pair.contains("hg19.gene"));assertTrue(pair.contains("0.99.3"));assertFalse(pair.contains("--genome-size"));
    }
    @Test void sourceHeatmapAndAnalyticalAdjustmentsHaveDistinctContracts() {
        var values=GeneOverlapOriginal.arguments(Map.of("heatmap","Jaccard","adjust","BH","log-scale","true","cutoff","0.1"));
        assertEquals("BH",values.get(values.indexOf("--adjust")+1));assertTrue(values.contains("Jaccard"));
        assertTrue(GeneOverlapOriginal.arguments(Map.of("adjust","BY")).contains("BY"));
        assertTrue(GeneOverlapOriginal.arguments(Map.of("edition","0.99.0")).contains("0.99.0"));
    }
    @Test void rejectsAmbiguousOutputAndOutOfDomainOptions() {
        for(var o:List.of(Map.of("mode","pair"),Map.of("mode","pair","sets-b","b","adjust","BH"),
                Map.of("heatmap","Jaccard","adjust","BY"),Map.of("heatmap","unknown"),Map.of("spec","hg38"),
                Map.of("cutoff","2","heatmap","Jaccard"),Map.of("log-scale","true"),Map.of("genome-size","-1")))
            assertThrows(IllegalArgumentException.class,()->GeneOverlapOriginal.arguments(o));
    }
    @Test void missingRInterpreterSkipsWithoutPartialScores() throws Exception {
        var dir=Files.createDirectory(temp.resolve("out"));
        var input=Files.writeString(temp.resolve("input.tsv"),"set\tgene\nA\tx\nB\ty\n");
        var options=Map.of("sets-a",input.toString(),"rscript",temp.resolve("missing").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->GeneOverlapOriginal.run(options,dir,new HashMap<>(),new ArrayList<>()));
        try(var children=Files.list(dir)){assertEquals(0,children.count());}
    }
}
