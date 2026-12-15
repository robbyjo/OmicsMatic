/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class ScibMetricsOriginalTest {
    @TempDir Path temp;

    @Test void paperProfileIncludesTheAuthorsTwelveOrderedKeysAndMetadata() {
        var args = ScibMetricsOriginal.arguments(Map.of("edition","0.3.3","profile","r020"));
        String[] keys = args.get(args.indexOf("--embeddings")+1).split(",");
        assertEquals(12,keys.length);
        assertEquals("X_pca_unintegrated",keys[0]);
        assertEquals("X_benchmark_scvi",keys[11]);
        assertTrue(args.contains("snapseed_pca_unintegrated_level_123"));
        assertTrue(args.contains("-1"));
        assertFalse(args.contains("--leiden-seed"));
        var seeded=ScibMetricsOriginal.arguments(Map.of("edition","0.3.3","profile","r020","leiden-seed","27"));
        assertEquals("27",seeded.get(seeded.indexOf("--leiden-seed")+1));
    }

    @Test void standardLeavesPcaToOriginalAndPreservesEmbeddingOrder() {
        var opts = Map.of("edition","0.3.3","embeddings","Z,A","batch-col","donor","label-col","label",
                "metrics","silhouette_label,graph_connectivity");
        var args = ScibMetricsOriginal.arguments(opts);
        assertEquals("Z,A",args.get(args.indexOf("--embeddings")+1));
        assertFalse(args.contains("--pre-embedding"));
        assertTrue(args.contains("silhouette_label,graph_connectivity"));
    }

    @Test void acceptsTheArchMapEditionOnlyWithTheStandardProfile() {
        var args=ScibMetricsOriginal.arguments(Map.of("edition","0.5.0","embeddings","X","label-col","label","batch-col","batch"));
        assertTrue(args.contains("0.5.0"));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsOriginal.arguments(Map.of("edition","0.5.0","profile","r020")));
    }

    @Test void rejectsUnknownMetricKeysAndReservedNames() {
        var defaults = Map.of("edition","0.3.3","embeddings","X","label-col","l","batch-col","b");
        for (var change : List.of(Map.of("edition","1.1.4"),Map.of("profile","invented"),Map.of("metrics","unknown"),
                Map.of("embeddings","Metric Type"),Map.of("embeddings","A,A"),Map.of("embeddings","A,"),
                Map.of("n-jobs","0"),Map.of("leiden-seed","-1"), Map.of("profile","r020","metrics","silhouette_label"))) {
            var options = new HashMap<>(defaults);
            options.putAll(change);
            assertThrows(IllegalArgumentException.class,()->ScibMetricsOriginal.arguments(options));
        }
    }

    @Test void missingInputOrPythonIsSkippedAndScratchIsRemoved() throws Exception {
        Path dir=Files.createDirectory(temp.resolve("test"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->ScibMetricsOriginal.run(Map.of("edition","0.3.3","profile","r020"),
                dir,new HashMap<>(),new ArrayList<>()));
        Path sample=Files.writeString(temp.resolve("test.h5ad"),"control");
        var info=new HashMap<String,Object>();
        var error=assertThrows(VariantScoreAnalysis.Unavailable.class,()->ScibMetricsOriginal.run(Map.of(
                "edition","0.3.3","profile","r020","python",temp.resolve("missing").toString(),"h5ad",sample.toString()),
                dir,info,new ArrayList<>()));
        assertTrue(error.getMessage().contains("--python"));
        assertEquals(FollowupSupport.hash(sample),info.get("h5ad_sha256"));
        try (var files=Files.list(dir)) {assertEquals(0,files.count());}
    }
}
