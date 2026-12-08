package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PopvOriginalTest {
    @TempDir Path temp;

    @Test void preservesExplicitOrderAndReleaseSettings() {
        var options=PopvOriginal.settings(Map.of("reference-label","celltype","methods","svm, rf","epochs","4"));
        assertEquals("svm,rf",options.get("methods"));
        assertEquals("retrain",options.get("mode"));
        assertEquals("4000",options.get("hvg"));
        assertEquals("4",options.get("epochs"));
        assertEquals("false",options.get("embedding"));
    }
    @Test void rejectsIncompatibleMethodsAndTrainingSettings() {
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("methods","svm,svm")));
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("mode","fast","hvg","1000")));
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("mode","fast","methods","knn_on_scanorama")));
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("mode","fast","methods","unknown")));
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("mode","fast","methods","onclass")));
        assertThrows(IllegalArgumentException.class,()->PopvOriginal.settings(Map.of("mode","retrain","trained-models","old")));
    }
    @Test void missingTrustedFastModelsPublishesActionableSkip() throws Exception {
        Path query=Files.writeString(temp.resolve("raw.h5ad"),"fixture"),out=temp.resolve("run");
        assertEquals(3,PopvOriginal.run("original",new String[]{"--mode","fast","--query",query.toString(),
            "--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--trained-models"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
    }
    @Test void zeroByteQueryFailsBeforeInterpreterAndDoesNotPublishPredictions() throws Exception {
        Path query=Files.createFile(temp.resolve("empty.h5ad")),out=temp.resolve("run");
        assertEquals(2,PopvOriginal.run("original",new String[]{"--mode","fast","--query",query.toString(),
            "--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Empty query"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
    }
}
