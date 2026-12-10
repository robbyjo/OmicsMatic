/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AnnotationHubOriginalCliTest {
    @TempDir Path root;

    private int run(String op, String output, String... args) throws Exception {
        var options = new ArrayList<>(List.of("--cache",root.resolve("cache").toString(),"--out",root.resolve(output).toString()));
        options.addAll(List.of(args));
        try (var s = new PrintStream(new ByteArrayOutputStream())) {
            return AnnotationHubOriginalCli.run(op,options.toArray(String[]::new),s,s);
        }
    }

    @Test void validatesModeAndAccessionBeforeOpeningTheCache() throws Exception {
        assertEquals(2,run("query-original","query","--id","AH78783"));
        assertEquals(2,run("fetch-original","fetch","--id","78783"));
        assertEquals(2,run("fetch-original","mix","--id","AH78783","--genome","GRCh38"));
        assertFalse(Files.exists(root.resolve("mix/resource.sqlite")));
    }
    @Test void unavailableOfflineCacheTellsTheUserWhatToRestore() throws Exception {
        assertEquals(3,run("fetch-original","absent","--id","AH78783","--offline","true"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("BiocFileCache.sqlite"));
        assertFalse(Files.exists(root.resolve("cache")));
    }
    @Test void validatesSnapshotAndQueryPatterns() throws Exception {
        assertEquals(2,run("query-original","date","--snapshot","2019-02-31"));
        Path patterns=Files.writeString(root.resolve("patterns"),"  \n");
        assertEquals(2,run("query-original","patterns","--patterns",patterns.toString()));
        assertEquals(2,run("query-original","release","--version","9.99.0"));
    }
    @Test void missingInterpreterOrLibraryReportsSkipWithoutResults() throws Exception {
        assertEquals(3,run("query-original","interpreter","--rscript",root.resolve("absent-rscript").toString()));
        assertEquals(3,run("query-original","library","--r-library",root.resolve("absent-library").toString()));
        assertTrue(Files.readString(root.resolve("interpreter/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("library/records.tsv")));
    }
    @Test void packagedBridgeUsesOriginalQueryCacheAndEnsDbDispatch() throws Exception {
        try (var in = getClass().getResourceAsStream("/org/jlinalg/cli/annotationhub/original.R")) {
            assertNotNull(in);
            String script = new String(in.readAllBytes(),StandardCharsets.UTF_8);
            for (String call : List.of("AnnotationHub::AnnotationHub(","AnnotationHub::query(","AnnotationHub::cache(","selected[[1L]]","BiocGenerics::organism(obj)"))
                assertTrue(script.contains(call));
        }
    }
}
