/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.Files;
import java.nio.file.Path;
import java.io.IOException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class OncoKbOriginalTest {
    @TempDir Path dir;

    private String reject(Map<String,String> opt, Class<? extends Exception> type) {
        return assertThrows(type, () -> OncoKbOriginal.run(opt,dir,new HashMap<>(),new ArrayList<>())).getMessage();
    }

    @Test void requiresExplicitInstanceAndRejectsArbitraryHost() {
        assertThrows(IllegalArgumentException.class,()->OncoKbOriginal.run(Map.of(),dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(reject(Map.of("instance","other"),IOException.class).contains("instance"));
    }

    @Test void missingLicensedCredentialDoesNotStartAnInterpreter() {
        assertTrue(reject(Map.of("instance","licensed","token-file",dir.resolve("absent").toString(),"python","unused"),
                VariantScoreAnalysis.Unavailable.class).contains("private token file"));
        assertFalse(Files.exists(dir.resolve("runtime.log")));
    }

    @Test void publicDemoRejectsAnyCredentialFile() throws Exception {
        Path secret=dir.resolve("private");Files.writeString(secret,"public-test-sentinel");
        String message=reject(Map.of("instance","demo","token-file",secret.toString()),IOException.class);
        assertTrue(message.contains("without supplying"));assertFalse(message.contains("public-test-sentinel"));
        assertFalse(Files.exists(dir.resolve("runtime.log")));
    }

    @Test void validatesTypedEventParametersBeforeNetworkAccess() {
        assertTrue(reject(Map.of("instance","demo","event-type","other"),IOException.class).contains("event-type"));
        assertTrue(reject(Map.of("instance","demo","event-type","cna","query-type","HGVSp"),IOException.class).contains("only"));
        assertTrue(reject(Map.of("instance","demo","event-type","fusion","gain-loss","true"),IOException.class).contains("only"));
        assertTrue(reject(Map.of("instance","demo","reference-genome","hg40"),IOException.class).contains("GRCh37"));
    }

    @Test void missingOriginalSourceProducesAnActionableSkip() throws Exception {
        Path events=dir.resolve("events.tsv");Files.writeString(events,"Hugo_Symbol\\tHGVSp_Short\\n");
        String message=reject(Map.of("instance","demo","input",events.toString(),"annotator",dir.resolve("absent").toString()),
                VariantScoreAnalysis.Unavailable.class);
        assertTrue(message.contains("v4.1.0"));
        assertFalse(Files.exists(dir.resolve("annotated.tsv")));
    }
}
