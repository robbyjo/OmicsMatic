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

final class MilopyOriginalTest {
    @TempDir Path temp;

    @Test void defaultStageOnlyPassesTheEditionAndStage() {
        assertEquals(List.of("--edition","0.0.999","--stage","neighborhoods"),
                MilopyOriginal.arguments(Map.of("edition","0.0.999")));
    }

    @Test void sendsNamedStudyContrastAndSeedUnchanged() {
        var flags = MilopyOriginal.arguments(Map.of("edition","0.1.1","stage","da","sample-col","donor",
                "design","~ organ + tissue_fraction + cell_fraction_unified",
                "model-contrasts","organIleum-organRest","add-intercept","false",
                "neighbors-key","scvi","prop","0.05","seed","0"));
        assertEquals("0",flags.get(flags.indexOf("--seed")+1));
        assertEquals("organIleum-organRest",flags.get(flags.indexOf("--model-contrasts")+1));
        assertEquals("false",flags.get(flags.indexOf("--add-intercept")+1));
    }

    @Test void acceptsASingleCoefficientAndRejectsInterceptTokensParsedAsColumnNamesUpstream() {
        var flags = MilopyOriginal.arguments(Map.of("edition","0.0.999","stage","da","sample-col","s",
                "design","~ group * age","model-contrasts","groupCase"));
        assertEquals("groupCase", flags.get(flags.indexOf("--model-contrasts")+1));
        for (String formula : List.of("~ 0 + group","~ group - 1","~ group:age"))
            assertThrows(IllegalArgumentException.class,()->MilopyOriginal.arguments(
                    Map.of("edition","0.1.1","stage","da","sample-col","s","design",formula)));
    }

    @Test void limitsOptionsToTheReleasedAnalysisAndNamedCovariates() {
        for (var options : List.of(Map.of("edition","0.1.0"),Map.of("edition","0.1.1","stage","counts"),
                Map.of("edition","0.1.1","design","~ group"),Map.of("edition","0.1.1","stage","da","sample-col","run","design","~ f(x)"),
                Map.of("edition","0.1.1","stage","da","sample-col","s","design","~ g","model-contrasts","system(g)"),
                Map.of("edition","0.1.1","prop","0"),Map.of("edition","0.1.1","prop","1.01")))
            assertThrows(IllegalArgumentException.class,()->MilopyOriginal.arguments(options));
    }

    @Test void missingFileAndMissingPythonSkipWithRecovery() throws Exception {
        var dir = Files.createDirectory(temp.resolve("work"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->MilopyOriginal.run(Map.of("edition","0.1.1"),
                dir,new LinkedHashMap<>(),new ArrayList<>()));
        Path file = Files.writeString(temp.resolve("existing.h5ad"),"placeholder");
        var manifest = new LinkedHashMap<String,Object>();
        var error = assertThrows(VariantScoreAnalysis.Unavailable.class,()->MilopyOriginal.run(
                Map.of("edition","0.1.1","h5ad",file.toString(),"python",temp.resolve("absent").toString()),
                dir,manifest,new ArrayList<>()));
        assertTrue(error.getMessage().contains("--python"));
        assertEquals(FollowupSupport.hash(file),manifest.get("h5ad_sha256"));
        try (var files = Files.list(dir)) {assertEquals(0,files.count());}
    }
}
