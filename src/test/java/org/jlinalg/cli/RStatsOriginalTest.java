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

class RStatsOriginalTest {
    @TempDir Path dir;
    @Test void preservesExplicitReferenceLevelsAndArbitraryColumnTextAsData() throws Exception {
        var q=RStatsOriginal.request("regression-original",Map.of("response","driver burden","family","gaussian",
                "covariates","age,sex at sampling,system('never evaluated')","factors","sex at sampling",
                "reference-levels","sex at sampling=Female","intercept","false"));
        assertEquals(false,q.get("intercept"));
        assertEquals(List.of("age","sex at sampling","system('never evaluated')"),q.get("covariates"));
        assertEquals(Map.of("sex at sampling","Female"),q.get("references"));
    }
    @Test void distinguishesBinomialProfileAndQuasibinomialDispersion() throws Exception {
        assertEquals("profile",RStatsOriginal.request("regression-original",
                Map.of("response","y","family","binomial","ci","profile","trials","total")).get("ci"));
        assertThrows(IOException.class,()->RStatsOriginal.request("regression-original",
                Map.of("response","y","family","quasibinomial","ci","profile")));
        assertThrows(IOException.class,()->RStatsOriginal.request("regression-original",
                Map.of("response","y","trials","n")));
    }
    @Test void distinguishesFisherAndPearsonSettings() throws Exception {
        assertEquals(true,RStatsOriginal.request("contingency-original",Map.of("adjust-group","tumor")).get("correct"));
        assertEquals("two.sided",RStatsOriginal.request("fisher-original",Map.of()).get("alternative"));
        assertThrows(IOException.class,()->RStatsOriginal.request("fisher-original",Map.of("correct","false")));
        assertThrows(IOException.class,()->RStatsOriginal.request("ivw-original",Map.of("confidence",".95")));
    }
    @Test void missingProgramProducesAnActionAndCleansWorker() throws Exception {
        Path in=Files.writeString(dir.resolve("input.tsv"),"id\tfold\tbeta\tse\ng\tone\t.2\t.1\n");
        var err=assertThrows(VariantScoreAnalysis.Unavailable.class,()->RStatsOriginal.run("ivw-original",
                Map.of("input",in.toString(),"rscript",dir.resolve("absent").toString()),dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(err.getMessage().contains("Cannot start"));
        assertFalse(Files.exists(dir.resolve("worker.R")));assertFalse(Files.exists(dir.resolve("request.json")));
    }
}
