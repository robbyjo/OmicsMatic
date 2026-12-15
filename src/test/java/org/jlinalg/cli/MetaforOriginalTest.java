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

class MetaforOriginalTest {
    @TempDir Path dir;

    @Test void requestsDocumentedOriginalDefaults() throws Exception {
        var req = MetaforOriginal.request(Map.of());
        assertEquals("yi", req.get("effect"));
        assertEquals("vi", req.get("variance"));
        assertEquals("REML", req.get("method"));
        assertEquals("z", req.get("test"));
        assertEquals("omit", req.get("na_action"));
    }

    @Test void transportsModeratorLabelsAndFactorsAsData() throws Exception {
        var req = MetaforOriginal.request(Map.of("moderators","dose,age","factors","cohort", "reference-levels","cohort=O'Brien (001)",
                "weights","sample size", "study","publication", "test","knha", "se","SE"));
        assertEquals(List.of("dose","age"), req.get("moderators"));
        assertEquals(List.of("cohort"), req.get("factors"));
        assertEquals(Map.of("cohort","O'Brien (001)"), req.get("references"));
        assertEquals("SE", req.get("se"));
        assertFalse(req.containsKey("variance"));
    }

    @Test void rejectsAmbiguousColumnsAndInvalidModelOptions() {
        for (Map<String,String> opts : List.of(Map.of("variance","vi","se","se"),Map.of("effect","vi"),
                Map.of("moderators","dose","factors","dose"),Map.of("intercept","false"),
                Map.of("confidence","NaN"),Map.of("confidence","95"),Map.of("na-action","ignore"),
                Map.of("reference-levels","age=2"),Map.of("method","arbitrary command"))) {
            assertThrows(IOException.class, () -> MetaforOriginal.request(opts));
        }
    }

    @Test void qProfileIntervalsRequireARandomEffectsMethod() throws Exception {
        assertEquals(true, MetaforOriginal.request(Map.of("method","PM","heterogeneity-ci","true")).get("heterogeneity_ci"));
        assertEquals(false, MetaforOriginal.request(Map.of("method","FE")).get("heterogeneity_ci"));
        assertThrows(IOException.class, () -> MetaforOriginal.request(Map.of("method","EE","heterogeneity-ci","true")));
        assertThrows(IOException.class, () -> MetaforOriginal.request(Map.of("method","FE","heterogeneity-ci","true")));
    }

    @Test void missingRuntimeIsActionableAndCleansRequest() throws Exception {
        Path input = Files.writeString(dir.resolve("effect.tsv"),"yi\tvi\n.1\t.2\n-.3\t.4\n");
        var failure = assertThrows(VariantScoreAnalysis.Unavailable.class,
                () -> MetaforOriginal.run(Map.of("input",input.toString(),"rscript",dir.resolve("absent").toString()),
                        dir,new HashMap<>(),new ArrayList<>()));
        assertTrue(failure.getMessage().contains("Cannot start"));
        assertFalse(Files.exists(dir.resolve("worker.R")));
        assertFalse(Files.exists(dir.resolve("request.json")));
    }
}
