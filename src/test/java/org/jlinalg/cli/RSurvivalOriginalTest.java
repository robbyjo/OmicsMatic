/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RSurvivalOriginalTest {
    @TempDir Path tmp;
    private Map<String,String> cox() {
        var x = new HashMap<>(Map.of("time","follow up","event","death","covariates","age,class",
                "factors","class","reference-levels","class=WT"));return x;
    }
    @Test void factorBaselinesAndTimeTransformsRemainData() throws Exception {
        var x=cox();x.put("interactions","age:class");x.put("time-interactions","age");x.put("time-transform","log");
        var q=RSurvivalOriginal.request("coxph",x);
        assertEquals(List.of(List.of("age","class")),q.get("interactions"));
        assertEquals(List.of("age"),q.get("time_interactions"));assertEquals("log",q.get("time_transform"));
        assertEquals(Map.of("class","WT"),q.get("reference_levels"));assertEquals("efron",q.get("ties"));
        assertEquals("follow up",q.get("time"));
    }
    @Test void originalCoxDiagnosticAndContrastOptionsPreserveTheirSemantics() throws Exception {
        var opts=cox();
        opts.put("ph-test","true");
        opts.put("contrasts","named.tsv");
        var req=RSurvivalOriginal.request("coxph",opts);
        assertEquals(true,req.get("ph_test"));
        assertEquals("1.4-26",req.get("multcomp_version"));
        opts.put("multcomp-version","1.4-29");
        assertEquals("1.4-29",RSurvivalOriginal.request("coxph",opts).get("multcomp_version"));
        opts.put("time-interactions","age");
        assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",opts));
        opts.remove("time-interactions");
        opts.remove("contrasts");
        assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",opts));
        opts.remove("multcomp-version");
        opts.put("ph-test","sometimes");
        assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",opts));
    }
    @Test void invalidOrAmbiguousEffectsAreRejected() {
        var x=cox();
        x.put("reference-levels","unknown=WT");assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
        x.remove("reference-levels");x.put("interactions","age:class,class:age");
        assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
        x.remove("interactions");x.put("time-interactions","class");assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
    }
    @Test void punctuationInFactorLevelSurvivesJsonRequest() throws Exception {
        var x=cox();x.put("reference-levels",new com.google.gson.Gson().toJson(Map.of("class","WT, \"untreated\"")));
        assertEquals(Map.of("class","WT, \"untreated\""),RSurvivalOriginal.request("coxph",x).get("reference_levels"));
        x.put("covariates","..1");assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
    }
    @Test void distinguishesSettingsAcrossOperationsAndEngines() throws Exception {
        var x=new HashMap<>(Map.of("time","t","event","e","group","sex","strata","site","rho","1"));
        assertEquals(1.0,RSurvivalOriginal.request("survdiff",x).get("rho"));
        assertThrows(IOException.class,()->RSurvivalOriginal.request("survfit",x));
        x.remove("strata");x.remove("rho");x.put("engine","ggsurvfit");x.put("scale","risk");
        assertEquals("1.0.0",RSurvivalOriginal.request("km-plot",x).get("engine_version"));
        x.put("survminer-version","0.4.9");assertThrows(IOException.class,()->RSurvivalOriginal.request("km-plot",x));
    }
    @Test void refusesImpossibleConfidenceAndUnrestrictedFormulas() {
        var x=cox();x.put("confidence","1");assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
        x.remove("confidence");x.put("formula","arbitrary()");assertThrows(IOException.class,()->RSurvivalOriginal.request("coxph",x));
    }
    @Test void absentRscriptGivesActionableSkipAndCleansTransport() throws Exception {
        var x=cox();Path t=Files.writeString(tmp.resolve("time.tsv"),"t\te\n1\t1\n");
        x.put("input",t.toString());x.put("rscript",tmp.resolve("absent-Rscript").toString());
        var failure=assertThrows(VariantScoreAnalysis.Unavailable.class,()->RSurvivalOriginal.run("coxph-original",x,
                tmp,new LinkedHashMap<>(),new ArrayList<>()));
        assertTrue(failure.getMessage().contains("Cannot start"));assertFalse(Files.exists(tmp.resolve("request.json")));
        assertFalse(Files.exists(tmp.resolve("original.R")));
    }
}
