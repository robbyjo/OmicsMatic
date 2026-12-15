/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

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
import static org.junit.jupiter.api.Assertions.*;

class QvalueOriginalTest {
    @TempDir Path temp;

    @Test void forwardsSourceOptionsAndLiteralHeaders() throws Exception {
        var q=QvalueOriginal.request("estimate-original",Map.of("p-column","P (two-sided)","lambda","0,.3,.6,.9",
                "pi0-method","bootstrap","pfdr","true","lfdr-out","false","fdr-level","0.01"));
        assertEquals(List.of(0.0,.3,.6,.9),q.get("lambda"));assertEquals(Boolean.TRUE,q.get("pfdr"));
        assertEquals(.01,q.get("fdr-level"));assertEquals("P (two-sided)",q.get("p-column"));
    }
    @Test void keepsEveryUnspecifiedEstimatorSettingAtItsOriginalDefault() throws Exception {
        assertEquals(Map.of("operation","estimate"),QvalueOriginal.request("estimate-original",Map.of()));
        assertFalse(QvalueOriginal.request("truncp-original",Map.of("pi0",".6")).containsKey("lambda"));
    }
    @Test void rejectsUnusedOptionsAndInvalidDomain() {
        assertThrows(IOException.class,()->QvalueOriginal.request("pi0-original",Map.of("pi0","1")));
        assertThrows(IOException.class,()->QvalueOriginal.request("estimate-original",Map.of("pi0",".6","lambda",".4")));
        assertThrows(IOException.class,()->QvalueOriginal.request("estimate-original",Map.of("lfdr-out","false","transf","logit")));
        assertThrows(IOException.class,()->QvalueOriginal.request("pi0-original",Map.of("lambda",".3,.4")));
        assertThrows(IOException.class,()->QvalueOriginal.request("pi0-original",Map.of("lambda","NaN")));
        assertThrows(IOException.class,()->QvalueOriginal.request("truncp-original",Map.of("maxp",".4")));
    }
    @Test void requiresSeparateNamedEmpiricalNullInput() throws Exception {
        assertThrows(IllegalArgumentException.class,()->QvalueOriginal.request("empirical-original",Map.of("pool","false")));
        var options=Map.of("pool","false","stat-column","statistic","null","matrix.tsv");
        assertEquals(Boolean.FALSE,QvalueOriginal.request("empirical-original",options).get("pool"));
        var extra=new HashMap<>(options);extra.put("p-column","p");
        assertThrows(IOException.class,()->QvalueOriginal.request("empirical-original",extra));
    }
    @Test void absentSelectedRuntimeIsActionableSkipAndTransportIsRetired() throws Exception {
        Path input=Files.writeString(temp.resolve("scores.tsv"),"p\n0.2\n1\n");
        Map<String,String> opts=Map.of("input",input.toString(),"rscript",temp.resolve("unavailable-Rscript").toString());
        var ex=assertThrows(VariantScoreAnalysis.Unavailable.class,()->QvalueOriginal.run("estimate-original",
                opts,temp,new LinkedHashMap<>(),new ArrayList<>()));
        assertTrue(ex.getMessage().contains("Cannot start"));assertFalse(Files.exists(temp.resolve("request.json")));
        assertFalse(Files.exists(temp.resolve("original.R")));
    }
}
