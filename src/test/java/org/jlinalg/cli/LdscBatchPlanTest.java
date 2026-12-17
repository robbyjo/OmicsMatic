/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdscBatchPlanTest {
    @TempDir Path dir;

    private LdscBatchPlan plan(String model) throws Exception {
        Path reference = Files.writeString(dir.resolve("ref.tsv"),"reference\n");
        Path traits = Files.writeString(dir.resolve("traits.tsv"),"trait\tfile\nleft\tx\nright\ty\nthird\tz\n");
        var opts = new HashMap<>(Map.of("traits",traits.toString(),"m","12345","pairs","all"));
        if (model!=null) opts.put("model",model);
        return LdscBatchPlan.parse(opts,AnalysisFileSupport.Pin.read(reference));
    }

    @Test void originalDefaultFitsAllFreeInterceptsInOneStep() throws Exception {
        var p=plan(null);
        assertEquals(3,p.pairs().size());
        assertEquals(p.pairs(),plan("free").pairs());
        assertEquals(new LdscBatchPlan.Pair("left","right",null,null,null,null),p.pairs().get(0));
        assertEquals(new LdscBatchPlan.Pair("left","third",null,null,null,null),p.pairs().get(1));
        assertEquals(new LdscBatchPlan.Pair("right","third",null,null,null,null),p.pairs().get(2));
        assertEquals(200,p.blocks());
        assertFalse(p.audit());
    }

    @Test void explicitModelsSetExactlyTheRequestedInterceptsAndMask() throws Exception {
        assertEquals(new LdscBatchPlan.Pair("left","right",null,null,null,30.0),plan("two-step").pairs().get(0));
        assertEquals(new LdscBatchPlan.Pair("left","right",null,null,0.0,null),plan("independent").pairs().get(0));
        assertEquals(new LdscBatchPlan.Pair("left","right",1.0,1.0,0.0,null),plan("fixed").pairs().get(0));
    }
}
