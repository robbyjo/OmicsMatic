/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.Map;
import static org.jlinalg.cli.SeuratDifferentialInputs.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

final class SeuratRankReplayTest {
    private static final Group PAIR = new Group("pair", "example", new int[]{0,2,4}, new int[]{1,3,5});
    private static final Layer ZERO = new Layer(List.of("A","B","C"), List.of("a","b","c","d","e","f"),
            new int[7], new int[0], new double[0]);
    private static final Layer DATA = new Layer(ZERO.features(), ZERO.cells(),
            new int[]{0,0,2,2,3,3,5}, new int[]{0,1,1,1,2}, new double[]{20,1,1,1,77});
    private static final Prepared INPUT = new Prepared(ZERO, DATA, ZERO, List.of(PAIR), List.of(1),
            List.of(), Map.of());

    private static SeuratRankReplay replay(String test, String slot, Object cap) {
        return SeuratRankReplay.forGroup(Map.of("test",test,"test_slot",slot,"fc_slot","counts",
                "max_cells_per_group",cap), INPUT, PAIR);
    }

    @Test void sparseImplicitZerosAndTestSlotAreIndependentOfFoldSlot() throws IOException {
        // 0,0,0 versus 1,1,1: two of twenty allocations. Adjust for the entire assay.
        replay("wilcox","data","Inf").verify(1,.1,"0.1","0.3",3);
        replay("wilcox","counts",3).verify(1,1,"1","1",3);
        replay("wilcox","scale.data","Inf").verify(1,1,"1","1",3);
    }

    @Test void alteredRawAndConsistentlyAdjustedProbabilitiesAreRefused() {
        var run = replay("wilcox","data","Inf");
        IOException e = assertThrows(IOException.class, () -> run.verify(1,.05,"0.05","0.15",3));
        assertTrue(e.getMessage().contains("Wilcoxon probability mismatch for pair f2"));
    }

    @Test void wrongAdjustmentOrMissingProbabilityIsRefused() {
        var run = replay("wilcox","data","Inf");
        assertThrows(IOException.class, () -> run.verify(1,.1,"0.1","0.1",3));
        assertThrows(IOException.class, () -> run.verify(1,Double.NaN,"NaN","NaN",3));
        assertThrows(IOException.class, () -> run.verify(1,0,"0","0",3));
    }

    @Test void onlyEligibleComparisonsAreRecomputed() {
        assertNull(replay("LR","data","Inf"));
        assertNull(replay("wilcox","data",2));
        assertNotNull(replay("wilcox","data",3L));
        assertNotNull(replay("wilcox","data",4L));
    }
}
