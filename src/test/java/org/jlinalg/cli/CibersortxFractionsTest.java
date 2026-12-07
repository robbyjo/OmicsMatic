/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.jlinalg.singlecell.RelativeFractionSvr;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CibersortxFractionsTest {
    @TempDir Path directory;

    @Test void selectsMinimumReconstructionErrorAmongThreeNuFits() {
        double[][] x={{9,1},{1,8},{6,2},{2,7},{8,0},{0,6}};
        var fitted=new RelativeFractionSvr(x).estimate(new double[]{73,28,49,33,54,19});
        assertEquals(.5,fitted.nu());
        assertArrayEquals(new double[]{.86684579019045,.13315420980955},fitted.fractions(),1e-6);
        assertEquals(.97909194473621,fitted.correlation(),1e-6);
        assertEquals(.2286216544969,fitted.rmse(),1e-6);
    }

    @Test void preprocessCoreUsesMidrankTargetForTies() {
        double[][] x={{0,0},{0,1},{0,2},{0,8},{0,20},{4,100}};
        CibersortxFractions.normalizeQuantiles(x);
        assertArrayEquals(new double[]{1,0},x[0]);
        assertArrayEquals(new double[]{1,10},x[4]);
        assertArrayEquals(new double[]{52,52},x[5]);
    }

    @Test void rejectsUnidentifiableConstantMixtureAndDuplicateGenes() throws Exception {
        var solver=new RelativeFractionSvr(new double[][]{{1,3},{2,4}});
        assertThrows(IllegalArgumentException.class,()->solver.estimate(new double[]{1,1}));
        Path ref=directory.resolve("sig.tsv"),mix=directory.resolve("mix.tsv");
        Files.writeString(ref,"gene\tA\tB\ng1\t3\t6\ng1\t9\t1\n");
        Files.writeString(mix,"gene\tpatient\ng1\t1\ng2\t2\n");
        var error=assertThrows(java.io.IOException.class,()->CibersortxFractions.run(
                Map.of("signature",ref.toString(),"mixture",mix.toString()),directory));
        assertTrue(error.getMessage().contains("repeated gene"));
    }
}
