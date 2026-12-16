/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.jlinalg.mrpresso.MrPressoRandom;
import static org.junit.jupiter.api.Assertions.*;

class Demultiplex2NativeTest {
    @TempDir Path dir;

    @Test void estimatedNegativeBinomialAgreesWithMass() {
        double[] x=new double[60];int[] y=new int[60];
        for (int i=1;i<=60;i++) {
            x[i-1]=Math.log(20+(i*31)%83);
            y[i-1]=(i*7)%11+((i*13)%23)*(i%4);
        }
        var f=Demultiplex2Glm.fit(x,y);
        assertEquals(5.52796955688624,f.intercept(),1e-7);
        assertEquals(-.616718205796947,f.slope(),1e-7);
        assertEquals(1.52684789686243,f.theta(),1e-7);
    }

    @Test void interpolatedTotalCountQuantilesUseTypeSeven() {
        assertEquals(4.45,Demultiplex2Model.quantile(new int[]{4,7,7,19},.05),1e-12);
        assertEquals(17.2,Demultiplex2Model.quantile(new int[]{4,7,7,19},.95),1e-12);
    }

    @Test void singleColumnSpectralNormPreservesOriginalHalfThresholdRounding() {
        // R norm(c(1, 3, 2, 1, 1), "2") gives the double just below four.
        double norm = Demultiplex2Native.tagVectorNorm(new int[]{1, 3, 2, 1, 1});
        assertEquals(Math.nextDown(4.0), norm);
        assertTrue(2 / norm > 0.5);
        assertEquals(4.0, Demultiplex2Native.tagVectorNorm(new int[]{0, 4, 0}));
        assertEquals(0.0, Demultiplex2Native.tagVectorNorm(new int[]{0, 0, 0}));
    }

    @Test void aCosineExactlyAtThresholdRemainsNegative() {
        int[] tag={3,3,3,3,3},total={7,7,7,7,7};double[] norm={5,5,5,5,5};
        var opt=new Demultiplex2Model.Options(.6,.5,2,.001,1,100,.05,.95,1);
        var fit=Demultiplex2Model.estimate(tag,total,new double[5],norm,7,7,opt,new MrPressoRandom(1,MrPressoRandom.Sampling.REJECTION));
        assertTrue(fit.status().contains("(0/5)"));assertTrue(Arrays.stream(fit.probability()).allMatch(p->p==0));
        assertTrue(Arrays.stream(fit.residual()).allMatch(Double::isNaN));
    }

    private int run(String text,String... extra) throws Exception {
        Path input=dir.resolve("tags.tsv");Files.writeString(input,text);
        var cmd=new java.util.ArrayList<>(java.util.List.of("classify","--input",input.toString(),"--out",dir.resolve("out").toString()));
        cmd.addAll(Arrays.asList(extra));return Demultiplex2Native.run(cmd.toArray(String[]::new),System.out,System.err);
    }

    @Test void zeroCellsAreOmittedAndUnsupportedTagsAreDiagnosed() throws Exception {
        assertEquals(0,run("cell\ta\tb\nx\t0\t0\ny\t2\t1\nz\t4\t2\n"));
        assertEquals(3,Files.readAllLines(dir.resolve("out/assignments.tsv")).size());
        assertTrue(Files.readString(dir.resolve("out/omitted-cells.tsv")).contains("x\tzero-total-tag-UMI"));
        assertTrue(Files.readString(dir.resolve("out/assignments.tsv")).contains("y\tNA\t0\tnegative\tnegative"));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("2 failed tags"));
    }

    @Test void noNonzeroCellsProducesActionableFailure() throws Exception {
        assertEquals(2,run("cell\tA\tB\nx\t0\t0\n"));assertFalse(Files.exists(dir.resolve("out/assignments.tsv")));
    }

    @Test void fractionalOrMissingCountsFailWithoutPartialResults() throws Exception {
        assertEquals(2,run("cell\tA\tB\nx\t1.2\tNA\n"));assertFalse(Files.exists(dir.resolve("out/posterior.tsv")));
    }

    @Test void duplicateTagNamesAreRejected() throws Exception {
        assertEquals(2,run("cell\tA\tA\nx\t1\t2\n"));
    }
}
