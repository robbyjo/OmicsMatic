/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.util.Random;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PgsCalibrationTest {
    @Test void matchesClosedFormGroupMeansAndMaximumLikelihoodVariances() throws IOException {
        // A binary PC saturates the two groups for both location and spread.
        double[][] x=new double[80][1];
        double[] y=new double[x.length];
        for (int i=0;i<x.length;i++) {
            x[i][0]=i<40 ? 0 : 1;
            y[i]=(i<40 ? 4 : 8)+(i%2==0 ? 1 : -1)*(i<40 ? 2 : 3);
        }
        var model=PgsCalibration.fit(x,y);
        assertEquals(0,model.convergence());
        assertEquals(2,model.rank());
        // R 4.6.1, author's function in h cell 62 with n_pcs=1. The default
        // stopping criterion ends slightly short of the analytic MLE (4,8,2,3).
        assertEquals(4.000187758302171,model.mean(x[0]),1e-10);
        assertEquals(7.999691450140064,model.mean(x[40]),1e-10);
        assertEquals(2.000010647698201,model.sd(x[0]),1e-10);
        assertEquals(3.000093212163667,model.sd(x[40]),1e-10);
        assertEquals(42,model.evaluations());
        assertEquals(14,model.gradients());
        assertEquals(111.6703791966826,model.loss(),1e-10);
        double[] expected={.9999007975279531,-1.0000885548305323,1.0000717770019265,-.9998660834863485};
        for (int i=0;i<x.length;i++) assertEquals(expected[2*(i/40)+i%2],model.adjusted(x[i],y[i]),1e-10);
    }

    @Test void missingScoresExcludeOnlyTheirOwnFit() throws IOException {
        Random r=new Random(191);
        double[][] x=new double[100][2];
        double[] y=new double[x.length];
        for (int i=0;i<x.length;i++) {
            x[i][0]=r.nextGaussian();
            x[i][1]=r.nextGaussian();
            y[i]=i%2==0 ? r.nextGaussian()+2.5*x[i][1] : Double.NaN;
        }
        var first=PgsCalibration.fit(x,y);
        for (int i=1;i<x.length;i+=2) x[i][1]+=500;
        var second=PgsCalibration.fit(x,y);
        assertEquals(50,first.used());
        assertArrayEquals(first.location(),second.location());
        assertArrayEquals(first.logVariance(),second.logVariance());
        assertTrue(Double.isNaN(second.adjusted(x[1],y[1])));
        assertTrue(first.gradients()>=1 && first.gradients()<=100);
        assertTrue(first.evaluations()>=first.gradients());
        assertTrue(Double.isFinite(first.loss()));
    }

    @Test void collinearityDoesNotSilentlyDropAComponent() throws IOException {
        double[][] x=new double[120][2];
        double[] y=new double[x.length];
        for (int i=0;i<x.length;i++) {
            x[i][0]=x[i][1]=(i%5)-2;
            y[i]=x[i][0]*.6+Math.cos(i);
        }
        var fit=PgsCalibration.fit(x,y);
        assertEquals(2,fit.rank());
        assertEquals(3,fit.location().length);
        assertEquals(fit.location()[1],fit.location()[2],1e-7);
    }

    @Test void undefinedInitialConditionsAndInvalidInputCannotProduceScores() {
        var good=new double[][]{{1},{2},{3}};
        for (double[] v:new double[][]{{2,2,2},{Double.NaN,Double.NaN,2},{1,2,Double.POSITIVE_INFINITY},{1,2}})
            assertThrows(IllegalArgumentException.class,()->PgsCalibration.fit(good,v));
        for (double[][] x:new double[][][]{{{1},{1},{Double.NaN}},{{1},{2},{1,2}},{{1},null,{3}}})
            assertThrows(IllegalArgumentException.class,()->PgsCalibration.fit(x,new double[]{1,2,3}));
    }
}
