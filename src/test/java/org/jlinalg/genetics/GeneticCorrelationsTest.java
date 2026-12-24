/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class GeneticCorrelationsTest {
    private static final double[][] S = {{1,.5,-.2},{.5,2,.3},{-.2,.3,.8}};

    @Test void retainsOffDiagonalUncertaintyAndUnits() {
        // Packed AA, AB, BB. The correlation is -1/2 and derivatives are 1/16, 1/6, 1/36.
        double[][] v = {{1,.2,0},{.2,2,-.3},{0,-.3,3}};
        var result = GeneticCorrelations.fit(new double[][]{{4,-3},{-3,9}},v);
        var q = result.estimate(0);
        assertEquals(-.5,q.value(),1e-15);
        assertEquals(Math.sqrt(1./256 + 2./36 + 3./1296 + .4/96 - .6/216),q.se(),1e-15);
        assertEquals(Math.sqrt(2)/6,result.pairs().get(0).fixedScaleSe(),1e-15);
        assertEquals(q.se()*q.se(),result.covariance(0,0),1e-15);
        assertTrue(q.z()<0 && q.p()>.01 && q.p()<.1);
        assertThrows(UnsupportedOperationException.class, () -> result.pairs().clear());
    }

    @Test void agreesWithConditionalModelForOverlappingPairs() {
        double[][] v = new double[6][6];
        for (int i=0;i<6;i++) for (int j=0;j<6;j++)
            v[i][j] = (i==j ? .01 : 0) + (i+1)*(j+1)*.0001;
        var r = GeneticCorrelations.fit(S,v);
        var reference = GeneticConditional.fit(S,v,0,1);
        var paired = reference.stream().filter(e -> e.statistic().equals("rg_difference")).findFirst().orElseThrow();
        var delta = r.difference(1,2);
        assertEquals(paired.estimate(),delta.value(),1e-14);
        assertEquals(paired.se(),delta.se(),1e-14);
        assertEquals(paired.p(),delta.p(),1e-14);
        assertEquals(reference.get(0).se(),r.estimate(0).se(),1e-14);
        assertEquals(-delta.z(),r.difference(2,1).z(),1e-14);
        assertThrows(IllegalArgumentException.class, () -> r.difference(1,1));
    }

    @Test void disjointPairsAreNotIndependent() {
        double[][] s = {{1,.3,0,0},{.3,1,0,0},{0,0,1,.5},{0,0,.5,1}};
        double[][] v = new double[10][10];
        v[1][1] = v[8][8] = .01;
        v[1][8] = v[8][1] = -.007;
        var r = GeneticCorrelations.fit(s,v);
        assertEquals(-.007,r.covariance(0,5),1e-16);
        assertEquals(Math.sqrt(.034),r.difference(0,5).se(),1e-15);
        assertEquals(-.2,r.difference(0,5).value(),1e-15);
        v[1][8] = v[8][1] = .01;
        var shared = GeneticCorrelations.fit(s,v).difference(0,5);
        assertEquals(0,shared.se());
        assertTrue(Double.isNaN(shared.z()) && Double.isNaN(shared.p()));
    }

    @Test void commonChangeInScaleCancels() {
        double[] packed = {1,.5,-.2,2,.3,.8};
        double[][] v = new double[6][6];
        for (int i=0;i<6;i++) for (int j=0;j<6;j++) v[i][j] = packed[i]*packed[j];
        var r = GeneticCorrelations.fit(S,v);
        for (int i=0;i<3;i++) {
            assertEquals(0,r.estimate(i).se());
            assertTrue(Double.isNaN(r.estimate(i).upper()));
            for (int j=0;j<3;j++) assertEquals(0,r.covariance(i,j));
        }
    }

    @Test void rejectsMalformedAndIndefiniteInputs() {
        assertThrows(IllegalArgumentException.class, () -> GeneticCorrelations.fit(null,null));
        assertThrows(IllegalArgumentException.class, () -> GeneticCorrelations.fit(S,null));
        assertThrows(IllegalArgumentException.class, () -> GeneticCorrelations.fit(S,new double[3][3]));
        for (double x : new double[]{0,-1,Double.NaN,.01})
            assertThrows(IllegalArgumentException.class, () -> GeneticCorrelations.fit(
                    new double[][]{{x, x==0 ? 0 : .2},{x==0 ? 0 : .2,1}},new double[3][3]));
        double[][] bad = new double[6][6];
        bad[0][5] = 1;
        assertThrows(IllegalArgumentException.class, () -> GeneticCorrelations.fit(S,bad));
    }
}
