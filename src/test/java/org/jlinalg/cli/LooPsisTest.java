/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class LooPsisTest {
    // Oracle: loo 2.10.1, posterior 1.8.1, matrixStats 1.6.0, R 4.6.1
    // fit <- loo::loo(matrix(ll,ncol=1),r_eff=eff,cores=1,save_psis=TRUE)
    // fit$pointwise, fit$diagnostics$n_eff, attr(fit$psis_object,"tail_len")
    private static double[] power(int n, double scale) {
        double[] ll = new double[n];
        for (int i=0; i<n; i++) ll[i] = scale*Math.log((i+0.5)/n)-2;
        return ll;
    }

    private static void check(LooPsis.Point p, double elpd, double pLoo, double k, double nEff,
                              double mcse, int tail) {
        assertEquals(elpd,p.elpd(),1e-11);
        assertEquals(pLoo,p.pLoo(),1e-11);
        assertEquals(-2*elpd,p.looic(),2e-11);
        assertEquals(k,p.k(),1e-11);
        assertEquals(nEff,p.nEff(),1e-9);
        assertEquals(mcse,p.mcse(),1e-11);
        assertEquals(tail,p.tailLength());
    }

    @Test void smoothingAndEfficiencyAgreeWithReference() throws IOException {
        double[] ll = power(400,.7);
        double[] copy = ll.clone();
        check(LooPsis.evaluate(ll,1),-3.0931755507043741,0.56255059402952501,
                0.65740043989000119,79.257630706704134,0.10079732664083152,60);
        // Reduced relative efficiency drives the tail length to the 20% cap.
        check(LooPsis.evaluate(ll,.5),-3.0950282392911506,0.56440328261630146,
                0.66650748815811589,38.92271362544534,0.14370824490169762,80);
        check(LooPsis.evaluate(ll,2.5),-3.0903529754996368,0.55972801882478773,
                0.6347605367871606,204.9016544620203,0.062567153035404999,38);
        assertArrayEquals(copy,ll);
    }

    @Test void boundedAndHeavyTailsKeepTheirShapeDiagnostics() throws IOException {
        double[] ll = new double[200];
        for (int i=0; i<ll.length; i++) ll[i] = -(double)i*i/40000;
        check(LooPsis.evaluate(ll,1),-0.37911165352310849,0.08929784570679633,
                -0.49534093402511348,180.24643239434249,0.02300203993097228,40);
        check(LooPsis.evaluate(power(40,1.3),1),-4.2247019937672494,1.3917272729511865,
                0.75807503219911798,6.2491044411842527,0.37097811322213359,8);
    }

    @Test void shortOrDegenerateTailsKeepRawRatiosAndInfiniteK() throws IOException {
        check(LooPsis.evaluate(new double[]{0,Math.log(2),Math.log(4)},1),
                Math.log(12.0/7),Math.log(49.0/36),Double.POSITIVE_INFINITY,
                7.0/3,0.30161528178414099,1);
        // For length five posterior's first quartile is the first order statistic.
        check(LooPsis.evaluate(power(25,.2),1),-2.2164840545695506,0.035287185434113688,
                Double.POSITIVE_INFINITY,23.880072274339518,0.0432916021905079,5);
        check(LooPsis.evaluate(power(29,.2),1),-2.2178674910556126,0.036488718870295589,
                0.35802547927910644,27.616446604797733,0.040963647362216332,6);
        double[] ll = new double[100];
        Arrays.fill(ll,-7);
        check(LooPsis.evaluate(ll,.5),-7,0,Double.POSITIVE_INFINITY,50,0,20);
        Arrays.fill(ll,1,100,-2);
        check(LooPsis.evaluate(ll,1),-2.9058894621377389,0.8959071840389532,
                Double.POSITIVE_INFINITY,2.7666432817647104,0.54879616477762139,20);
    }

    @Test void partialTiesAndRowOrderDoNotChangeResults() throws IOException {
        double[] ll = power(200,.7), twice = new double[400];
        for (int i=0; i<ll.length; i++) twice[i] = twice[399-i] = ll[i];
        var fit = LooPsis.evaluate(twice,1);
        check(fit,-3.0663363782676871,0.53571859793579524,0.62486306635513578,
                102.85038970761927,0.085365173163167871,60);
        Arrays.sort(twice);
        assertEquals(fit,LooPsis.evaluate(twice,1));
    }

    @Test void logDomainErrorSurvivesLargeOffsetsAndExtremeWeights() throws IOException {
        // R's unshifted exp(ll) underflows at -1000. Use the invariance of
        // relative error to a common scale to check both tails of the range.
        for (double shift : new double[]{-1000,1000}) {
            double[] ll = power(40,1.3);
            for (int i=0; i<ll.length; i++) ll[i] += shift;
            check(LooPsis.evaluate(ll,1),shift-4.2247019937672494,1.3917272729511865,
                    0.75807503219911798,6.2491044411842527,0.37097811322213359,8);
        }
        double[] ll = new double[100];
        ll[0] = -1000;
        // One dominant weight and 100 equal predictive contributions.
        check(LooPsis.evaluate(ll,1),Math.log(100)-1000,995.38477947815841,
                Double.POSITIVE_INFINITY,1,Math.sqrt(Math.log1p(.99)),20);
    }

    @Test void rejectsNonfiniteDrawsAndInvalidEfficiency() {
        for (double[] x : new double[][]{null,{}, {1},{1,Double.NaN},{Double.NEGATIVE_INFINITY,0},
                {0,Double.POSITIVE_INFINITY},{-Double.MAX_VALUE,Double.MAX_VALUE}})
            assertThrows(IOException.class,() -> LooPsis.evaluate(x,1));
        for (double e : new double[]{-1,0,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IOException.class,() -> LooPsis.evaluate(new double[]{1,2},e));
    }
}
