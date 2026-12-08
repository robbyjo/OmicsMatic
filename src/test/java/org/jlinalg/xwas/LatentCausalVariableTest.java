/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LatentCausalVariableTest {
    private long state=31;
    private double draw() {state=16807*state%2147483647;return state/2147483647.0;}
    private double[][] panel() {
        double[][] data=new double[4][503];
        for(int i=0;i<503;i++) {
            double ld=1+((i+1)*37%113)/5.0;
            double latent=(draw()<.12 ? 9:1)*(draw()-.5);
            data[0][i]=ld;
            data[1][i]=(latent+.8*(draw()-.5))*Math.sqrt(ld)+draw()-.5;
            data[2][i]=(.6*latent+2.5*(draw()-.5))*Math.sqrt(ld)+draw()-.5;
            data[3][i]=.1+draw();
        }
        return data;
    }
    private static double[] fields(LatentCausalVariable.Result r) {
        return new double[]{r.zscore(),r.pGcpZero(),r.gcp(),r.gcpSe(),r.rho(),r.rhoSe(),r.pPlusOne(),r.pMinusOne(),r.h2Z1(),r.h2Z2()};
    }
    @Test void originalNumericsAndBlockRemainder() {
        var a=panel();
        var r=LatentCausalVariable.fit(a[0],a[1],a[2],null,new LatentCausalVariable.Options(10,true,true,1,1,0,Integer.MAX_VALUE));
        assertArrayEquals(new double[]{3.0760892557565245e+00,1.3223242817396261e-02,6.4353459073365438e-01,2.0900353628664331e-01,6.3015350085349553e-01,5.2376457156510653e-02,4.7075344761452434e-02,1.5663237605565898e-05,6.0356957781394884e+00,1.2169637919005854e+01},fields(r),2e-11);
        assertEquals(450,r.blocks().get(9).firstOmitted());assertEquals(503,r.blocks().get(9).endOmitted());
        assertEquals(1,r.grid().stream().mapToDouble(LatentCausalVariable.Grid::posteriorMass).sum(),1e-13);
        assertTrue(r.warnings().stream().anyMatch(s->s.contains("Borderline")));
    }
    @Test void customWeightsAndDeletionSpecificInterceptFilter() {
        var a=panel();
        var r=LatentCausalVariable.fit(a[0],a[1],a[2],a[3],new LatentCausalVariable.Options(10,true,true,1,1,0,6));
        assertArrayEquals(new double[]{9.5144324265338298e+00,5.4064739915784431e-06,8.3252684094099549e-01,1.1407006939304856e-01,5.3493797711674618e-01,5.6064518013041915e-02,2.9287620689579097e-01,1.2751258500610623e-09,7.8873649220003079e+00,1.7765163785797188e+01},fields(r),2e-11);
        assertTrue(r.warnings().isEmpty());
    }
    @Test void fixedSamplingCovarianceAndTraitOrder() {
        var a=panel();var opt=new LatentCausalVariable.Options(10,false,false,100,150,.001,30);
        var r=LatentCausalVariable.fit(a[0],a[1],a[2],null,opt);
        assertArrayEquals(new double[]{5.4204075616456109e+00,4.2161414420744222e-04,5.8156276038015242e-01,8.4552393157931074e-02,5.9497491879079001e-01,4.9084581287580406e-02,1.0767910318016301e-04,6.3211676841487282e-07,1.1790134367898730e+01,1.7739817061463860e+01},fields(r),2e-11);
        var swapped=LatentCausalVariable.fit(a[0],a[2],a[1],null,new LatentCausalVariable.Options(10,false,false,150,100,.001,30));
        assertEquals(-r.gcp(),swapped.gcp(),1e-12);assertEquals(r.pPlusOne(),swapped.pMinusOne(),1e-12);
    }
    @Test void rejectSingularIntercept() {
        var a=panel(); java.util.Arrays.fill(a[0],1);
        assertThrows(IllegalArgumentException.class,()->LatentCausalVariable.fit(a[0],a[1],a[2],null,LatentCausalVariable.Options.defaults()));
    }
}
