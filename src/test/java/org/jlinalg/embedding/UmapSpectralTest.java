/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class UmapSpectralTest {
    @Test void pathHasTheNonconstantNormalizedLaplacianModes() {
        int n = 11;
        int[] offsets = new int[n+1], columns = new int[2*n-2];
        double[] weights = new double[columns.length];
        Arrays.fill(weights,0.6);
        int p = 0;
        for (int i=0; i<n; i++) {
            if (i>0) columns[p++] = i-1;
            if (i+1<n) columns[p++] = i+1;
            offsets[i+1] = p;
        }
        double[][] coords = UmapSpectral.initialize(offsets,columns,weights,3,17);
        assertEquals(n,coords.length);
        for (int k=1; k<=3; k++) {
            // Path normalized-Laplacian eigenvectors are degree-scaled cosine modes.
            double projection = 0;
            for (int i=0; i<n; i++) {
                double mode = Math.cos(Math.PI*k*i/(n-1))*Math.sqrt((offsets[i+1]-offsets[i])/(n-1.0));
                projection += mode*coords[i][k-1];
            }
            assertEquals(1,Math.abs(projection),1e-10);
        }
    }

    @Test void repeatedCycleEigenvalueIsComparedByResidualAndOrthonormality() {
        int n = 96;
        int[] offsets = new int[n+1], columns = new int[2*n];
        double[] weights = new double[columns.length];
        Arrays.fill(weights,1);
        for (int i=0; i<n; i++) {
            int a = (i+n-1)%n, b = (i+1)%n;
            columns[2*i] = Math.min(a,b);
            columns[2*i+1] = Math.max(a,b);
            offsets[i+1] = 2*i+2;
        }
        double[][] coords = UmapSpectral.initialize(offsets,columns,weights,2,2);
        double[][] again = UmapSpectral.initialize(offsets,columns,weights,2,2);
        double product = 0, cosine = Math.cos(2*Math.PI/n);
        for (int i=0; i<n; i++) {
            assertArrayEquals(coords[i],again[i],0);
            product += coords[i][0]*coords[i][1];
        }
        assertEquals(0,product,1e-10);
        for (int d=0; d<2; d++) {
            double norm = 0, residual = 0, sum = 0;
            for (int i=0; i<n; i++) {
                double error = cosine*coords[i][d]-(coords[(i+1)%n][d]+coords[(i+n-1)%n][d])/2;
                norm += coords[i][d]*coords[i][d];
                residual += error*error;
                sum += coords[i][d];
            }
            assertEquals(1,norm,1e-10);
            assertEquals(0,sum,1e-10);
            assertTrue(Math.sqrt(residual)<=1.01e-7);
        }
    }

    @Test void disconnectedNoncontiguousVerticesAndIsolatesUseSeparateCenters() {
        // The first component is a path through vertices 0, 2, 4 and 5. Vertices 1 and 3 are isolated.
        int[] offsets = {0,1,1,3,3,5,6}, columns = {2,0,4,2,5,4};
        double[] weights = {0.3,0.3,0.75,0.75,0.4,0.4};
        double[][] x = UmapSpectral.initialize(offsets,columns,weights,2,123);
        double[][] y = UmapSpectral.initialize(offsets,columns,weights,2,123);
        double radius = Math.sqrt(.5);
        for (int i=0; i<x.length; i++) {
            assertArrayEquals(x[i],y[i],0);
            double first = i==1 ? 0 : i==3 ? -1 : 1;
            double second = i==1 ? 1 : 0;
            assertTrue(Math.abs(x[i][0]-first)<=radius+1e-12);
            assertTrue(Math.abs(x[i][1]-second)<=radius+1e-12);
        }
    }

    @Test void manyIsolatesAreSeededAndFinite() {
        int[] offsets = new int[1001];
        double[][] x = UmapSpectral.initialize(offsets,new int[0],new double[0],3,12);
        double[][] y = UmapSpectral.initialize(offsets,new int[0],new double[0],3,13);
        assertEquals(1000,x.length);
        assertNotEquals(x[0][0],y[0][0]);
        for (double[] v : x) {
            assertEquals(3,v.length);
            for (double value : v) assertTrue(Double.isFinite(value));
        }
    }

    @Test void rejectsMalformedCsrAndNonpositiveOrAsymmetricEdges() {
        int[] offsets = {0,1,2}, columns = {1,0};
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(offsets,columns,new double[]{1,1},1,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(new int[]{0,2,1},new int[]{1},new double[]{1},2,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(new int[]{0,1,1},new int[]{1},new double[]{1},2,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(new int[]{0,0,1},new int[]{0},new double[]{1},2,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(offsets,new int[]{0,1},new double[]{1,1},2,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(offsets,columns,new double[]{1,.5},2,0));
        for (double bad : new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(offsets,columns,new double[]{bad,bad},2,0));
        assertThrows(IllegalArgumentException.class,()->UmapSpectral.initialize(
                new int[]{0,2,3},new int[]{1,1,0},new double[]{1,1,1},2,0));
    }
}
