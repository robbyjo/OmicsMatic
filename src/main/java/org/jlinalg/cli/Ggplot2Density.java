/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.apache.commons.math3.complex.Complex;
import org.apache.commons.math3.stat.descriptive.moment.StandardDeviation;
import org.apache.commons.math3.transform.*;
import org.jlinalg.cytometry.CytometryIntensitySummary;

/** Equal-weight Gaussian estimator on the 512-point stats::density grid. */
final class Ggplot2Density {
    static final int N=512;
    record Grid(double[] x,double[] density,double bandwidth) {}
    static double quantile(double[] values,double p) {return CytometryIntensitySummary.quantileType7(values,p);}

    static Grid calculate(double[] values,double from,double to,double adjustment,boolean oldCoordinates) {
        double sd=new StandardDeviation().evaluate(values);
        double spread=Math.min(sd,(quantile(values,.75)-quantile(values,.25))/1.34);
        if (!(spread>0)) spread=sd>0?sd:Math.abs(values[0]);
        if (!(spread>0)) spread=1;
        double bw=.9*spread*Math.pow(values.length,-.2)*adjustment;
        return withBandwidth(values,from,to,bw,N,oldCoordinates);
    }

    /** R stats::density with explicit Gaussian bandwidth and requested output grid. */
    static Grid withBandwidth(double[] values,double from,double to,double bw,int outputPoints,boolean oldCoordinates) {
        if (outputPoints < 2 || outputPoints > (1 << 24)) throw new IllegalArgumentException("Unsupported density grid size");
        int fftSize = Math.max(N,Integer.highestOneBit(outputPoints-1) << 1);
        double low=from-4*bw,high=to+4*bw,step=(high-low)/(fftSize-1);
        if (!(step>0) || !Double.isFinite(step) || !(bw>0)) throw new IllegalArgumentException("Density grid outside numerical range");
        double[] mass=new double[2*fftSize],kernel=new double[2*fftSize];
        for (double v:values) {
            double position=(v-low)/step;
            int k=(int)Math.floor(position);
            double fraction=position-k;
            if(k>=0 && k<fftSize) mass[k]+=(1-fraction)/values.length;
            if(k>=-1 && k<fftSize-1) mass[k+1]+=fraction/values.length;
        }
        double kernelSpacing=oldCoordinates?2*(high-low)/(2*fftSize-1):step;
        for (int k=0;k<kernel.length;k++) {
            double z=Math.min(k,2*fftSize-k)*kernelSpacing/bw;
            kernel[k]=Math.exp(-.5*z*z)/(Math.sqrt(2*Math.PI)*bw);
        }
        var fft=new FastFourierTransformer(DftNormalization.STANDARD);
        Complex[] a=fft.transform(mass,TransformType.FORWARD),b=fft.transform(kernel,TransformType.FORWARD);
        for(int i=0;i<a.length;i++) a[i]=a[i].multiply(b[i].conjugate());
        a=fft.transform(a,TransformType.INVERSE);
        double[] density=new double[outputPoints],x=new double[outputPoints];
        for(int i=0;i<outputPoints;i++) {
            x[i]=i==outputPoints-1?to:from+i*((to-from)/(outputPoints-1));
            double position=Math.max(0,Math.min(fftSize-1,(x[i]-low)/step));
            int k=Math.min(fftSize-2,(int)position);
            double f=position-k;
            density[i]=(1-f)*Math.max(0,a[k].getReal())+f*Math.max(0,a[k+1].getReal());
        }
        return new Grid(x,density,bw);
    }

    static double interpolate(Grid g,double value) {
        if(g.x[0]==g.x[g.x.length-1]) return g.density[0];
        int k=Arrays.binarySearch(g.x,value);
        if(k>=0) return g.density[k];
        k=Math.max(0,Math.min(g.x.length-2,-k-2));
        double f=(value-g.x[k])/(g.x[k+1]-g.x[k]);
        return (1-f)*g.density[k]+f*g.density[k+1];
    }
}
