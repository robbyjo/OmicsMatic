/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import jdistlib.Binomial;
import jdistlib.math.Integrate;
import jdistlib.math.UnivariateFunction;

/** Per-SNP log likelihood and conditional selection grid in hardingnj/xpclr 1.1.2. */
final class XpClrLikelihood {
    private static final double[] GRID={0,0.00001,0.00005,0.0001,0.0002,0.0004,0.0006,0.0008,
                                        0.001,0.003,0.005,0.01,0.05,0.08,0.1,0.15};
    private record Key(int alt,int total,double freq,int c) {}
    record Fit(double best,double neutral,double selection) {}
    private final Map<Key,Double> cache=new LinkedHashMap<>(256,.75f,true) {
        @Override protected boolean removeEldestEntry(Map.Entry<Key,Double> ignored) { return size()>65536; }
    };
    private final double omega;
    long unconverged, zeroIntegrals;
    XpClrLikelihood(double omega) { this.omega=omega; }

    Fit fit(List<XpClrScanData.Site> sites,int[] indices,int[] denominators) {
        double[] terms=new double[indices.length], distance=new double[indices.length];
        for (int j=0;j<indices.length;j++) distance[j]=sites.get(indices[j]).genetic();
        double center=sum(distance)/distance.length;
        for (int j=0;j<indices.length;j++) distance[j]=Math.abs(distance[j]-center);
        double best=Double.NEGATIVE_INFINITY, neutral=Double.NaN, selection=0;
        for (double s:GRID) {
            for (int j=0;j<indices.length;j++) {
                var site=sites.get(indices[j]);
                int c=s==0 ? 100000 : (int)Math.rint(100000*(1-Math.exp(-Math.log(40000)*Math.max(distance[j],1e-7)/s)));
                var key=new Key(site.altA(),site.totalA(),site.freqB(),c);
                double ll=cache.computeIfAbsent(key,this::integrated);
                terms[j]=(1.0/denominators[j])*ll;
            }
            double model=sum(terms);
            if (s==0) neutral=model;
            if (model<=best) break;
            best=model;
            selection=s;
        }
        return new Fit(best,neutral,selection);
    }

    private double integrated(Key k) {
        double c=k.c/100000.0, p2=k.freq, var=omega*(p2*(1-p2));
        double scale=1.0/Math.sqrt(2*Math.PI*var), cc=c*c, cq=c*p2, denom=2*cc*var;
        UnivariateFunction density=p -> {
            double d=0;
            if (p<c) {
                double dx=p-cq;
                d=scale*((c-p)/cc)*Math.exp(-(dx*dx)/denom);
            }
            if (p>1-c) {
                double z=p+c-1, dx=z-cq;
                d+=scale*(z/cc)*Math.exp(-(dx*dx)/denom);
            }
            return d;
        };
        var joint=Integrate.integrate(p -> density.eval(p)*Binomial.density(k.alt,k.total,p,false), .001,.999,0,.001,50);
        var base=Integrate.integrate(density,.001,.999,0,.001,50);
        if (joint.ier!=0 || base.ier!=0) unconverged++;
        if (joint.result==0 || base.result==0) { zeroIntegrals++; return -1800.0; }
        if (!(joint.result>0 && base.result>0 && Double.isFinite(joint.result) && Double.isFinite(base.result)))
            throw new ArithmeticException("Nonfinite or negative XP-CLR likelihood integral at allele counts " + k.alt + "/" + k.total);
        return Math.log(joint.result)-Math.log(base.result);
    }

    /** NumPy pairwise contiguous double reduction, including its small-block order. */
    static double sum(double[] values) { return sum(values,0,values.length); }
    private static double sum(double[] v,int start,int n) {
        if (n<8) {
            double s=-0.0;
            for (int i=0;i<n;i++) s+=v[start+i];
            return s;
        }
        if (n<=128) {
            double a=v[start], b=v[start+1], c=v[start+2], d=v[start+3],
                   e=v[start+4], f=v[start+5], g=v[start+6], h=v[start+7];
            int i=8;
            for (;i<=n-8;i+=8) {
                a+=v[start+i]; b+=v[start+i+1]; c+=v[start+i+2]; d+=v[start+i+3];
                e+=v[start+i+4]; f+=v[start+i+5]; g+=v[start+i+6]; h+=v[start+i+7];
            }
            double result=((a+b)+(c+d))+((e+f)+(g+h));
            for (;i<n;i++) result+=v[start+i];
            return result;
        }
        int left=(n/2)&~7;
        return sum(v,start,left)+sum(v,start+left,n-left);
    }
}
