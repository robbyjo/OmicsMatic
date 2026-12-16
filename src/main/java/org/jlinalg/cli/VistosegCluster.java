/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

final class VistosegCluster {
    record Result(byte[] labels,long[] counts,double[] meanA,double[] meanB,double sse,int iterations,boolean converged) {}
    private final int[] colors,counts;
    private final double[] a,b;
    private final int pixels;
    private final double meanA,meanB,sdA,sdB;
    VistosegCluster(int[] rgb) {
        int[] ordered=rgb.clone();Arrays.sort(ordered);
        int unique=1;
        for(int i=1;i<ordered.length;i++) if(ordered[i]!=ordered[i-1]) unique++;
        colors=new int[unique];counts=new int[unique];int index=-1;
        for(int code:ordered) {
            if(index<0 || code!=colors[index]) colors[++index]=code;
            counts[index]++;
        }
        pixels=ordered.length;
        float[] rawA=new float[unique],rawB=new float[unique];
        double sa=0,sb=0;
        for(int i=0;i<unique;i++) {
            VistosegColors.chroma(colors[i],rawA,rawB,i);
            sa+=rawA[i]*(double)counts[i];sb+=rawB[i]*(double)counts[i];
        }
        meanA=sa/pixels;meanB=sb/pixels;
        a=new double[unique];b=new double[unique];double va=0,vb=0;
        for(int i=0;i<unique;i++) {
            a[i]=rawA[i]-meanA;b[i]=rawB[i]-meanB;
            va+=a[i]*a[i]*counts[i];vb+=b[i]*b[i]*counts[i];
        }
        sdA=va==0?1:Math.sqrt(va/Math.max(1,pixels-1));sdB=vb==0?1:Math.sqrt(vb/Math.max(1,pixels-1));
        for(int i=0;i<unique;i++) {a[i]/=sdA;b[i]/=sdB;}
    }
    private record Model(int[] assignment,double[] ca,double[] cb,double sse,int iterations,boolean converged) {}
    Result fit(int[] rgb,int k,long seed,int maxIterations) throws IOException {
        if(k>colors.length) throw new IOException("Fewer distinct enhanced colors than requested clusters. Reduce --clusters");
        Model best=null;var random=new SplittableRandom(seed);
        for(int attempt=0;attempt<3;attempt++) {
            Model model=attempt(k,random,maxIterations);
            if(best==null||model.sse()<best.sse()) best=model;
        }
        byte[] labels=new byte[pixels];long[] populations=new long[k];double[] centroidA=new double[k],centroidB=new double[k];
        byte[] byColor=rgb.length>131072 ? new byte[1<<24] : null;
        for(int i=0;i<colors.length;i++) {
            int c=best.assignment()[i];populations[c]+=counts[i];
            if(byColor!=null) byColor[colors[i]]=(byte)(c+1);
        }
        for(int c=0;c<k;c++) {
            if(populations[c]==0) throw new IOException("Empty chromaticity cluster. Reduce --clusters or change --seed");
            centroidA[c]=best.ca()[c]*sdA+meanA;centroidB[c]=best.cb()[c]*sdB+meanB;
        }
        for(int i=0;i<rgb.length;i++) labels[i]=byColor==null?(byte)(best.assignment()[Arrays.binarySearch(colors,rgb[i])]+1):byColor[rgb[i]];
        return new Result(labels,populations,centroidA,centroidB,best.sse(),best.iterations(),best.converged());
    }
    private Model attempt(int k,SplittableRandom random,int limit) throws IOException {
        double[] ca=new double[k],cb=new double[k],nearest=new double[colors.length];
        Arrays.fill(nearest,1);
        for(int c=0;c<k;c++) {
            double total=0;
            for(int i=0;i<colors.length;i++) total+=counts[i]*nearest[i];
            if(!(total>0)) throw new IOException("Fewer distinct chromaticities than requested clusters. Reduce --clusters");
            double pick=random.nextDouble(total);int index=0;
            while(index<colors.length-1 && (pick-=counts[index]*nearest[index])>=0) index++;
            ca[c]=a[index];cb[c]=b[index];
            for(int i=0;i<colors.length;i++) {
                double da=a[i]-ca[c],db=b[i]-cb[c],distance=da*da+db*db;
                nearest[i]=c==0?distance:Math.min(nearest[i],distance);
            }
        }
        int[] assignment=new int[colors.length];boolean converged=false;int iterations=0;
        while(iterations<limit) {
            iterations++;double[] wa=new double[k],wb=new double[k];long[] mass=new long[k];
            assign(ca,cb,assignment,nearest);
            for(int i=0;i<colors.length;i++) {
                int c=assignment[i];mass[c]+=counts[i];wa[c]+=a[i]*counts[i];wb[c]+=b[i]*counts[i];
            }
            double motion=0;
            for(int c=0;c<k;c++) {
                double nextA,nextB;
                if(mass[c]==0) {
                    int far=0;
                    for(int i=1;i<nearest.length;i++) if(nearest[i]*counts[i]>nearest[far]*counts[far]) far=i;
                    nextA=a[far];nextB=b[far];nearest[far]=0;
                } else {nextA=wa[c]/mass[c];nextB=wb[c]/mass[c];}
                double da=ca[c]-nextA,db=cb[c]-nextB;motion=Math.max(motion,da*da+db*db);
                ca[c]=nextA;cb[c]=nextB;
            }
            if(motion<1e-8){converged=true;break;}
        }
        double sse=assign(ca,cb,assignment,nearest);
        return new Model(assignment,ca,cb,sse,iterations,converged);
    }
    private double assign(double[] ca,double[] cb,int[] assignment,double[] nearest) {
        double sse=0;
        for(int i=0;i<colors.length;i++) {
            double min=Double.POSITIVE_INFINITY;int winner=0;
            for(int c=0;c<ca.length;c++) {
                double da=a[i]-ca[c],db=b[i]-cb[c],distance=da*da+db*db;
                if(distance<min){min=distance;winner=c;}
            }
            nearest[i]=min;assignment[i]=winner;sse+=counts[i]*min;
        }
        return sse;
    }
}
