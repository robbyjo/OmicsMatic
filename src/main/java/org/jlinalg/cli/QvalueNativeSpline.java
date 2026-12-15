/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** stats::smooth.spline conventions used by qvalue 2.30/2.34: cubic regression spline,
 *  banded penalized least squares, source knot rule, spar criterion and stopping rule. */
final class QvalueNativeSpline {
    private final double[] knots, response, rhs;
    private final double[][] design, gram, penalty;
    private final int[] starts;
    private final double min, width, ratio;
    private final int size;
    private double[] coefficients;

    private QvalueNativeSpline(double[] x,double[] y) throws IOException {
        if (x.length!=y.length || x.length<4) throw new IOException("A smoothing spline needs four distinct coordinates");
        int n=x.length;
        min=x[0]; width=x[n-1]-min;
        if (!(width>0) || !Double.isFinite(width)) throw new IOException("Invalid spline range");
        double mergeTolerance=1e-6*(QvalueNative.quantile(x,.75)-QvalueNative.quantile(x,.25));
        for(int i=0;i<n;i++) {
            if (!Double.isFinite(y[i])) throw new IOException("Nonfinite response in smoothing spline");
            if(i>0 && x[i]-x[i-1]<=mergeTolerance) throw new IOException("Lambda coordinates are duplicated or too close for the native spline; supply separated thresholds");
        }
        int knotCount=knotCount(n);
        size=knotCount+2;
        knots=new double[size+4];
        for (int i=0;i<knotCount;i++) {
            int index=i==knotCount-1?n-1:(int)(i*((n-1.0)/(knotCount-1)));
            knots[i+3]=(x[index]-min)/width;
        }
        Arrays.fill(knots,size+1,knots.length,1);
        response=y;
        gram=new double[size][4];penalty=new double[size][4];rhs=new double[size];
        design=new double[n][4];starts=new int[n];
        for (int i=0;i<n;i++) {
            double t=(x[i]-min)/width;
            int span=span(t), start=span-3;
            starts[i]=start;
            for (int j=0;j<4;j++) design[i][j]=basis(start+j,3,0,t,span);
            for (int j=0;j<4;j++) {
                rhs[start+j]+=y[i]*design[i][j];
                for (int h=0;h<=j;h++) gram[start+j][j-h]+=design[i][j]*design[i][h];
            }
        }
        for (int k=3;k<size;k++) {
            double lo=knots[k],hi=knots[k+1],dx=hi-lo;
            if(dx==0)continue;
            int start=k-3;
            double[] a=new double[4],b=new double[4];
            for (int i=0;i<4;i++) {
                a[i]=basis(start+i,3,2,lo,k);b[i]=basis(start+i,3,2,hi,k)-a[i];
            }
            for(int i=0;i<4;i++) for(int j=0;j<=i;j++)
                penalty[start+i][i-j]+=dx*(a[i]*a[j]+.5*(a[i]*b[j]+b[i]*a[j])+.3330*b[i]*b[j]);
        }
        double g=0,p=0;
        for (int i=2;i<size-3;i++) {g+=gram[i][0];p+=penalty[i][0];}
        ratio=g/p;
    }
    private static int knotCount(int n) {
        if(n<50)return n;
        if(n<200)return (int)(50*Math.pow(2,(n-50)/150.));
        if(n<800)return (int)(100*Math.pow(1.4,(n-200)/600.));
        if(n<3200)return (int)(140*Math.pow(200./140,(n-800)/2400.));
        return (int)(200+Math.pow(n-3200,.2));
    }
    private int span(double t) {
        if(t>=1)return size-1;
        int lo=3,hi=size;
        while(lo+1<hi){int m=(lo+hi)>>>1;if(knots[m]<=t)lo=m;else hi=m;}
        return lo;
    }
    private double basis(int i,int degree,int deriv,double t,int interval) {
        if(degree==0)return i==interval?1:0;
        double left=knots[i+degree]-knots[i],right=knots[i+degree+1]-knots[i+1],v=0;
        if(deriv>0) {
            if(left>0)v+=degree/left*basis(i,degree-1,deriv-1,t,interval);
            if(right>0)v-=degree/right*basis(i+1,degree-1,deriv-1,t,interval);
        } else {
            if(left>0)v+=(t-knots[i])/left*basis(i,degree-1,0,t,interval);
            if(right>0)v+=(knots[i+degree+1]-t)/right*basis(i+1,degree-1,0,t,interval);
        }
        return v;
    }
    static QvalueNativeSpline fit(double[] x,double[] y,double targetDf) throws IOException {
        var s=new QvalueNativeSpline(x,y);
        s.optimize(targetDf);
        return s;
    }
    double at(double x) {
        double t=(x-min)/width;
        int k=span(t);double v=0;
        for(int i=k-3;i<=k;i++)v+=basis(i,3,0,t,k)*coefficients[i];
        return v;
    }
    private static void solve(double[][] l,double[] x) {
        for(int i=0;i<x.length;i++) {
            for(int j=Math.max(0,i-3);j<i;j++)x[i]-=l[i][i-j]*x[j];
            x[i]/=l[i][0];
        }
        for(int i=x.length-1;i>=0;i--) {
            for(int j=i+1;j<Math.min(x.length,i+4);j++)x[i]-=l[j][j-i]*x[j];
            x[i]/=l[i][0];
        }
    }
    private double evaluate(double spar,double targetDf) {
        double lambda=ratio*Math.pow(16,6*spar-2);
        double[][] l=new double[size][4];
        for(int i=0;i<size;i++) for(int j=Math.max(0,i-3);j<=i;j++){
            double v=gram[i][i-j]+lambda*penalty[i][i-j];
            for(int k=Math.max(0,i-3);k<j;k++)v-=l[i][i-k]*l[j][j-k];
            if(i==j && !(v>0))return Double.POSITIVE_INFINITY;
            l[i][i-j]=i==j?Math.sqrt(v):v/l[j][0];
        }
        coefficients=rhs.clone();solve(l,coefficients);
        double trace=0;
        double[] col=new double[size];
        for(int i=0;i<size;i++) {
            Arrays.fill(col,0);col[i]=1;solve(l,col);
            trace+=gram[i][0]*col[i];
            for(int j=Math.max(0,i-3);j<i;j++)trace+=2*gram[i][i-j]*col[j];
        }
        if(Double.isFinite(targetDf))return 3+(targetDf-trace)*(targetDf-trace);
        double rss=0;
        for(int i=0;i<response.length;i++) {
            double residual=response[i];
            for(int j=0;j<4;j++)residual-=design[i][j]*coefficients[starts[i]+j];
            rss+=residual*residual;
        }
        double den=1-trace/response.length;
        return rss/(response.length*den*den);
    }

    private void optimize(double targetDf) throws IOException {
        // stats' sbart terminates with the coefficient vector of its most recent evaluation.
        double a=-1.5,b=1.5,gold=.38196601125010515;
        double x=a+gold*(b-a),w=x,v=x,d=0,e=0,fx=evaluate(x,targetDf),fw=fx,fv=fx;
        for(int iter=0;iter<500;iter++) {
            double mid=(a+b)/2,tol=2e-8*Math.abs(x)+1e-4/3;
            if(Math.abs(x-mid)<=2*tol-(b-a)/2) {
                if(coefficients==null || !Double.isFinite(fx))throw new IOException("Spline smoothing criterion was not finite");
                return;
            }
            boolean accepted=false;
            if(Math.abs(e)>tol && Double.isFinite(fv) && Double.isFinite(fw)) {
                double r=(x-w)*(fx-fv),q=(x-v)*(fx-fw),p=(x-v)*q-(x-w)*r;
                q=2*(q-r);if(q>0)p=-p;q=Math.abs(q);
                double previous=e;e=d;
                if(q!=0 && Math.abs(p)<Math.abs(.5*q*previous) && p>q*(a-x) && p<q*(b-x)) {
                    d=p/q;double u=x+d;
                    if(u-a<2*tol || b-u<2*tol)d=Math.copySign(tol,mid-x);
                    accepted=true;
                }
            }
            if(!accepted){e=x>=mid?a-x:b-x;d=gold*e;}
            double u=x+(Math.abs(d)>=tol?d:Math.copySign(tol,d));
            double fu=evaluate(u,targetDf);
            if(fu<=fx){
                if(u>=x)a=x;else b=x;
                v=w;fv=fw;w=x;fw=fx;x=u;fx=fu;
            }else{
                if(u<x)a=u;else b=u;
                if(fu<=fw || w==x){v=w;fv=fw;w=u;fw=fu;}
                else if(fu<=fv || v==x || v==w){v=u;fv=fu;}
            }
        }
        throw new IOException("Smoothing iteration limit reached");
    }
}
