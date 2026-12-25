/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.ChiSquare;

/**
 * Wilcox et al. (2025), supplementary methods pp. 6-10.
 * Probabilities and posterior columns are ordered 00, 10, 01, 11.
 * Inputs are aligned natural log Bayes factors at the supplied exponential rates.
 * When profiling the rates, maximize the alternative and the null separately.
 */
final class WilcoxJoint {
    private WilcoxJoint() {}

    record Result(double[] pi, double logLik, double nullLogLik, double statistic,
                  double p, double[][] posterior) {}

    static Result fit(double[] a, double[] b) {
        check(a,b);
        double[] independent = product(weight(a), weight(b));
        return result(a,b,independent,optimize(a,b,independent));
    }

    static Result fixed(double[] a, double[] b, double alpha1, double alpha2) {
        check(a,b);
        double[] independent = product(alpha1,alpha2);
        return result(a,b,independent,overlap(a,b,alpha1,alpha2,independent));
    }

    static double profile(double[] a, double[] b) {
        check(a,b);
        return likelihood(a,b,optimize(a,b,new double[]{.25,.25,.25,.25}),null);
    }

    static double profile(double[] a, double[] b, double alpha1, double alpha2) {
        check(a,b);
        return likelihood(a,b,overlap(a,b,alpha1,alpha2,product(alpha1,alpha2)),null);
    }

    private static void check(double[] a, double[] b) {
        if (a==null || b==null || a.length==0 || a.length!=b.length)
            throw new IllegalArgumentException("Supply aligned, nonempty log Bayes factor arrays");
        for (int i=0;i<a.length;i++)
            if (!Double.isFinite(a[i]) || !Double.isFinite(b[i]) || !Double.isFinite(a[i]+b[i]))
                throw new IllegalArgumentException("Check log Bayes factors at gene index "+i);
    }

    private static double[] product(double x, double y) {
        if (!(x>=0 && x<=1 && y>=0 && y<=1))
            throw new IllegalArgumentException("Both marginal probabilities must be in [0,1]");
        return new double[]{(1-x)*(1-y),x*(1-y),(1-x)*y,x*y};
    }

    private static Result result(double[] a, double[] b, double[] independent, double[] pi) {
        double[][] post = new double[a.length][4];
        double base = likelihood(a,b,independent,null);
        double ll = likelihood(a,b,pi,post);
        if (ll < base) {
            if (base-ll>1e-9+32*Math.ulp(base))
                throw new ArithmeticException("Joint likelihood below its feasible independent fit");
            pi=independent;
            ll=likelihood(a,b,pi,post);
        }
        double stat=2*(ll-base);
        return new Result(pi,ll,base,stat,ChiSquare.cumulative(stat,1,false,false),post);
    }

    private static double[] logs(double[] pi) {
        return new double[]{Math.log(pi[0]),Math.log(pi[1]),Math.log(pi[2]),Math.log(pi[3])};
    }

    private static double row(double a, double b, double[] lp, double[] post) {
        double w=lp[0], x=lp[1]+a, y=lp[2]+b, z=lp[3]+(a+b);
        double m=Math.max(Math.max(w,x),Math.max(y,z));
        w=Math.exp(w-m);
        x=Math.exp(x-m);
        y=Math.exp(y-m);
        z=Math.exp(z-m);
        double total=w+x+y+z;
        if (post!=null) {
            post[0]=w/total;
            post[1]=x/total;
            post[2]=y/total;
            post[3]=z/total;
        }
        return m+Math.log(total);
    }

    private static double likelihood(double[] a, double[] b, double[] pi, double[][] post) {
        double[] lp=logs(pi);
        double sum=0, correction=0;
        for (int i=0;i<a.length;i++) {
            double term=row(a[i],b[i],lp,post==null ? null : post[i])-correction;
            double next=sum+term;
            correction=(next-sum)-term;
            sum=next;
        }
        if (!Double.isFinite(sum)) throw new ArithmeticException("Nonfinite joint log likelihood");
        return sum;
    }

    private static double[] overlap(double[] a, double[] b, double x, double y, double[] independent) {
        if (x==0 || x==1 || y==0 || y==1) return independent;
        // Each feasible table is a convex combination of the two Frechet endpoints.
        double[] lo={Math.max(0,(1-x)-y),Math.min(x,1-y),Math.min(y,1-x),Math.max(0,x-(1-y))};
        double[] hi={1-Math.max(x,y),Math.max(0,x-y),Math.max(0,y-x),Math.min(x,y)};
        double[] logLo=logs(lo), logHi=logs(hi), ratio=new double[a.length];
        boolean flat=true;
        for (int i=0;i<a.length;i++) {
            if (a[i]==0 || b[i]==0) continue;
            ratio[i]=row(a[i],b[i],logHi,null)-row(a[i],b[i],logLo,null);
            if (ratio[i]!=0) flat=false;
        }
        if (flat) return independent;
        double t=weight(ratio);
        for (int j=0;j<4;j++) lo[j]=(1-t)*lo[j]+t*hi[j];
        return lo;
    }

    // Maximize sum log((1-t) + t*exp(logRatio)). The score decreases monotonically.
    static double weight(double[] logRatio) {
        int n=logRatio.length;
        double[] low=new double[n], high=new double[n], delta=new double[n];
        for (int i=0;i<n;i++) {
            double r=logRatio[i];
            low[i]=r>0 ? Math.exp(-r) : 1;
            high[i]=r>0 ? 1 : Math.exp(r);
            delta[i]=r>0 ? -Math.expm1(-r) : Math.expm1(r);
        }
        double left=0, right=1;
        for (int k=0;k<64;k++) {
            double t=k==0 ? 0 : k==1 ? 1 : (left+right)*.5;
            double score=0;
            for (int i=0;i<n;i++) score+=delta[i]/((1-t)*low[i]+t*high[i]);
            if (k==0 && score<=0) return 0;
            if (k==1 && score>=0) return 1;
            if (k>=2 && (score==0 || t==left || t==right)) return t;
            if (score>0) left=t;
            else right=t;
        }
        return (left+right)*.5;
    }

    private static double dot(double[] a, double[] b) {
        return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
    }

    // Concave in the four masses. Scale every row by its largest likelihood; this
    // leaves the optimizer unchanged and handles Bayes factors beyond exp(709).
    private static double[] optimize(double[] a, double[] b, double[] initial) {
        int n=a.length;
        boolean informativeA=false, informativeB=false;
        for (int i=0;i<n;i++) {
            informativeA |= a[i]!=0;
            informativeB |= b[i]!=0;
        }
        // A neutral margin leaves overlap unidentified. Use the independent maximizer.
        if (!informativeA || !informativeB) return product(weight(a),weight(b));
        double[][] f=new double[n][4];
        for (int i=0;i<n;i++) {
            double x=Math.exp(-Math.abs(a[i])), y=Math.exp(-Math.abs(b[i]));
            double x0=a[i]>0 ? x : 1, x1=a[i]>0 ? 1 : x;
            double y0=b[i]>0 ? y : 1, y1=b[i]>0 ? 1 : y;
            f[i][0]=x0*y0;
            f[i][1]=x1*y0;
            f[i][2]=x0*y1;
            f[i][3]=x1*y1;
        }
        double[] pi=initial, r=new double[4], den=new double[n];
        for (int iter=0;iter<160;iter++) {
            double[] g=new double[4];
            double[][] h=new double[4][4];
            for (int i=0;i<n;i++) {
                double[] v=f[i];
                double d=den[i]=dot(v,pi);
                if (!(d>0)) throw new ArithmeticException("Joint fit lost all support for a gene");
                // On the simplex subtracting a constant from all four scores is harmless.
                for (int j=0;j<4;j++) {
                    r[j]=(v[j]-d)/d;
                    g[j]+=r[j];
                    for (int k=0;k<=j;k++) h[j][k]+=r[j]*r[k];
                }
            }
            int best=0;
            for (int j=0;j<4;j++) {
                if (g[j]>g[best]) best=j;
                for (int k=0;k<j;k++) h[k][j]=h[j][k];
            }
            // The best directional derivative to a vertex bounds the remaining likelihood gain.
            if (g[best]-dot(g,pi)<=2e-12*n) return pi;
            double[] next=newton(g,h,pi);
            if (next==null || dot(g,next)<=dot(g,pi)) {
                next=new double[4];
                next[best]=1;
            }
            double[] shift=new double[4];
            for (int j=0;j<4;j++) shift[j]=next[j]-pi[j];
            double slope=dot(g,shift), t=1;
            for (;;) {
                double gain=0;
                for (int i=0;i<n;i++) {
                    double change=0;
                    for (int j=0;j<4;j++) change+=shift[j]*(f[i][j]-den[i]);
                    gain+=Math.log1p(t*change/den[i]);
                }
                if (Double.isFinite(gain) && gain>=.1*t*slope) break;
                t*=.5;
                if (t<1e-20) throw new ArithmeticException("Joint likelihood line search failed");
            }
            for (int j=0;j<4;j++) next[j]=(1-t)*pi[j]+t*next[j];
            pi=next;
        }
        throw new ArithmeticException("Joint mixture did not converge within 160 iterations");
    }

    // Maximize the Newton quadratic on all 15 nonempty faces. Singular faces
    // have an equally good solution on a smaller face. For each face, the last
    // mass is determined by the sum-to-one constraint.
    private static double[] newton(double[] g, double[][] h, double[] pi) {
        double bestGain=0;
        double[] best=null;
        int[] idx=new int[4];
        for (int face=1;face<16;face++) {
            int count=0;
            for (int j=0;j<4;j++) if ((face & (1<<j))!=0) idx[count++]=j;
            int m=count-1;
            // Subtract from the largest current mass to preserve rare probabilities.
            for (int u=0;u<m;u++) if (pi[idx[u]]>pi[idx[m]]) {
                int tmp=idx[m]; idx[m]=idx[u]; idx[u]=tmp;
            }
            int base=idx[m];
            double[][] lhs=new double[m][m];
            double[] rhs=new double[m];
            // H*pi is zero by construction. Substitute the mass at base
            // with 1 - sum(other masses) before differentiating the quadratic.
            for (int u=0;u<m;u++) {
                int j=idx[u];
                rhs[u]=g[j]-g[base]-h[j][base]+h[base][base];
                for (int v=0;v<m;v++) {
                    int k=idx[v];
                    lhs[u][v]=h[j][k]-h[j][base]-h[base][k]+h[base][base];
                }
            }
            if (!solve(lhs,rhs)) continue;
            double[] p=new double[4];
            p[base]=1;
            boolean feasible=true;
            for (int u=0;u<m;u++) {
                if (!(rhs[u]>=0)) feasible=false;
                p[idx[u]]=rhs[u];
                p[base]-=rhs[u];
            }
            if (!feasible || p[base]<0) continue;
            double[] d=new double[4];
            for (int j=0;j<4;j++) d[j]=p[j]-pi[j];
            double gain=dot(g,d);
            for (int j=0;j<4;j++) gain-=.5*d[j]*dot(h[j],d);
            if (gain>bestGain) {
                best=p;
                bestGain=gain;
            }
        }
        return best;
    }

    /** Cholesky solve in place for a reduced Hessian of size zero through three. */
    private static boolean solve(double[][] a, double[] b) {
        for (int i=0;i<b.length;i++) {
            for (int j=0;j<=i;j++) {
                double x=a[i][j];
                for (int k=0;k<j;k++) x-=a[i][k]*a[j][k];
                if (i==j) {
                    if (!(x>1e-14*a[i][i])) return false;
                    a[i][j]=Math.sqrt(x);
                } else a[i][j]=x/a[j][j];
            }
            for (int j=0;j<i;j++) b[i]-=a[i][j]*b[j];
            b[i]/=a[i][i];
        }
        for (int i=b.length-1;i>=0;i--) {
            for (int j=i+1;j<b.length;j++) b[i]-=a[j][i]*b[j];
            b[i]/=a[i][i];
        }
        return true;
    }
}
