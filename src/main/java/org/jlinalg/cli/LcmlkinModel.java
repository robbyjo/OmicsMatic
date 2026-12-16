/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Concave likelihood of an outbred pair under zero, one or two alleles identical by descent. */
final class LcmlkinModel {
    private LcmlkinModel() {}
    static final int[] FIRST={0,2,0,1,1,2,0,1,2};
    static final int[] SECOND={2,0,1,0,2,1,0,1,2};

    /** Marginalize both genotypes conditional on the shared founder allele(s). */
    static void emissions(double p,double[] first,int a,double[] second,int b,double[] out) {
        double q=1-p;
        double aRef=p*first[a]+q*first[a+1], aAlt=p*first[a+1]+q*first[a+2];
        double bRef=p*second[b]+q*second[b+1], bAlt=p*second[b+1]+q*second[b+2];
        out[0]=(p*aRef+q*aAlt)*(p*bRef+q*bAlt);
        out[1]=p*aRef*bRef+q*aAlt*bAlt;
        out[2]=p*p*first[a]*second[b]+2*p*q*first[a+1]*second[b+1]+q*q*first[a+2]*second[b+2];
    }
    record Fit(double[] coefficients,String status,double relativeLogLikelihood) {}

    static final class Data {
        private final double[] values;
        int used, informative;
        private double direction1,direction2;
        private boolean rankTwo;
        Data(int sites) {values=new double[Math.multiplyExact(3,sites)];}
        void add(double[] w) {
            double max=Math.max(w[0],Math.max(w[1],w[2]));
            if(max<=0) return;
            int off=3*used++;
            for(int k=0;k<3;k++) values[off+k]=w[k]/max;
            double d1=values[off+1]-values[off],d2=values[off+2]-values[off];
            double norm=Math.hypot(d1,d2);
            if(norm<1e-14) return;
            d1/=norm;d2/=norm;
            if(informative++==0) {direction1=d1;direction2=d2;}
            else if(Math.abs(direction1*d2-direction2*d1)>1e-12) rankTwo=true;
        }
        private double meanLog(double[] k) {
            double sum=0;
            for(int i=0;i<3*used;i+=3) {
                double prob=k[0]*values[i]+k[1]*values[i+1]+k[2]*values[i+2];
                if(prob<=0) return Double.NEGATIVE_INFINITY;
                sum+=Math.log(prob);
            }
            return sum/used;
        }
        /** At a global optimum every directional derivative towards a vertex is nonpositive. */
        private boolean stationary(double[] k) {
            double[] scores=new double[3];
            for(int i=0;i<3*used;i+=3) {
                double den=k[0]*values[i]+k[1]*values[i+1]+k[2]*values[i+2];
                if(den<=0) return false;
                for(int j=0;j<3;j++) scores[j]+=values[i+j]/den;
            }
            return Math.max(scores[0],Math.max(scores[1],scores[2]))/used<=1+2e-11;
        }
        private double[] edge(int a,int b) {
            double slopeLeft=0,slopeRight=0;
            for(int i=0;i<3*used;i+=3) {
                double wa=values[i+a],wb=values[i+b];
                if(wa==0 && wb==0) return null;
                slopeLeft+=wa==0?Double.POSITIVE_INFINITY:(wb-wa)/wa;
                slopeRight+=wb==0?Double.NEGATIVE_INFINITY:(wb-wa)/wb;
            }
            if(slopeLeft<=0 || slopeRight>=0)return null;
            double left=0,right=1,x=0.5;
            for(int it=0;it<70;it++){
                double score=0,information=0;
                for(int i=0;i<3*used;i+=3) {
                    double den=(1-x)*values[i+a]+x*values[i+b];
                    if(den==0) return null;
                    double delta=(values[i+b]-values[i+a])/den;
                    score+=delta;information+=delta*delta;
                }
                if(information==0) return null;
                if(Math.abs(score)<=1e-13*used || right-left<2e-15) break;
                if(score>0) left=x; else right=x;
                double next=x+score/information;
                x=next>left && next<right ? next : (left+right)/2;
            }
            if(x<1e-14 || x>1-1e-14) return null;
            double[] k=new double[3];k[a]=1-x;k[b]=x;return k;
        }
        private double[] interior() {
            double[] k={1.0/3,1.0/3,1.0/3};
            for(int it=0;it<100;it++){
                if(stationary(k)) return k;
                double u=0,v=0,uu=0,uv=0,vv=0;
                for(int i=0;i<3*used;i+=3){
                    double den=k[0]*values[i]+k[1]*values[i+1]+k[2]*values[i+2];
                    double d=(values[i+1]-values[i])/den,e=(values[i+2]-values[i])/den;
                    u+=d;v+=e;uu+=d*d;uv+=d*e;vv+=e*e;
                }
                double det=uu*vv-uv*uv;
                if(!(det>0))return null;
                double s1=(vv*u-uv*v)/det,s2=(uu*v-uv*u)/det;
                double[] step={-s1-s2,s1,s2};
                double t=1;
                for(int j=0;j<3;j++)if(step[j]<0)t=Math.min(t,-0.99*k[j]/step[j]);
                double prev=meanLog(k);
                double[] next=new double[3];
                for(;;){
                    for(int j=0;j<3;j++) next[j]=k[j]+t*step[j];
                    if(meanLog(next)>=prev-2e-14)break;
                    t*=0.5;
                    if(t<1e-15) return null;
                }
                k=next;
            }
            return null;
        }
        private Fit result(double[] k,String status) {return new Fit(k,status,meanLog(k)*used);}
        private static Fit noFit(String status) {return new Fit(null,status,Double.NaN);}
        Fit fit() {
            if(used==0)return noFit("no-usable-sites");
            if(informative==0)return noFit("no-information");
            double[] axis={0,direction1,direction2};
            for(int j=0;j<3;j++){
                double[] k=new double[3];k[j]=1;
                if(stationary(k)){
                    if(!rankTwo){
                        double d1=axis[(j+1)%3]-axis[j],d2=axis[(j+2)%3]-axis[j];
                        if(Math.abs(d1)<1e-12 || Math.abs(d2)<1e-12 || Math.signum(d1)!=Math.signum(d2))
                            return noFit("non-identifiable");
                    }
                    return result(k,"vertex");
                }
            }
            if(!rankTwo)return noFit("non-identifiable");
            for(int j=0;j<3;j++){
                double[] k=edge(j,(j+1)%3);
                if(k!=null && stationary(k)) return result(k,"edge");
            }
            double[] k=interior();
            return k==null?noFit("non-convergence"):result(k,"interior");
        }
    }
}
