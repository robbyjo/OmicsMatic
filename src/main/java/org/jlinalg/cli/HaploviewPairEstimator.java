/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Haploview 4.2 two-locus EM, likelihood surface and original display precision. */
final class HaploviewPairEstimator {
    private HaploviewPairEstimator() {}
    record Result(double dprime,double lod,double r2,double low,double high) {}
    private static final double FLOOR=1e-10, LN10=Math.log(10);
    static double round(double x,int digits) { double f=Math.pow(10,digits);return Math.rint(f*x)/f; }

    /** Ordered 00,01,10,11 chromosome counts in known phase, plus unresolved double heterozygotes. */
    static Result estimate(int[] known,int ambiguous) {
        int n=known[0]+known[1]+known[2]+known[3]+2*ambiguous;
        if(ambiguous==0 && (known[0]+known[1]==0 || known[2]+known[3]==0 || known[0]+known[2]==0 || known[1]+known[3]==0))
            return new Result(1,0,0,0,0);
        double p=(known[0]+known[1]+ambiguous)/(double)n, q=(known[0]+known[2]+ambiguous)/(double)n;
        double pbar=1-p,qbar=1-q;
        double[] h=new double[4];
        int certain=n-2*ambiguous;
        for(int k=0;k<4;k++)h[k]=Math.max(FLOOR,(known[k]+0.1)/(certain+0.4));
        double prev=-999999999.;
        for(int iteration=1;iteration<1000;iteration++) {
            double log=(known[0]*Math.log(h[0])+known[1]*Math.log(h[1])+
                known[2]*Math.log(h[2])+known[3]*Math.log(h[3]))/LN10 +
                ambiguous*Math.log(h[0]*h[3]+h[1]*h[2])/LN10;
            if(Math.abs(log-prev)<1e-8)break;
            prev=log;
            double prod=h[0]*h[3]+h[1]*h[2];
            double coupling=ambiguous*(h[0]*h[3])/prod,repulsion=ambiguous*(h[1]*h[2])/prod;
            double a=known[0]+coupling,b=known[1]+repulsion,c=known[2]+repulsion,d=known[3]+coupling;
            double total=a+b+c+d;
            h[0]=Math.max(FLOOR,a/total);h[1]=Math.max(FLOOR,b/total);
            h[2]=Math.max(FLOOR,c/total);h[3]=Math.max(FLOOR,d/total);
        }
        double ll=logL(known,ambiguous,h);
        double nullL=(known[0]*Math.log(p*q)+known[1]*Math.log(p*qbar)+known[2]*Math.log(pbar*q)+
                     known[3]*Math.log(pbar*qbar)+ambiguous*Math.log(2*p*q*pbar*qbar))/LN10;
        double d=h[0]*h[3]-h[1]*h[2];
        if(d<0) {
            double t=h[0];h[0]=h[1];h[1]=t;t=h[3];h[3]=h[2];h[2]=t;
            q+=qbar;qbar=q-qbar;q-=qbar;
            known=new int[]{known[1],known[0],known[3],known[2]};
            d=h[0]*h[3]-h[1]*h[2];
        }
        double den=Math.min((h[0]+h[2])*(h[2]+h[3]),(h[0]+h[1])*(h[1]+h[3]));
        double r2=d*d/(p*pbar*q*qbar),sum=0;
        double[] surface=new double[101];
        for(int i=0;i<=100;i++) {
            double a=(i*.01)*den+p*q,b=p-a,c=q-a,e=pbar-c;
            if(i==100) {a=Math.max(a,FLOOR);b=Math.max(b,FLOOR);c=Math.max(c,FLOOR);e=Math.max(e,FLOOR);}
            double log=(known[0]*Math.log(a)+known[1]*Math.log(b)+known[2]*Math.log(c)+known[3]*Math.log(e)+
                        ambiguous*Math.log(a*e+b*c))/LN10;
            surface[i]=Math.pow(10,log-ll);sum+=surface[i];
        }
        int low=0,high=0;
        double acc=0;
        for(int i=0;i<=100;i++){
            acc+=surface[i];if(acc>0.05*sum && acc-surface[i]<0.05*sum){low=i-1;break;}
        }
        acc=0;
        for(int i=100;i>=0;i--){
            acc+=surface[i];if(acc>0.05*sum && acc-surface[i]<0.05*sum){high=Math.min(100,i+1);break;}
        }
        return new Result(round(d/den,3),round(ll-nullL,2),round(r2,3),low/100.,high/100.);
    }

    private static double logL(int[] k,int het,double[] h) {
        return (k[0]*Math.log(h[0])+k[1]*Math.log(h[1])+k[2]*Math.log(h[2])+k[3]*Math.log(h[3])+
            het*Math.log(h[0]*h[3]+h[1]*h[2]))/LN10;
    }

    /** Broad uses twice the smaller inclusive conditional heterozygote tail. */
    static double hwe(int hom0,int het,int hom1) {
        int count=hom0+het+hom1;
        if(count==0) return 0;
        int rare=2*Math.min(hom0,hom1)+het;
        int mode=(int)((double)rare*(2.0*count-rare)/(2.0*count));
        if((mode&1)!=(rare&1))mode++;
        double[] mass=new double[rare+1];mass[mode]=1;
        double sum=1;
        for(int h=mode;h>1;h-=2){
            int r=(rare-h)/2,c=count-h-r;
            mass[h-2]=(mass[h]*h*(h-1.0))/(4*(r+1.0)*(c+1.0));sum+=mass[h-2];
        }
        for(int h=mode;h<=rare-2;h+=2) {
            int r=(rare-h)/2,c=count-h-r;
            mass[h+2]=(mass[h]*4*r*c)/((h+2.0)*(h+1.0));sum+=mass[h+2];
        }
        double left=0,right=0;
        for(int i=het;i<=rare;i++) right+=mass[i]/sum;
        for(int i=het;i>=0;i--) left+=mass[i]/sum;
        return Math.min(1,2*Math.min(left,right));
    }
}
