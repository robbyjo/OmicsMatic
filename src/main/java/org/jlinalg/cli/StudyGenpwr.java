/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.ChiSquare;
import jdistlib.NonCentralChiSquare;
import jdistlib.Normal;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Expected likelihood ratio power with possibly misspecified genetic models. */
final class StudyGenpwr {
    private StudyGenpwr() {}

    private static double[] coding(String kind) throws IOException {
        return switch (kind) {
            case "dominant" -> new double[]{0,1,1};
            case "recessive" -> new double[]{0,0,1};
            case "additive" -> new double[]{0,1,2};
            default -> throw new IOException("Use additive, dominant or recessive. Only test_model accepts 2df");
        };
    }

    private static double mean(double[] p, double[] x) {
        return p[0]*x[0]+p[1]*x[1]+p[2]*x[2];
    }

    private static double cov(double[] p, double[] x, double[] y) {
        double mx=mean(p,x), my=mean(p,y), v=0;
        for (int i=0;i<3;i++) v+=p[i]*(x[i]-mx)*(y[i]-my);
        return v;
    }

    // Gaussian LRT equals the change in residual log variance.
    private static double linear(double[] p, double[] x, double[] z, double effect, double sd) throws IOException {
        if (sd<=0) throw new IOException("sd_y must be positive");
        double v=cov(p,x,x), b=effect/sd;
        if (!(v*b*b<1)) throw new IOException("Check effect and sd_y units. The residual variance must be positive");
        double explained=z==null ? v : Math.pow(cov(p,x,z),2)/cov(p,z,z);
        return -Math.log1p(-b*b*explained);
    }

    private static double[] probabilities(double[] p, double[] x, double slope, double rate) {
        double intercept=Math.log(rate)-Math.log1p(-rate);
        double lo=intercept-Math.max(0,slope*x[2]), hi=intercept-Math.min(0,slope*x[2]);
        double[] y=new double[3];
        for (int j=0;j<90;j++) {
            double mid=(lo+hi)/2;
            for (int k=0;k<3;k++) {
                double t=mid+slope*x[k];
                y[k]=t<0 ? Math.exp(t)/(1+Math.exp(t)) : 1/(1+Math.exp(-t));
            }
            if (lo==mid || hi==mid) break;
            if (mean(p,y)<rate) lo=mid;
            else hi=mid;
        }
        return y;
    }

    private static double entropyTerm(double x, double base) {
        return x==0 ? 0 : x*Math.log(x/base);
    }

    // Match both score equations in the expected 2 x 3 table at the study case fraction.
    private static double logistic(double[] p, double[] x, double[] z, double odds, double rate) throws IOException {
        if (odds<=0 || rate<=0 || rate>=1) throw new IOException("Use positive odds ratio and 0 < case_rate < 1");
        if (odds==1) return 0;
        double slope=Math.log(odds);
        double[] y=probabilities(p,x,slope,rate), fitted=y;
        if (z!=null && !Arrays.equals(z,x)) {
            if (z[2]==1) {
                fitted=y.clone();
                int i=z[1]==0 ? 0 : 1;
                fitted[i]=fitted[i+1]=(p[i]*y[i]+p[i+1]*y[i+1])/(p[i]+p[i+1]);
            } else {
                double target=cov(p,z,y), low=Math.min(0,slope), high=Math.max(0,slope);
                for (int j=0;j<80;j++) {
                    double mid=(low+high)/2;
                    fitted=probabilities(p,z,mid,rate);
                    if (mid==low || mid==high) break;
                    if (cov(p,z,fitted)<target) low=mid;
                    else high=mid;
                }
            }
        }
        // At the MLE the expected and fitted sufficient statistics coincide.
        double gain=0;
        for (int i=0;i<3;i++) {
            double q=fitted[i];
            if (q<0 || q>1) throw new IOException("Unstable probability. Check effect and case fraction");
            gain+=p[i]*(entropyTerm(q,rate)+entropyTerm(1-q,1-rate));
        }
        return 2*Math.max(0,gain);
    }

    static double power(double ncp, double alpha, boolean two) throws IOException {
        if (!Double.isFinite(ncp) || ncp<0 || alpha<=0 || alpha>=1)
            throw new IOException("Check noncentrality and 0 < alpha < 1");
        if (ncp==0) return alpha;
        double value;
        if (two) {
            double q=ChiSquare.quantile(alpha,2,false,false);
            if (Math.sqrt(ncp)-Math.sqrt(q)>10) return 1;
            value=NonCentralChiSquare.cumulative(q,2,ncp,false,false);
        } else {
            double q=Normal.quantile(alpha/2,0,1,false,false);
            value=Normal.cumulative(Math.sqrt(ncp)-q,0,1,true,false)
                    +Normal.cumulative(-Math.sqrt(ncp)-q,0,1,true,false);
        }
        if (!Double.isFinite(value) || value<0 || value>1) throw new IOException("Unstable power. Check input scales");
        return value;
    }

    static void run(Path path, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        int count=0, rare=0;
        var seen=new HashSet<String>();
        try (var in=open(path,"id","family","n","maf","effect","alpha","true_model","test_model");
             var out=Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            out.write("id\tfamily\ttrue_model\ttest_model\tdf\tncp\talpha\tpower\n");
            for (var row:in) {
                String id=field(row,"id");
                if (id.matches("(?s).*[\\t\\r\\n].*") || !seen.add(id)) throw new IOException("Supply one unique single-line id per scenario");
                String kind=field(row,"family"), truth=field(row,"true_model"), test=field(row,"test_model");
                int n=positive(field(row,"n"),"n");
                double m=number(field(row,"maf"),"maf"), alpha=number(field(row,"alpha"),"alpha");
                double effect=number(field(row,"effect"),"effect");
                if (m<=0 || m>0.5) throw new IOException("Supply minor allele frequency in (0, 0.5] with effects oriented to that allele");
                boolean two=test.equals("2df");
                double[] x=coding(truth), z=two ? null : coding(test);
                double[] p={(1-m)*(1-m),2*m*(1-m),m*m};
                if (n*p[2]<5) rare++;
                String key=switch(kind) {
                    case "linear" -> "sd_y";
                    case "logistic" -> "case_rate";
                    default -> throw new IOException("family must be linear or logistic");
                };
                if (!row.isMapped(key)) throw new IOException("Missing "+key+" for "+kind+" scenario");
                double parameter=number(field(row,key),key);
                double ncp=n*(kind.equals("linear") ? linear(p,x,z,effect,parameter) : logistic(p,x,z,effect,parameter));
                double value=power(ncp,alpha,two);
                out.write(id+"\t"+kind+"\t"+truth+"\t"+test+"\t"+(two?2:1)+"\t"+ncp+"\t"+alpha+"\t"+value+"\n");
                count++;
            }
        }
        if (count==0) throw new IOException("Supply one or more power scenarios");
        manifest.put("scenarios",count);
        warnings.add("Asymptotic power assumes Hardy-Weinberg genotype frequencies. Supply corrected effects on the appropriate scale. Logistic effects must be odds ratios.");
        if (rare>0) warnings.add(rare+" scenarios expect fewer than five minor homozygotes. Check sparse-cell power by simulation.");
    }
}
