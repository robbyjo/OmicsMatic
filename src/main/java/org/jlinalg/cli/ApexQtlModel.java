/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.F;
import org.apache.commons.math3.linear.*;
import org.jlinalg.settest.ScoreVariantKey;

/** Fixed-effect models from covariate-residualized, allele-oriented sufficient statistics. */
final class ApexQtlModel {
    record Fit(double beta,double se,double logP,long df,double r2,String status) {
        double p() { return Math.exp(logP); }
        boolean testable() { return status.equals("OK"); }
    }
    record Lead(int index,Fit marginal,Fit entry) {}
    record Selection(List<Lead> leads,List<Fit> joint,List<String> steps,String stop) {}

    final ApexQtlData.Gene gene;
    final long n,df;
    final String studyNames;
    final double[] u,v;
    final double[][] covariance;

    ApexQtlModel(ApexQtlData.Gene gene,ApexQtlData.Covariances matrices) throws IOException {
        this.gene=gene;
        int p=gene.shared().size();
        u=new double[p];v=new double[p];
        covariance=matrices==null ? null : new double[p][p];
        long sampleCount=0,degrees=0;
        var names=new ArrayList<String>();
        for (int s=0;s<gene.cohorts().size();s++) {
            var cohort=gene.cohorts().get(s);
            names.add(cohort.name());sampleCount=Math.addExact(sampleCount,cohort.n());
            degrees=Math.addExact(degrees,cohort.df());
            double weight=cohort.df()/cohort.rss();
            double[] score=new double[p];
            for (int i=0;i<p;i++) {
                var key=gene.shared().get(i);
                var marker=cohort.variants().get(key.unorientedIdentity());
                score[i]=key.alignmentSign(marker.key())*marker.score();
                u[i]+=weight*score[i];v[i]+=weight*marker.variance();
            }
            if (covariance!=null) {
                for (int i=0;i<p;i++) for (int j=0;j<p;j++) covariance[i][j]+=weight*matrices.matrix[s][i][j];
                try {
                    validateGram(matrices.matrix[s],score,cohort);
                } catch (IOException defect) {
                    if (!matrices.originalStore) throw defect;
                    matrices.failedGram[s]=true;
                }
            }
        }
        n=sampleCount;df=degrees;studyNames=String.join(",",names);
    }

    // Check the covariance remaining after projecting the genotypes onto the phenotype.
    // This checks score consistency, positive semidefiniteness and residual rank together.
    private static void validateGram(double[][] gram,double[] score,ApexQtlData.Cohort cohort) throws IOException {
        int p=score.length;
        int[] perm=new int[p];
        double[] sd=new double[p], marginal=new double[p];
        for (int i=0;i<p;i++) {
            perm[i]=i;sd[i]=Math.sqrt(gram[i][i]);
            marginal[i]=sd[i]==0 ? 0 : score[i]/sd[i]/Math.sqrt(cohort.rss());
        }
        for (int i=0;i<p;i++) for (int j=0;j<=i;j++) {
            double value=sd[i]==0 || sd[j]==0 ? 0 : gram[i][j]/sd[i]/sd[j]-marginal[i]*marginal[j];
            gram[i][j]=value;gram[j][i]=value;
        }
        final double tolerance=1e-8;
        for (int k=0;k<p;k++) {
            int pivot=k;
            for (int j=k+1;j<p;j++) if (gram[perm[j]][perm[j]]>gram[perm[pivot]][perm[pivot]]) pivot=j;
            int h=perm[pivot];perm[pivot]=perm[k];perm[k]=h;
            if (gram[h][h]<=tolerance) {
                for (int i=k;i<p;i++) for (int j=k;j<=i;j++)
                    if (Math.abs(gram[perm[i]][perm[j]])>tolerance*4) throw invalidGram(cohort);
                return;
            }
            if (k>=cohort.df()-1) throw invalidGram(cohort);
            double root=Math.sqrt(gram[h][h]);
            for (int i=k+1;i<p;i++) gram[perm[i]][h]/=root;
            for (int i=k+1;i<p;i++) for (int j=k+1;j<=i;j++) {
                int a=perm[i],b=perm[j];
                double residual=gram[a][b]-gram[a][h]*gram[b][h];
                gram[a][b]=residual;gram[b][a]=residual;
            }
        }
    }

    private static IOException invalidGram(ApexQtlData.Cohort c) {
        return new IOException("Inconsistent covariance/score matrix or residual rank for "+c.name()+
                ". Use unrounded signed cross-products, one sample mask, and the fitted null degrees of freedom.");
    }
    private static Fit unavailable(long df,double r2,String reason) {
        return new Fit(Double.NaN,Double.NaN,Double.NaN,df,r2,reason);
    }
    private static Fit estimate(double beta,double se,long df,double r2,boolean zeroScoreAllowed) {
        if (df<=0 || !Double.isFinite(beta) || !Double.isFinite(se) || !(se>0))
            return new Fit(Double.isFinite(beta) ? beta : Double.NaN,Double.isFinite(se) ? se : Double.NaN,
                    Double.NaN,df,r2,"UNDEFINED_RESIDUAL_VARIANCE");
        if (beta==0 && !zeroScoreAllowed) return new Fit(beta,se,Double.NaN,df,r2,"ZERO_SCORE");
        double t=beta/se,logP=F.cumulative(t*t,1,df,false,true);
        return new Fit(beta,se,logP,df,r2,"OK");
    }
    Fit marginal(int i,boolean ivw1) {
        if (!ivw1) return fit(u[i],v[i],df,df-1,0,true);
        double weightedU=0,weightedV=0;
        ScoreVariantKey key=gene.shared().get(i);
        for (var cohort:gene.cohorts()) {
            var variant=cohort.variants().get(key.unorientedIdentity());
            if (variant.variance()==0) return unavailable(df-1,0,"ZERO_COHORT_VARIANCE");
            double localBeta=variant.score()/variant.variance();
            double altRss=cohort.rss()-localBeta*variant.score();
            if (!(altRss>0)) return unavailable(df-1,0,"UNDEFINED_COHORT_RESIDUAL_VARIANCE");
            double weight=(cohort.df()-1)/altRss;
            weightedU+=weight*key.alignmentSign(variant.key())*variant.score();
            weightedV+=weight*variant.variance();
        }
        return estimate(weightedU/weightedV,Math.sqrt(1/weightedV),df-1,0,true);
    }
    private static Fit fit(double score,double variance,double rss,long residualDf,double r2,boolean allowZero) {
        if (!(variance>0)) return unavailable(residualDf,r2,"ZERO_GENOTYPE_VARIANCE");
        double beta=score/variance,altRss=rss-beta*score;
        return estimate(beta,Math.sqrt(altRss/variance/residualDf),residualDf,r2,allowZero);
    }

    final class Conditional {
        private final List<Integer> selected;
        private final DecompositionSolver solver;
        private final RealVector coefficients;
        private final double rss;
        Conditional(List<Integer> selected) {
            this.selected=List.copyOf(selected);
            int m=selected.size();
            if (m==0) {solver=null;coefficients=null;rss=df;return;}
            double[][] vss=new double[m][m];double[] us=new double[m];
            for (int i=0;i<m;i++) {
                us[i]=u[selected.get(i)];
                for (int j=0;j<m;j++) vss[i][j]=covariance[selected.get(i)][selected.get(j)];
            }
            solver=new CholeskyDecomposition(new Array2DRowRealMatrix(vss,false),1e-12,0).getSolver();
            var scores=new ArrayRealVector(us,false);
            coefficients=solver.solve(scores);
            rss=df-scores.dotProduct(coefficients);
        }
        Fit test(int i,double rsq,boolean screen) {
            int m=selected.size();long residualDf=df-m-1;
            double variance=v[i],score=u[i];
            if (variance<=0) return unavailable(residualDf,Double.NaN,"ZERO_GENOTYPE_VARIANCE");
            if (m>0) {
                double[] c=new double[m];
                for (int j=0;j<m;j++) c[j]=covariance[i][selected.get(j)];
                var cross=new ArrayRealVector(c,false);
                score-=cross.dotProduct(coefficients);
                variance-=cross.dotProduct(solver.solve(cross));
            }
            double fraction=variance/v[i],r2=Math.max(0,1-fraction);
            if (screen && !(fraction>1-rsq)) return unavailable(residualDf,r2,"RSQ_FILTER");
            return fit(score,variance,rss,residualDf,r2,false);
        }
    }

    Selection select(double alpha,double rsq,boolean backward,int maxSignals) {
        double logAlpha=Math.log(alpha);
        var leads=new ArrayList<Lead>();
        var chosen=new ArrayList<Integer>();
        var steps=new ArrayList<String>();
        var marginal=new Conditional(List.of());
        String stop="CONVERGED";
        for (int step=0;step<100;step++) {
            var conditional=new Conditional(chosen);
            int best=-1;Fit bestFit=null;
            for (int i=0;i<v.length;i++) {
                if (chosen.contains(i)) continue;
                Fit candidate=conditional.test(i,rsq,true);
                if (candidate.testable() && (best<0 || candidate.logP<bestFit.logP)) {
                    best=i;bestFit=candidate;
                }
            }
            boolean changed=false;
            if (best>=0 && (chosen.isEmpty() || bestFit.logP<logAlpha)) {
                leads.add(new Lead(best,marginal.test(best,rsq,true),bestFit));chosen.add(best);
                steps.add("ADD "+gene.shared().get(best));changed=true;
            }
            if (backward && chosen.size()>1) {
                int worst=-1;double highest=Double.NEGATIVE_INFINITY;
                for (int j=0;j<chosen.size();j++) {
                    Fit joint=joint(chosen,j);
                    double logP=joint.testable() ? joint.logP : Double.POSITIVE_INFINITY;
                    if (logP>highest) {highest=logP;worst=j;}
                }
                if (worst>=0 && worst<chosen.size()-1 && highest>logAlpha) {
                    steps.add("DROP "+gene.shared().get(chosen.remove(worst)));leads.remove(worst);changed=true;
                }
            }
            if (!changed) break;
            if (chosen.size()>=maxSignals) {stop="MAX_SIGNALS";break;}
            if (step==99) stop="MAX_STEPS";
        }
        var finalFits=new ArrayList<Fit>();
        for (int i=0;i<chosen.size();i++) finalFits.add(joint(chosen,i));
        return new Selection(leads,finalFits,steps,stop);
    }
    private Fit joint(List<Integer> chosen,int j) {
        var other=new ArrayList<>(chosen);
        int target=other.remove(j);
        return new Conditional(other).test(target,1,false);
    }
}
