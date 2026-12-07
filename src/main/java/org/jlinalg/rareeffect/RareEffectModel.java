/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.rareeffect;

import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;

/** The gene-level and conditional variant-effect estimators in the P141 v1.5.2 release. */
public final class RareEffectModel {
    private RareEffectModel() {}
    public static final List<String> GROUPS=List.of("lof","missense","synonymous");
    public record Component(int columns,double trace,double delta,double moment,double jointMoment,
                            double tau,double adjusted,double h2) {}
    public record Fit(double[] effect,double[] preCorrection,double[] pev,double[] mac,boolean[] firth,
                      Component[] components,double sigmaSq,double sign,boolean joint,int ridgeIterations,
                      int firthFallbacks) {}
    private record Group(int[] axis,RealMatrix gram,RealVector score,double trace,
                         double moment,double delta,double tau,double[] beta) {}
    private record Ridge(double[] beta,double[] pev,int iterations) {}

    /** Dosages count the internally modeled allele, in the sample order of residual. Binary fitted means
     * and offsets are aligned to the same rows. sigmaSq is the variance over the full null-model sample. */
    public static Fit fit(double[][] genotypes,int[] annotation,double[] residual,double sigmaSq,
                          double[] phenotype,double[] mu,double[] offset,boolean adaptive) {
        int n=residual.length,p=annotation.length;
        if(n<2||p==0||n!=genotypes.length||!(sigmaSq>0)||!Double.isFinite(sigmaSq))
            throw new IllegalArgumentException("A nonconstant null response and at least one gene variant are required.");
        boolean binary=phenotype!=null;
        if(binary&&(phenotype.length!=n||mu.length!=n||offset.length!=n)) throw new IllegalArgumentException("Binary null dimensions differ.");
        double[][] x=new double[n][p];
        double[] mac=new double[p],rawSquare=new double[3];
        double noiseDenominator=binary?0:n,yy=0;
        for(int i=0;i<n;i++) {
            if(genotypes[i].length!=p||!Double.isFinite(residual[i])) throw new IllegalArgumentException("Invalid genotype row or working residual.");
            double v=binary?mu[i]*(1-mu[i]):1;
            if(!(v>0)||!Double.isFinite(v)) throw new IllegalArgumentException("Binary fitted probabilities must be strictly between zero and one.");
            if(binary) noiseDenominator+=1/v;
            double scale=Math.sqrt(v);
            yy+=residual[i]*residual[i];
            for(int j=0;j<p;j++) {
                double g=genotypes[i][j];
                if(!Double.isFinite(g)||g<0||annotation[j]<0||annotation[j]>2) throw new IllegalArgumentException("Invalid prepared gene dosage or annotation.");
                rawSquare[annotation[j]]+=g*g; mac[j]+=g; x[i][j]=scale*g;
            }
        }
        RealMatrix design=new Array2DRowRealMatrix(x,false);
        RealVector y=new ArrayRealVector(residual,false);
        RealMatrix gram=design.transpose().multiply(design);
        RealVector score=design.preMultiply(y);
        Group[] groups=new Group[3];
        double[] jointMoment={Double.NaN,Double.NaN,Double.NaN},adjusted=new double[3];
        boolean joint=true;
        for(int a=0;a<3;a++) {
            int target=a;
            int[] axis=java.util.stream.IntStream.range(0,p).filter(j->annotation[j]==target).toArray();
            if(axis.length==0) {joint=false;continue;}
            var sub=new Array2DRowRealMatrix(n,axis.length);
            for(int j=0;j<axis.length;j++) sub.setColumn(j,design.getColumn(axis[j]));
            RealMatrix within=gram.getSubMatrix(axis,axis);
            RealVector u=new ArrayRealVector(Arrays.stream(axis).mapToDouble(score::getEntry).toArray(),false);
            groups[a]=estimate(axis,sub,within,u,y,yy,sigmaSq);
            adjusted[a]=groups[a].tau;
        }
        if(joint) {
            // Frobenius products are traces of pairs of annotation-specific genomic kernels.
            double[][] terms=new double[4][4];double[] rhs=new double[4];
            for(int a=0;a<3;a++) {
                rhs[a]=groups[a].score.dotProduct(groups[a].score);
                terms[a][3]=terms[3][a]=groups[a].trace;
                for(int b=0;b<=a;b++) {
                    var cross=gram.getSubMatrix(groups[a].axis,groups[b].axis);
                    double norm=cross.getFrobeniusNorm();
                    terms[a][b]=terms[b][a]=norm*norm;
                }
            }
            terms[3][3]=n;rhs[3]=yy;
            var moments=solver(new Array2DRowRealMatrix(terms,false)).solve(new ArrayRealVector(rhs,false));
            for(int a=0;a<3;a++) {
                jointMoment[a]=moments.getEntry(a);
                if(jointMoment[a]>0 && groups[a].moment>0) adjusted[a]*=jointMoment[a]/groups[a].moment;
            }
        }
        double[] tau=new double[p],beta=new double[p],pev=new double[p];
        Component[] components=new Component[3];
        for(int a=0;a<3;a++) {
            var g=groups[a];
            if(g==null) {components[a]=new Component(0,0,Double.NaN,Double.NaN,Double.NaN,0,0,0);continue;}
            if(!(adjusted[a]>0)||!Double.isFinite(adjusted[a])) throw new IllegalArgumentException("Invalid adjusted variance for "+GROUPS.get(a));
            double genetic=adjusted[a]*rawSquare[a];
            components[a]=new Component(g.axis.length,g.trace,g.delta,g.moment,jointMoment[a],g.tau,adjusted[a],
                    Math.max(0,genetic/(genetic+sigmaSq*noiseDenominator)));
            for(int j=0;j<g.axis.length;j++) {tau[g.axis[j]]=adjusted[a];beta[g.axis[j]]=g.beta[j];}
            if(!joint&&!adaptive) {
                RealMatrix inverse=inversePrecision(g.gram,sigmaSq,adjusted[a]);
                for(int j=0;j<g.axis.length;j++) pev[g.axis[j]]=Math.abs(inverse.getEntry(j,j));
            }
        }
        int iters=0;
        if(adaptive) {
            Ridge ridge=ridge(gram,score,tau,sigmaSq);
            beta=ridge.beta;pev=ridge.pev;iters=ridge.iterations;
        } else if(joint) {
            RealMatrix precision=gram.scalarMultiply(1/sigmaSq);
            for(int j=0;j<p;j++) precision.addToEntry(j,j,1/tau[j]);
            RealMatrix inv=solver(precision).getInverse();
            beta=inv.operate(score.mapDivide(sigmaSq)).toArray();
            for(int j=0;j<p;j++) pev[j]=Math.abs(inv.getEntry(j,j));
        }
        double[] effect=beta.clone();boolean[] corrected=new boolean[p];
        int fallbacks=0;
        if(binary) {
            var base=RareEffectFirth.nullModel(phenotype,offset);
            for(int a=0;a<3;a++) if(groups[a]!=null) {
                var estimates=RareEffectFirth.group(genotypes,groups[a].axis,phenotype,offset,base,adjusted[a]);
                fallbacks+=estimates.fallbacks();
                for(int k=0;k<groups[a].axis.length;k++) {
                    int j=groups[a].axis[k];
                    if(Math.abs(beta[j])>=Math.log(2)) { effect[j]=estimates.beta()[k];corrected[j]=true; }
                }
            }
        }
        double direction=0;
        for(int j=0;j<p;j++) {
            if(!Double.isFinite(effect[j])||!Double.isFinite(pev[j])||pev[j]<0)
                throw new IllegalArgumentException("Nonfinite final variant effect or prediction error variance.");
            if(groups[0]==null||annotation[j]==0) direction+=mac[j]*effect[j];
        }
        return new Fit(effect,beta,pev,mac,corrected,components,sigmaSq,Math.signum(direction),joint,iters,fallbacks);
    }

    private static Group estimate(int[] axis,RealMatrix x,RealMatrix gram,RealVector score,RealVector y,double yy,double sigmaSq) {
        int n=x.getRowDimension();
        double trace=gram.getTrace(),frob=gram.getFrobeniusNorm();
        double[] moments=solver(new Array2DRowRealMatrix(new double[][]{{frob*frob,trace},{trace,n}},false))
                .solve(new ArrayRealVector(new double[]{score.dotProduct(score),yy},false)).toArray();
        var svd=new SingularValueDecomposition(x);
        double[] singular=svd.getSingularValues();int rank=svd.getRank();
        if(rank==0) throw new IllegalArgumentException("A modeled annotation has zero rank.");
        var u=svd.getU().getSubMatrix(0,n-1,0,rank-1);
        double[] uty=u.preMultiply(y).toArray(),spectrum=new double[rank];
        for(int k=0;k<rank;k++) spectrum[k]=singular[k]*singular[k];
        var remainder=y.subtract(u.operate(new ArrayRealVector(uty,false)));
        double residualNorm=remainder.dotProduct(remainder);
        var profile=new UnivariateObjectiveFunction(delta->{
            double logdet=0,quad=0;
            for(int k=0;k<rank;k++) {double v=spectrum[k]+delta;logdet+=Math.log(v);quad+=uty[k]*uty[k]/v;}
            quad+=residualNorm/delta;
            return -.5*(n*Math.log(2*Math.PI)+logdet+(n-rank)*Math.log(delta)+n+n*Math.log(quad/n));
        });
        double low=1e-10, high=1e6, start=low+(.5*(3-Math.sqrt(5)))*(high-low);
        double eps=Math.sqrt(Math.ulp(1.0));
        double delta=new BrentOptimizer(eps,eps/3).optimize(new MaxEval(512),profile,GoalType.MAXIMIZE,
                new SearchInterval(low,high,start)).getPoint();
        double[] shrink=new double[rank];
        for(int k=0;k<rank;k++) shrink[k]=uty[k]/(spectrum[k]+delta);
        double[] beta=x.preMultiply(u.operate(shrink));
        return new Group(axis,gram,score,trace,moments[0],delta,sigmaSq/delta,beta);
    }
    private static DecompositionSolver solver(RealMatrix m) {
        var solver=new LUDecomposition(m,Double.MIN_VALUE).getSolver();
        if(!solver.isNonSingular()) throw new IllegalArgumentException("Singular variance-component or genotype system. Check redundant annotation groups or constant columns.");
        return solver;
    }
    private static RealMatrix inversePrecision(RealMatrix gram,double sigmaSq,double tau) {
        RealMatrix result=gram.scalarMultiply(1/sigmaSq);
        for(int i=0;i<result.getRowDimension();i++) result.addToEntry(i,i,1/tau);
        return solver(result).getInverse();
    }
    private static Ridge ridge(RealMatrix gram,RealVector score,double[] tau,double sigmaSq) {
        int p=tau.length;
        double[] weights=new double[p],beta=new double[p];Arrays.fill(weights,1);
        int iterations=0;
        for(int step=1;step<=5;step++) {
            iterations=step;
            var penalized=penalized(gram,tau,weights,sigmaSq);
            double[] next=solver(penalized).solve(score).toArray();
            double diff=0,norm=0,total=0;double[] invWeights=new double[p];
            for(int j=0;j<p;j++) {
                diff+=(next[j]-beta[j])*(next[j]-beta[j]);norm+=beta[j]*beta[j];
                invWeights[j]=1e-10+next[j]*next[j];total+=invWeights[j];
            }
            // The archive returns the preceding coefficients and weights on convergence.
            if(Math.sqrt(diff)<.01*Math.sqrt(norm)) break;
            beta=next;
            for(int j=0;j<p;j++) weights[j]=total/(p*invWeights[j]);
        }
        var inv=solver(penalized(gram,tau,weights,sigmaSq)).getInverse();
        var cov=inv.multiply(gram).multiply(inv).scalarMultiply(sigmaSq);
        double[] pev=new double[p];for(int j=0;j<p;j++) pev[j]=cov.getEntry(j,j);
        return new Ridge(beta,pev,iterations);
    }
    private static RealMatrix penalized(RealMatrix gram,double[] tau,double[] weights,double sigmaSq) {
        var m=gram.copy();for(int j=0;j<tau.length;j++) m.addToEntry(j,j,sigmaSq/tau[j]*weights[j]);return m;
    }
}
