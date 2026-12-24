/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import java.util.function.DoubleFunction;
import org.apache.commons.math3.exception.MathIllegalStateException;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;

/** MSstats 4.8.7 groupComparison on log2 summaries. Select the model
 * after dropping missing intensities, except for the study-wide repeated flag. */
final class MsstatsRepeated {
    private MsstatsRepeated() {}
    static final String HEADER = "Protein\tModel\tRuns\tSubjects\tConditions\tCells\tDF\tSubjectVariance"
            + "\tConditionSubjectVariance\tResidualVariance\tStatus";
    private static final double NA=Double.NaN;

    /** Sufficient statistics for one subject measured in one condition. */
    static final class Cell {
        int size;
        double mean, scatter;
        void add(double value) {
            double delta=value-mean;
            mean+=delta/++size;
            scatter+=delta*(value-mean);
        }
    }

    record Fit(String model, int df, double[] beta, double[][] covariance,
               double subject, double interaction, double residual, String status) {
        boolean failed() { return !model.equals("fixed") && !model.equals("none") && beta==null; }

        double effect(double[] contrast) {
            double result=0;
            for (int i=0;i<beta.length;i++) result+=contrast[i]*(beta[i]-beta[0]);
            return result;
        }

        double se(double[] contrast) {
            double value=0;
            for (int i=0;i<beta.length;i++) for (int j=0;j<beta.length;j++)
                value+=contrast[i]*covariance[i][j]*contrast[j];
            return Math.sqrt(value);
        }

        String row(String id,int n,int subjects,int groups,int cells) {
            return String.join("\t",id,model,""+n,""+subjects,""+groups,""+cells,
                    df<0 ? "NA" : ""+df, show(subject),show(interaction),show(residual),status);
        }
        private static String show(double x) { return Double.isFinite(x) ? ""+x : "NA"; }
    }

    private record Entry(int group, Cell cell) {}
    static final class Design {
        private final List<List<Entry>> subjects=new ArrayList<>();
        private final int p;
        private int n, cells;
        private boolean single=true, allTechnical=true, anyTechnical;
        private double scatter;
        private final double[] location;

        Design(List<Map<String,Cell>> groups) {
            p=groups.size();
            location=new double[p];
            Map<String,List<Entry>> bySubject=new LinkedHashMap<>();
            for (int i=0;i<p;i++) {
                var group=groups.get(i);
                single &= group.size()==1;
                int total=0;
                for (var pair : group.entrySet()) {
                    Cell cell=pair.getValue();
                    bySubject.computeIfAbsent(pair.getKey(),k -> new ArrayList<>()).add(new Entry(i,cell));
                    cells++;
                    n+=cell.size;
                    total+=cell.size;
                    scatter+=cell.scatter;
                    location[i]+=(cell.mean-location[i])*cell.size/total;
                    allTechnical &= cell.size>1;
                    anyTechnical |= cell.size>1;
                }
            }
            subjects.addAll(bySubject.values());
        }

        String row(String id,Fit fit) { return fit.row(id,n,subjects.size(),p,cells); }
        boolean partialReplication() { return anyTechnical && !allTechnical; }
        boolean singlePerGroup() { return single && p>1; }

        Fit fit(boolean repeated, double fixedRSS) {
            if (p<2) return new Fit("none",-1,null,null,NA,NA,NA,p==0 ? "noMeasurements" : "oneGroup");
            if (single || (!repeated && !allTechnical)) {
                int df=n-p;
                return new Fit("fixed",df,null,null,NA,NA,df>0 ? fixedRSS/df : NA,
                        df<=0 ? "noTestDF" : fixedRSS==0 ? "zeroResidual" : "ok");
            }
            boolean both=repeated && allTechnical;
            String model=both ? "subject+condition:subject" : "subject";
            if (subjects.size()>=n || n<=p)
                return new Fit(model,-1,null,null,NA,NA,NA,"unidentifiable");
            int df=both ? n-cells : additiveDF();
            // A saturated additive fit leaves no test degrees of freedom.
            // With no within-cell replicates the two scales cannot be split.
            if (df==0) return new Fit(model,0,null,null,NA,NA,NA,"noTestDF");
            try {
                // Optimize the profiled restricted likelihood in log(1+ratio)
                // space. Both variance-component boundaries are candidates.
                boolean aliased=both && cells==subjects.size();
                Profile best=both && !aliased ? minimize(z->subjectProfile(Math.expm1(z))) : subjectProfile(0);
                if (best==null || Math.max(best.a,best.b)>=Math.expm1(LIMIT-1e-5))
                    return new Fit(model,-1,null,null,NA,NA,NA,"unstableREML");
                double residual=best.rss/(n-p);
                double[][] covariance=best.solver.getInverse().scalarMultiply(residual).getData();
                double[] beta=best.beta;
                for (int i=0;i<p;i++) {
                    beta[i]+=location[i];
                    if (!Double.isFinite(beta[i]) || !(covariance[i][i]>0 && Double.isFinite(covariance[i][i])))
                        return new Fit(model,-1,null,null,NA,NA,NA,"unstableREML");
                }
                boolean boundary=best.a<1e-8 || (both && best.b<1e-8);
                boolean competing=!both && !boundary && zeroIsLocalMinimum();
                return new Fit(model,df,beta,covariance,aliased ? NA : best.a*residual,both && !aliased ? best.b*residual : NA,
                        residual,aliased ? "aliasedComponents" : boundary ? "boundary" : competing ? "competingZero" : "ok");
            } catch (MathIllegalStateException | NonPositiveDefiniteMatrixException ex) {
                return new Fit(model,-1,null,null,NA,NA,NA,"unstableREML");
            }
        }

        // At variance ratio zero the derivative of the restricted deviance
        // is trace(P ZZ') - (n-p) ||Z'Py||² / ||Py||². Here P centers each
        // condition and Z is the subject indicator matrix. A positive slope
        // at the lower bound means an optimizer can stop at zero even when
        // a better interior minimum exists. Flag these cases for review.
        private boolean zeroIsLocalMinimum() {
            int[] sizes=new int[p];
            for (var block:subjects) for (var e:block) sizes[e.group]+=e.cell.size;
            double trace=n, rss=scatter, sumSquares=0;
            for (var block:subjects) {
                double sum=0;
                for (var e:block) {
                    double count=e.cell.size, delta=e.cell.mean-location[e.group];
                    trace-=count*count/sizes[e.group];
                    sum+=count*delta;
                    rss+=count*delta*delta;
                }
                sumSquares+=sum*sum;
            }
            return trace-(n-p)*sumSquares/rss>1e-10*n;
        }

        // MSstats uses residual df from a separate fixed-effects model.
        // The rank of GROUP + SUBJECT is p + subjects - connected components.
        private int additiveDF() {
            int[] parent=new int[p];
            Arrays.setAll(parent,i->i);
            int components=p;
            for (var block:subjects) {
                int first=root(parent,block.get(0).group);
                for (var entry:block) {
                    int other=root(parent,entry.group);
                    if (other!=first) { parent[other]=first; components--; }
                }
            }
            return n-p-subjects.size()+components;
        }
        private static int root(int[] parent,int i) {
            while (parent[i]!=i) i=parent[i];
            return i;
        }

        private record Profile(double value, double a, double b, double rss, double[] beta,
                               DecompositionSolver solver) {}

        // Compare the exact zero component with an interior point. A coarse
        // scan brackets the search and detects optima at the upper limit.
        private static final double LIMIT=24;
        private static Profile minimize(DoubleFunction<Profile> evaluate) {
            var optimizer=new BrentOptimizer(1e-9,1e-10);
            Profile best=evaluate.apply(0);
            double center=0;
            double minimum=best==null ? Double.POSITIVE_INFINITY : best.value;
            for (double x=2;x<=LIMIT;x+=2) {
                var candidate=evaluate.apply(x);
                if (candidate!=null && candidate.value<minimum) {
                    center=x;
                    minimum=candidate.value;
                    best=candidate;
                }
            }
            if (best==null) return null;
            double lo=Math.max(0,center-2), hi=Math.min(LIMIT,center+2);
            var optimum=optimizer.optimize(new MaxEval(100),GoalType.MINIMIZE,
                    new SearchInterval(lo,hi),new UnivariateObjectiveFunction(x->{
                        Profile point=evaluate.apply(x);
                        return point==null ? Double.POSITIVE_INFINITY : point.value;
                    }));
            if (optimum.getValue()<minimum-1e-12)
                return evaluate.apply(optimum.getPoint());
            return best;
        }

        private Profile subjectProfile(double b) {
            return minimize(x->profile(Math.expm1(x),b));
        }

        // Let a and b be subject and condition:subject variance divided by
        // residual variance. Collapse technical repeats to means with weights
        // n/(1+n*b), then apply the rank-one subject correction. All matrix
        // decompositions have dimension equal to the observed group count.
        private Profile profile(double a,double b) {
            double[][] info=new double[p][p];
            double[] rhs=new double[p], w=new double[p], deviation=new double[p];
            double logDet=0;
            for (var block:subjects) {
                double total=0, sum=0;
                for (var e:block) {
                    double size=e.cell.size;
                    w[e.group]=size/(1+b*size);
                    deviation[e.group]=e.cell.mean-location[e.group];
                    total+=w[e.group];
                    sum+=w[e.group]*deviation[e.group];
                    logDet+=Math.log1p(size*b);
                }
                logDet+=Math.log1p(total*a);
                double denom=1+total*a;
                for (var e:block) {
                    int j=e.group;
                    rhs[j]+=w[j]*((deviation[j]-sum/total)+(sum/total)/denom);
                    info[j][j]+=w[j]*(1+(total-w[j])*a)/denom;
                    for (var f:block) if (f.group<j) info[j][f.group]-=w[j]*w[f.group]*a/denom;
                }
            }
            for (int j=0;j<p;j++) for (int k=0;k<j;k++) info[k][j]=info[j][k];
            var chol=new CholeskyDecomposition(new Array2DRowRealMatrix(info,false),1e-14,0);
            var lower=chol.getL();
            for (int j=0;j<p;j++) logDet+=2*Math.log(lower.getEntry(j,j));
            var solver=chol.getSolver();
            double[] beta=solver.solve(new ArrayRealVector(rhs,false)).toArray();
            // Retain the scatter within cells and within subjects. Centering
            // avoids subtracting nearly equal quadratic forms at large a.
            double rss=scatter;
            for (var block:subjects) {
                double total=0, mean=0;
                for (var e:block) {
                    double weight=e.cell.size/(1+b*e.cell.size);
                    double value=e.cell.mean-location[e.group]-beta[e.group];
                    double delta=value-mean;
                    total+=weight;
                    mean+=delta*weight/total;
                    rss+=weight*delta*(value-mean);
                }
                rss+=total*mean*mean/(1+a*total);
            }
            int df=n-p;
            double criterion=logDet+df*Math.log(rss/df);
            return Double.isFinite(criterion) ? new Profile(criterion,a,b,rss,beta,solver) : null;
        }
    }
}
