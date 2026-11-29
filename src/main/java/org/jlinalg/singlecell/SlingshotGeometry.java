/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Geometry follows TrajectoryUtils1.10.1 (Aaron Lun, GPL-3) and assignment
 * semantics follow Slingshot2.10.0 (Kelly Street et al., Artistic-2.0).
 * Curve fitting and graph construction remain the unchanged upstream methods. */
package org.jlinalg.singlecell;

import java.util.*;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/** Complete, finite-input trajectory geometry and explicitly masked assignments.
 * Arrays use cell-major order. No cells, identifiers or nonfinite inputs are
 * repaired. A structural missing pseudotime has a separate mask and no numeric
 * replacement. This class does not infer lineages, fit principal curves or
 * implement downstream tradeSeq testing. */
public final class SlingshotGeometry {
    private SlingshotGeometry(){ }
    public enum Distance { SIMPLE, SCALED_DIAG, SCALED_FULL }
    public record Limits(int maximumCells,int maximumClusters,int maximumDimensions,
                         long maximumNumericBytes,long maximumProducts) {
        public Limits {if(maximumCells<1||maximumClusters<1||maximumDimensions<1||maximumNumericBytes<8||maximumProducts<1)throw new IllegalArgumentException("Invalid whole trajectory capacities");}
        public static Limits defaults(){return new Limits(1_000_000,10_000,256,1_000_000_000L,2_000_000_000L);}
    }
    public static final class Membership {
        private final int cells; private final List<String> clusters; private final double[] weights;
        /** Effective original cluster-label matrix, including zero-row unassigned cells.
         * Caller must retain the original raw labels/matrix separately. */
        public Membership(int cells,List<String> clusters,double[] weights,Limits limits){
            this.cells=cells;this.clusters=identifiers(clusters);shape(cells,clusters.size(),limits);finite(weights,Math.multiplyExact(cells,clusters.size()),"cluster weights");
            this.weights=weights.clone();for(double w:this.weights)if(w<0)throw new IllegalArgumentException("Negative cluster weight");
            for(int j=0;j<clusters.size();j++){double total=0;for(int i=0;i<cells;i++)total+=weights[i*clusters.size()+j];if(!(total>0)||!Double.isFinite(total))throw new IllegalArgumentException("Empty/nonfinite original cluster column; do not silently drop it");}
        }
        public int cells(){return cells;} public List<String> clusters(){return clusters;}
        public double[] weights(){return weights.clone();}
    }
    public static final class Geometry {
        private final int dimensions;private final int[] assigned;private final double[] mstCenters,curveCenters,covariances,rawDistances,distances;private final double floor;
        private Geometry(int p,int[] a,double[] m,double[] c,double[] v,double[] r,double[] d,double f){dimensions=p;assigned=a;mstCenters=m;curveCenters=c;covariances=v;rawDistances=r;distances=d;floor=f;}
        public int dimensions(){return dimensions;}public int[] assignedCells(){return assigned.clone();}
        public double[] mstCenters(){return mstCenters.clone();}public double[] curveCenters(){return curveCenters.clone();}
        public double[] covariances(){return covariances.clone();}public double[] rawDistances(){return rawDistances.clone();}
        public double[] distances(){return distances.clone();}public double positiveDistanceFloor(){return floor;}
    }
    /** Full hard-label matrix; character conversion preserves first occurrence.
     * The original unclustered label -1 has zero membership and remains a cell. */
    public static Membership hardLabels(List<String> labels,Limits limits){
        Objects.requireNonNull(labels);var names=new LinkedHashSet<String>();for(String s:labels){if(s==null||s.isEmpty())throw new IllegalArgumentException("Missing cluster label");if(!s.equals("-1"))names.add(s);}
        var columns=List.copyOf(names);shape(labels.size(),columns.size(),limits);var map=new HashMap<String,Integer>();for(int j=0;j<columns.size();j++)map.put(columns.get(j),j);
        double[] w=new double[Math.multiplyExact(labels.size(),columns.size())];for(int i=0;i<labels.size();i++){Integer j=map.get(labels.get(i));if(j!=null)w[i*columns.size()+j]=1;}
        return new Membership(labels.size(),columns,w,limits);
    }
    /** Reproduce getLineages' global trigger: if any row exceeds one, divide
     * every row by its own sum. Zero rows in this case cause a numerical failure;
     * they are not changed into a valid assignment. */
    public static double[] originalGlobalRowNormalization(double[] input,int cells,int columns,Limits limits){
        shape(cells,columns,limits);finite(input,Math.multiplyExact(cells,columns),"raw cluster matrix");double[] sums=new double[cells];boolean normalize=false;
        for(int i=0;i<cells;i++)for(int j=0;j<columns;j++){double w=input[i*columns+j];if(w<0)throw new IllegalArgumentException("Negative raw cluster weight");sums[i]+=w;}
        for(double s:sums){if(!Double.isFinite(s))throw new ArithmeticException("Nonfinite original cluster row sum");normalize|=s>1;}
        double[] result=input.clone();if(normalize)for(int i=0;i<cells;i++)for(int j=0;j<columns;j++)result[i*columns+j]=checked(input[i*columns+j]/sums[i]);return result;
    }
    /** Exact whole finite-input geometry for explicit simple/full/diagonal
     * distance modes. Automatic Slingshot table(clusters) mode selection remains
     * an original-runtime operation, with the selected mode saved explicitly.
     * MST centers normalize each assigned cell's cluster row (rowmean); curve
     * initialization uses the raw column weights (colWeightedMeans). */
    public static Geometry geometry(double[] embedding,int dimensions,Membership membership,Distance mode,Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(membership);Objects.requireNonNull(mode);Objects.requireNonNull(cancelled);int n=membership.cells,k=membership.clusters.size(),p=dimensions;shape(n,k,limits);
        if(p<1||p>limits.maximumDimensions)throw new IllegalArgumentException("Whole trajectory dimension capacity");finite(embedding,Math.multiplyExact(n,p),"embedding");
        long nk=Math.multiplyExact((long)n,k),kp=Math.multiplyExact((long)k,p),kpp=Math.multiplyExact(kp,p),kk=Math.multiplyExact((long)k,k);
        capacity(limits,Math.addExact(Math.multiplyExact((long)n,p),Math.addExact(Math.multiplyExact(3,nk),Math.addExact(Math.multiplyExact(2,kp),Math.addExact(kpp,Math.multiplyExact(2,kk))))));
        products(limits,Math.addExact(Math.multiplyExact(nk,Math.multiplyExact((long)p,p)),Math.multiplyExact(kk,Math.multiplyExact(Math.multiplyExact((long)p,p),p))));
        double[] sums=new double[n],normalized=new double[Math.toIntExact(nk)];int count=0;
        for(int i=0;i<n;i++){cancel(cancelled);for(int j=0;j<k;j++)sums[i]+=membership.weights[i*k+j];if(!Double.isFinite(sums[i]))throw new ArithmeticException("Nonfinite effective cluster row sum");if(sums[i]>0){count++;for(int j=0;j<k;j++)normalized[i*k+j]=membership.weights[i*k+j]/sums[i];}}
        int[] assigned=new int[count];for(int i=0,a=0;i<n;i++)if(sums[i]>0)assigned[a++]=i;
        double[] centers=centers(embedding,p,n,k,normalized,cancelled),curve=centers(embedding,p,n,k,membership.weights,cancelled);
        if(k==1){ // Original getLineages bypasses createClusterMST for one cluster.
            for(int d=0;d<p;d++){double total=0;for(int i=0;i<n;i++)total+=embedding[i*p+d];centers[d]=checked(total/n);}
            return new Geometry(p,assigned,centers,curve,new double[0],new double[]{0},new double[]{0},0);
        }
        double[] covariance=new double[Math.toIntExact(kpp)];
        if(mode!=Distance.SIMPLE)for(int j=0;j<k;j++){
            double mass=0;for(int i:assigned)mass+=normalized[i*k+j];if(!(mass>1))throw new ArithmeticException("Original effective covariance denominator is not positive");
            for(int a=0;a<p;a++)for(int b=0;b<p;b++){
                double total=0;for(int i:assigned){cancel(cancelled);double sw=Math.sqrt(normalized[i*k+j]);total+=((embedding[i*p+a]-centers[j*p+a])*sw)*((embedding[i*p+b]-centers[j*p+b])*sw);}
                covariance[(j*p+a)*p+b]=checked(total/(mass-1));
            }
        }
        double[] raw=new double[Math.toIntExact(kk)];double min=Double.POSITIVE_INFINITY;
        for(int a=0;a<k;a++)for(int b=0;b<a;b++){
            cancel(cancelled);double q=0;
            if(mode==Distance.SIMPLE){for(int d=0;d<p;d++){double diff=centers[a*p+d]-centers[b*p+d];q+=diff*diff;}}
            else if(mode==Distance.SCALED_DIAG){for(int d=0;d<p;d++){double var=covariance[(a*p+d)*p+d]+covariance[(b*p+d)*p+d];if(!(var>0))throw new ArithmeticException("Singular original diagonal covariance");double diff=centers[a*p+d]-centers[b*p+d];q+=diff*diff/var;}}
            else{
                double[][] matrix=new double[p][p];for(int d=0;d<p;d++)for(int e=0;e<p;e++)matrix[d][e]=covariance[(a*p+d)*p+e]+covariance[(b*p+d)*p+e];
                double[][] inverse=inverse(matrix,cancelled);for(int d=0;d<p;d++)for(int e=0;e<p;e++)q+=(centers[a*p+d]-centers[b*p+d])*inverse[d][e]*(centers[a*p+e]-centers[b*p+e]);
            }
            double d=checked(Math.sqrt(q));raw[a*k+b]=raw[b*k+a]=d;if(d>0)min=Math.min(min,d);
        }
        if(!Double.isFinite(min))throw new ArithmeticException("Original distance floor has no positive distance; preserve the original warning/result and withhold admission");
        double floor=checked(min/1e6);if(!(floor>0))throw new ArithmeticException("Original positive-distance floor underflow");double[] distances=raw.clone();for(int a=0;a<k;a++)for(int b=0;b<k;b++)if(a!=b)distances[a*k+b]=Math.max(distances[a*k+b],floor);
        return new Geometry(p,assigned,centers,curve,covariance,raw,distances,floor);
    }
    /** Original starting lineage weights are sums, not row-normalized probabilities. */
    public static double[] lineageWeights(Membership membership,List<List<String>> lineages,Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(lineages);int n=membership.cells,k=membership.clusters.size(),l=lineages.size();shape(n,l,limits);products(limits,Math.multiplyExact(Math.multiplyExact((long)n,k),l));double[] output=new double[Math.multiplyExact(n,l)];
        for(int j=0;j<l;j++){List<String> path=identifiers(lineages.get(j));for(String s:path)if(!membership.clusters.contains(s))throw new IllegalArgumentException("Unknown cluster in original lineage");for(int i=0;i<n;i++){cancel(cancelled);double sum=0;for(int c=0;c<k;c++)if(path.contains(membership.clusters.get(c)))sum+=membership.weights[i*k+c];output[i*l+j]=checked(sum);}}
        return output;
    }
    public record Assignment(double[] rawPseudotimes,BitSet missing){
        public Assignment {rawPseudotimes=rawPseudotimes.clone();missing=(BitSet)missing.clone();}
        @Override public double[] rawPseudotimes(){return rawPseudotimes.clone();}@Override public BitSet missing(){return(BitSet)missing.clone();}
    }
    /** Original default pseudotime is NA exactly where the final curve weight is
     * zero. The unmasked lambda getter is kept separately, without NA imputation. */
    public static Assignment assignments(double[] raw,double[] weights,int cells,int lineages,Limits limits){
        shape(cells,lineages,limits);int count=Math.multiplyExact(cells,lineages);finite(raw,count,"unmasked curve pseudotimes");finite(weights,count,"curve weights");var missing=new BitSet(count);
        for(int i=0;i<count;i++){if(weights[i]<0||weights[i]>1)throw new IllegalArgumentException("Curve weight outside original [0,1] range");if(weights[i]==0)missing.set(i);}return new Assignment(raw,missing);
    }
    public static double objective(double[] distances,double[] weights){
        finite(distances,weights.length,"whole projection distances");finite(weights,distances.length,"whole objective weights");double total=0;for(int i=0;i<distances.length;i++){if(distances[i]<0||weights[i]<0)throw new IllegalArgumentException("Negative projection distance or objective weight");if(weights[i]>0)total+=distances[i];}return checked(total);
    }
    /** Original sum(W/rowSums(W)) must remain finite. A zero total lineage
     * weight propagates NaN into every global rank in the original algorithm;
     * its later mask assignments do not make that ranking reportable. */
    public static double rankNormalizer(double[] weights,int cells,int lineages,Limits limits){
        shape(cells,lineages,limits);products(limits,Math.multiplyExact(3L,Math.multiplyExact((long)cells,lineages)));finite(weights,Math.multiplyExact(cells,lineages),"global-rank lineage weights");double[] sums=new double[cells];
        for(int i=0;i<cells;i++){for(int j=0;j<lineages;j++){double w=weights[i*lineages+j];if(w<0)throw new IllegalArgumentException("Negative original global-rank weight");sums[i]+=w;}if(!(sums[i]>0)||!Double.isFinite(sums[i]))throw new ArithmeticException("Original global weight-rank normalizer is undefined for a zero/nonfinite lineage-mass row; retain the whole input and withhold the curve result");}
        double total=0;for(int j=0;j<lineages;j++)for(int i=0;i<cells;i++)total+=weights[i*lineages+j]/sums[i];if(!(total>0))throw new ArithmeticException("Nonpositive original global weight-rank normalizer");return checked(total);
    }
    public static boolean originalStopRule(double oldObjective,double newObjective,double threshold){
        if(!Double.isFinite(oldObjective)||!Double.isFinite(newObjective)||!Double.isFinite(threshold)||oldObjective<0||newObjective<0||threshold<=0)throw new IllegalArgumentException("Finite nonnegative objective and positive threshold required");return Math.abs(oldObjective-newObjective)<=checked(threshold*oldObjective);
    }
    private static double[] centers(double[] x,int p,int n,int k,double[] weights,BooleanSupplier cancelled){
        double[] result=new double[Math.multiplyExact(k,p)];for(int j=0;j<k;j++){double mass=0;for(int i=0;i<n;i++)mass+=weights[i*k+j];if(!(mass>0)||!Double.isFinite(mass))throw new ArithmeticException("Empty/nonfinite original cluster center");for(int d=0;d<p;d++){double total=0;for(int i=0;i<n;i++){cancel(cancelled);total+=x[i*p+d]*weights[i*k+j];}result[j*p+d]=checked(total/mass);}}return result;
    }
    /** Bounded finite profile: reject reciprocal 1-norm condition <1e-10.
     * No ridge, pseudo-inverse or singularity repair is applied. */
    private static double[][] inverse(double[][] original,BooleanSupplier cancelled){
        int n=original.length;double[][] a=new double[n][2*n];double norm=0;for(int j=0;j<n;j++){double sum=0;for(int i=0;i<n;i++){a[i][j]=original[i][j];sum+=Math.abs(original[i][j]);}norm=Math.max(norm,sum);a[j][n+j]=1;}
        for(int j=0;j<n;j++){cancel(cancelled);int pivot=j;for(int i=j+1;i<n;i++)if(Math.abs(a[i][j])>Math.abs(a[pivot][j]))pivot=i;if(a[pivot][j]==0||!Double.isFinite(a[pivot][j]))throw new ArithmeticException("Singular original full covariance");double[] swap=a[j];a[j]=a[pivot];a[pivot]=swap;double scale=a[j][j];for(int e=0;e<2*n;e++)a[j][e]/=scale;for(int i=0;i<n;i++)if(i!=j){double v=a[i][j];for(int e=0;e<2*n;e++)a[i][e]-=v*a[j][e];}}
        double[][] result=new double[n][n];double invnorm=0;for(int j=0;j<n;j++){double sum=0;for(int i=0;i<n;i++){result[i][j]=checked(a[i][n+j]);sum+=Math.abs(result[i][j]);}invnorm=Math.max(invnorm,sum);}if(!(1/(norm*invnorm)>=1e-10))throw new ArithmeticException("Full covariance outside declared Java condition profile; no regularization");return result;
    }
    private static List<String> identifiers(List<String> names){Objects.requireNonNull(names);var seen=new HashSet<String>();for(String s:names)if(s==null||s.isEmpty()||!seen.add(s))throw new IllegalArgumentException("Missing/duplicate original identifier");if(names.isEmpty())throw new IllegalArgumentException("Empty original identifiers");return List.copyOf(names);}
    private static void shape(int n,int k,Limits l){Objects.requireNonNull(l);if(n<1||k<1||n>l.maximumCells||k>l.maximumClusters)throw new IllegalArgumentException("Whole trajectory population capacity");capacity(l,Math.multiplyExact((long)n,k));}
    private static void capacity(Limits l,long elements){if(Math.multiplyExact(elements,8)>l.maximumNumericBytes||elements>Integer.MAX_VALUE)throw new IllegalArgumentException("Whole trajectory numeric capacity; no prefix is returned");}
    private static void products(Limits l,long products){if(products>l.maximumProducts)throw new IllegalArgumentException("Whole trajectory computation capacity; no subset is selected");}
    private static void finite(double[] values,int expected,String name){Objects.requireNonNull(values);if(values.length!=expected)throw new IllegalArgumentException("Whole "+name+" shape differs");for(double x:values)if(!Double.isFinite(x))throw new IllegalArgumentException("Nonfinite "+name+"; no repair");}
    private static double checked(double x){if(!Double.isFinite(x))throw new ArithmeticException("Nonfinite original trajectory arithmetic; no repaired result");return x;}
    private static void cancel(BooleanSupplier cancelled){if(cancelled.getAsBoolean()||Thread.currentThread().isInterrupted())throw new CancellationException("Whole trajectory operation cancelled");}
}
