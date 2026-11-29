/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Source behavior: original miloR1.8.1/2.0.0, GPL-3, Morgan and Dann. */
package org.jlinalg.singlecell;

import java.util.*;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Native complete binary-neighbourhood operations following the original Milo
 * finite-input profiles. No graph sampling, NB/QL fitting, cross-species matching
 * or arbitrary SCE/RDS interpretation is inferred. Cell/sample/category order is
 * explicit; no identifiers, populations, labels or nonfinite values are repaired.
 */
public final class MiloNeighborhoods {
    private MiloNeighborhoods(){ }
    public enum Edition { MILOR_1_8_1, MILOR_2_0_0 }
    public enum Weighting { K_DISTANCE, NEIGHBOUR_DISTANCE, MAX, GRAPH_OVERLAP }
    public record Limits(int maximumCells,int maximumNeighborhoods,int maximumFeatures,
                         long maximumMemberships,long maximumNumericBytes,long maximumProducts) {
        public Limits {if(maximumCells<1||maximumNeighborhoods<1||maximumFeatures<1||maximumMemberships<1||maximumNumericBytes<8||maximumProducts<1)throw new IllegalArgumentException("Invalid complete Milo capacities");}
        public static Limits defaults(){return new Limits(1_000_000,1_000_000,1_000_000,100_000_000,2_147_483_648L,2_000_000_000L);}
    }
    public record Warning(String code,long affected,String message,String requiredAction){ }

    /** Binary column membership. Summation follows fixed source cell-row order. */
    public static final class Neighborhoods {
        private final List<String> cells,names;
        private final int[][] members;
        private final long total;
        public Neighborhoods(List<String> cells,List<String> names,int[][] members,Limits limits) {
            Objects.requireNonNull(limits);this.cells=ids(cells,"cells",limits.maximumCells,true);this.names=ids(names,"neighbourhoods",limits.maximumNeighborhoods,true);Objects.requireNonNull(members);
            if(members.length!=this.names.size())throw new IllegalArgumentException("Whole Milo membership column population differs");
            long n=0;for(int[] column:members){Objects.requireNonNull(column);n=Math.addExact(n,column.length);}if(n>limits.maximumMemberships)throw new IllegalArgumentException("Whole Milo membership capacity exceeded");bytes(limits,n);this.total=n;this.members=new int[members.length][];
            for(int j=0;j<members.length;j++){
                int[] column=members[j].clone();Arrays.sort(column);
                for(int i=0;i<column.length;i++)if(column[i]<0||column[i]>=this.cells.size()||i>0&&column[i]==column[i-1])throw new IllegalArgumentException("Membership must be binary and within the entire fixed cell population; duplicates are not collapsed");this.members[j]=column;
            }
        }
        public List<String> cells(){return cells;}
        public List<String> names(){return names;}
        public int[] members(int n){return members[Objects.checkIndex(n,members.length)].clone();}
        public long membershipCount(){return total;}
    }

    /** Original character labels use first appearance; factors retain all declared levels. */
    public static final class Labels {
        private final List<String> values,levels;
        public Labels(List<String> values,List<String> factorLevels,Limits limits){
            Objects.requireNonNull(limits);this.values=ids(values,"metadata rows",limits.maximumCells,false);
            this.levels=factorLevels==null?List.copyOf(new LinkedHashSet<>(this.values)):ids(factorLevels,"factor levels",limits.maximumFeatures,true);
            if(this.levels.size()>limits.maximumFeatures||!new HashSet<>(this.levels).containsAll(this.values))throw new IllegalArgumentException("Original factor levels must cover every supplied value; no NA conversion or level dropping");
        }
        public List<String> values(){return values;}
        public List<String> levels(){return levels;}
    }
    public static final class Counts {
        private final List<String> neighborhoods,indexCells,samples;private final long[][] values;
        private Counts(List<String> n,List<String>s,long[][]v){indexCells=n;var rows=new ArrayList<String>();for(int i=0;i<n.size();i++)rows.add(Integer.toString(i+1));neighborhoods=List.copyOf(rows);samples=s;values=v;}
        public List<String> neighborhoods(){return neighborhoods;}
        public List<String> indexCells(){return indexCells;}
        public List<String> samples(){return samples;}
        public long value(int n,int s){return values[Objects.checkIndex(n,values.length)][Objects.checkIndex(s,samples.size())];}
    }
    public static final class Annotation {
        private final List<String> labels;private final double[] fractions;
        private Annotation(List<String>l,double[]f){labels=List.copyOf(l);fractions=f;}
        public List<String> labels(){return labels;}
        public double fraction(int n){return fractions[Objects.checkIndex(n,fractions.length)];}
        public double[] fractions(){return fractions.clone();}
    }
    public static final class Expression {
        private final List<String> genes,neighborhoods;private final double[] means;
        private Expression(List<String>g,List<String>n,double[]m){genes=g;neighborhoods=n;means=m;}
        public List<String> genes(){return genes;}
        public List<String> neighborhoods(){return neighborhoods;}
        public double mean(int gene,int n){Objects.checkIndex(gene,genes.size());Objects.checkIndex(n,neighborhoods.size());return means[gene*neighborhoods.size()+n];}
        public double[] means(){return means.clone();}
    }
    public static final class SpatialFdr {
        private final double[] connectivity,weights,adjusted;private final List<Warning>warnings;
        private SpatialFdr(double[]c,double[]w,double[]a,List<Warning>notes){connectivity=c;weights=w;adjusted=a;warnings=List.copyOf(notes);}
        public double[] connectivity(){return connectivity.clone();}
        public double[] weights(){return weights.clone();}
        public double[] adjusted(){return adjusted.clone();}
        public List<Warning>warnings(){return warnings;}
    }

    /** Original makeNhoods closes each selected index over one undirected hop. */
    public static Neighborhoods fromUndirectedGraph(List<String> cells,int[][] adjacency,int[] centers,
                                                     Limits limits,BooleanSupplier cancelled){
        var names=ids(cells,"graph cells",limits.maximumCells,true);Objects.requireNonNull(adjacency);Objects.requireNonNull(centers);Objects.requireNonNull(cancelled);
        if(adjacency.length!=names.size()||centers.length<1||centers.length>limits.maximumNeighborhoods)throw new IllegalArgumentException("Whole Milo graph/index population differs");
        long edges=0;for(int[] row:adjacency)edges=Math.addExact(edges,Objects.requireNonNull(row).length);products(limits,edges);bytes(limits,edges);int[][] graph=new int[adjacency.length][];
        for(int i=0;i<graph.length;i++){
            check(cancelled);graph[i]=adjacency[i].clone();Arrays.sort(graph[i]);
            for(int j=0;j<graph[i].length;j++)if(graph[i][j]<0||graph[i][j]>=graph.length||graph[i][j]==i||j>0&&graph[i][j]==graph[i][j-1])throw new IllegalArgumentException("Qualified source graph requires unique, non-self, in-range undirected adjacency");
        }
        products(limits,edges);bytes(limits,edges);for(int i=0;i<graph.length;i++)for(int j:graph[i]){check(cancelled);if(Arrays.binarySearch(graph[j],i)<0)throw new IllegalArgumentException("Graph is not undirected; no edge or direction repair");}
        var seen=new HashSet<Integer>();var ids=new ArrayList<String>();int[][] members=new int[centers.length][];
        for(int i=0;i<centers.length;i++){
            check(cancelled);int center=centers[i];Objects.checkIndex(center,graph.length);if(!seen.add(center))throw new IllegalArgumentException("Source selected centres must already have original unique() applied; native code never drops an index");
            ids.add(Integer.toString(center+1));int[] column=Arrays.copyOf(graph[center],graph[center].length+1);column[column.length-1]=center;members[i]=column;
        }
        return new Neighborhoods(names,ids,members,limits);
    }
    /** Like countCells, metadata rows are positional; unused factor levels remain zero columns. */
    public static Counts countCells(Neighborhoods n,Labels samples,Limits limits,BooleanSupplier cancelled){
        population(n,samples);within(n,limits);Objects.requireNonNull(cancelled);products(limits,n.total);bytes(limits,product(n.names.size(),samples.levels.size()));
        var level=index(samples.levels);long[][] values=new long[n.names.size()][samples.levels.size()];long work=0;
        for(int j=0;j<n.members.length;j++)for(int cell:n.members[j]){if((++work&4095)==0)check(cancelled);values[j][level.get(samples.values.get(cell))]++;}check(cancelled);return new Counts(n.names,samples.levels,values);
    }
    /** First maximum in original factor/character level order; no purity threshold. */
    public static Annotation annotate(Neighborhoods n,Labels cellTypes,Limits limits,BooleanSupplier cancelled){
        population(n,cellTypes);within(n,limits);Objects.requireNonNull(cancelled);products(limits,Math.addExact(n.total,product(n.names.size(),cellTypes.levels.size())));bytes(limits,cellTypes.levels.size(),n.names.size());
        var level=index(cellTypes.levels);var output=new ArrayList<String>();double[] fractions=new double[n.names.size()];long work=0;
        for(int j=0;j<n.members.length;j++){
            check(cancelled);if(n.members[j].length==0)throw new ArithmeticException("Original empty-neighbourhood annotation fraction is NaN; no complete finite annotation and no invented label");long[] counts=new long[cellTypes.levels.size()];
            for(int cell:n.members[j]){if((++work&4095)==0)check(cancelled);counts[level.get(cellTypes.values.get(cell))]++;}int best=0;for(int i=1;i<counts.length;i++)if(counts[i]>counts[best])best=i;
            output.add(cellTypes.levels.get(best));fractions[j]=(double)counts[best]/n.members[j].length;
        }
        check(cancelled);return new Annotation(output,fractions);
    }
    /** Complete gene-major input and output, matching .calc_expression on binary memberships. */
    public static Expression meanExpression(Neighborhoods n,List<String> genes,double[] geneMajor,
                                            Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(n);within(n,limits);var g=ids(genes,"expression genes",limits.maximumFeatures,true);Objects.requireNonNull(geneMajor);Objects.requireNonNull(cancelled);
        long input=product(g.size(),n.cells.size()),output=product(g.size(),n.names.size());if(input!=geneMajor.length||output>Integer.MAX_VALUE-8)throw new IllegalArgumentException("Whole Milo expression shape/capacity differs");bytes(limits,input,output);products(limits,product(g.size(),n.total));finite(geneMajor,"expression");
        double[] means=new double[(int)output];long work=0;
        for(int gene=0;gene<g.size();gene++)for(int j=0;j<n.members.length;j++){
            if(n.members[j].length==0)throw new ArithmeticException("Original empty-neighbourhood mean is nonfinite; no replacement or prefix result");double sum=0;
            for(int cell:n.members[j]){sum+=geneMajor[gene*n.cells.size()+cell];if((++work&4095)==0)check(cancelled);}double value=sum/n.members[j].length;if(!Double.isFinite(value))throw new ArithmeticException("Nonfinite original neighbourhood expression arithmetic; no repair");means[gene*n.names.size()+j]=value;
        }
        check(cancelled);return new Expression(g,n.names,means);
    }
    /** Sum of all off-diagonal pairwise binary overlaps, without a quadratic matrix. */
    public static double[] graphOverlapConnectivity(Neighborhoods n,Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(n);within(n,limits);Objects.requireNonNull(cancelled);products(limits,product(2,n.total));bytes(limits,n.cells.size(),n.names.size());long[] degrees=new long[n.cells.size()];
        for(int[] column:n.members)for(int cell:column)degrees[cell]++;double[] result=new double[n.names.size()];long work=0;
        for(int j=0;j<n.members.length;j++){long sum=0;for(int cell:n.members[j]){sum=Math.addExact(sum,degrees[cell]-1);if((++work&4095)==0)check(cancelled);}if(sum>9_007_199_254_740_992L)throw new ArithmeticException("Milo overlap exceeds exact source count precision");result[j]=sum;}check(cancelled);return result;
    }
    /**
     * Original calcNhoodDistance-list profile. K_DISTANCE discards all zero
     * distances before selecting k (including genuinely coincident cells).
     * MAX uses the maximum of the entire local matrix, not just the index row.
     * NEIGHBOUR_DISTANCE uses stats::dist's off-diagonal lower triangle.
     */
    public static double[] distanceConnectivity(Neighborhoods n,double[] cellMajor,int dimensions,int[] centers,
                                                Weighting mode,int k,Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(n);within(n,limits);Objects.requireNonNull(mode);Objects.requireNonNull(cellMajor);Objects.requireNonNull(centers);Objects.requireNonNull(cancelled);
        if(mode==Weighting.GRAPH_OVERLAP)return graphOverlapConnectivity(n,limits,cancelled);
        if(dimensions<1||dimensions>limits.maximumFeatures||product(n.cells.size(),dimensions)!=cellMajor.length||centers.length!=n.names.size()||k<1)throw new IllegalArgumentException("Whole source reduced-dimension/index shape differs");finite(cellMajor,"reduced dimensions");
        long cost=0;for(int[] members:n.members)cost=Math.addExact(cost,mode==Weighting.K_DISTANCE?members.length:product(members.length,members.length));products(limits,product(cost,dimensions));bytes(limits,cellMajor.length,n.names.size(),n.cells.size());
        double[] values=new double[n.names.size()];long[] work={0};
        for(int j=0;j<n.members.length;j++){
            check(cancelled);int[] members=n.members[j];int center=centers[j];Objects.checkIndex(center,n.cells.size());if(Arrays.binarySearch(members,center)<0)throw new IllegalArgumentException("Original index cell missing from its own neighbourhood; no centre substitution");
            if(mode==Weighting.K_DISTANCE){
                double[] distances=new double[members.length];int positive=0;for(int cell:members){double d=distance(cellMajor,dimensions,center,cell,work,cancelled);if(d>0)distances[positive++]=d;}
                if(positive<k)throw new ArithmeticException("Original k-distance is NA after excluding zero distances; no kth-neighbour or duplicate-coordinate repair");Arrays.sort(distances,0,positive);values[j]=distances[k-1];
            }else{
                double sum=0,max=0;long pairs=0;for(int a=0;a<members.length;a++)for(int b=0;b<a;b++){double d=distance(cellMajor,dimensions,members[a],members[b],work,cancelled);sum+=d;max=Math.max(max,d);pairs++;}
                if(mode==Weighting.MAX)values[j]=max;else{if(pairs==0)throw new ArithmeticException("Original singleton neighbour-distance is NaN; no zero replacement");values[j]=sum/pairs;}
                if(!Double.isFinite(values[j]))throw new ArithmeticException("Nonfinite source neighbourhood distance; no complete weighting");
            }
        }
        check(cancelled);return values;
    }
    /**
     * Exact source formula: order raw p, then W*p/cumsum(w), reverse cumulative
     * minimum and pmin(.,1). This is not a generic p/weight ranking procedure.
     * The original explicit infinite reciprocal ->1 rule is preserved and warned.
     * NA/NaN p-values or connectivity do not produce a complete finite result;
     * source1.8.1's missing-p path errors, while source2.0.0 can return missing
     * values with branch-specific weight alignment. Those raw outputs belong to
     * the original workflow and are never repaired by this finite-result API.
     */
    public static SpatialFdr spatialFdr(Edition edition,double[] pvalues,double[] connectivity,
                                        Limits limits,BooleanSupplier cancelled){
        Objects.requireNonNull(edition);Objects.requireNonNull(pvalues);Objects.requireNonNull(connectivity);Objects.requireNonNull(cancelled);
        if(pvalues.length<1||pvalues.length!=connectivity.length||pvalues.length>limits.maximumNeighborhoods)throw new IllegalArgumentException("Complete original spatial-FDR populations differ");bytes(limits,product(5,pvalues.length));products(limits,product(pvalues.length,Math.max(1,64-Long.numberOfLeadingZeros(pvalues.length))));
        finite(pvalues,"p-values");finite(connectivity,"connectivity");double[] c=connectivity.clone(),w=new double[c.length],adjusted=new double[c.length];Integer[] order=new Integer[c.length];long replaced=0;Sum total=new Sum();
        for(int i=0;i<c.length;i++){
            if(pvalues[i]<0||pvalues[i]>1||c[i]<0)throw new IllegalArgumentException("Native source profile requires valid p-values and nonnegative original connectivity; no clamping");
            order[i]=i;w[i]=1.0/c[i];if(Double.isInfinite(w[i])){w[i]=1;replaced++;}total.add(w[i]);
        }
        // R order() preserves original position for equal finite raw p-values.
        Arrays.sort(order,(i,j)->pvalues[i]<pvalues[j]?-1:pvalues[i]>pvalues[j]?1:0);double sum=total.value();if(!Double.isFinite(sum))throw new ArithmeticException("Original total spatial-FDR weight is nonfinite; weights are not rescaled");
        Sum cumulative=new Sum();for(int i:order){check(cancelled);cumulative.add(w[i]);double value=sum*pvalues[i]/cumulative.value();if(!Double.isFinite(value))throw new ArithmeticException("Original spatial-FDR intermediate is nonfinite; no algebraic rescaling or prefix result");adjusted[i]=value;}
        double minimum=Double.POSITIVE_INFINITY;for(int j=order.length-1;j>=0;j--){int i=order[j];minimum=Math.min(minimum,adjusted[i]);adjusted[i]=Math.min(minimum,1.0);}
        var warnings=new ArrayList<Warning>();if(replaced>0)warnings.add(new Warning("SOURCE_INFINITE_RECIPROCAL_REPLACED_BY_ONE",replaced,"Original Milo explicitly assigns1 to infinite reciprocal connectivity weights.","Retain the source connectivity and this diagnostic; do not describe the assignment as a native missing-value repair."));check(cancelled);return new SpatialFdr(c,w,adjusted,warnings);
    }
    private static double distance(double[] x,int d,int a,int b,long[] work,BooleanSupplier cancelled){double sum=0;for(int j=0;j<d;j++){double delta=x[a*d+j]-x[b*d+j];sum+=delta*delta;if((++work[0]&4095)==0)check(cancelled);}double value=Math.sqrt(sum);if(!Double.isFinite(value))throw new ArithmeticException("Original Euclidean distance is nonfinite; no rescaling");return value;}
    private static void population(Neighborhoods n,Labels labels){Objects.requireNonNull(n);Objects.requireNonNull(labels);if(n.cells.size()!=labels.values.size())throw new IllegalArgumentException("Complete positional metadata population differs; no recycling or ID-based reordering");}
    private static void within(Neighborhoods n,Limits l){Objects.requireNonNull(l);if(n.cells.size()>l.maximumCells||n.names.size()>l.maximumNeighborhoods||n.total>l.maximumMemberships)throw new IllegalArgumentException("Whole original Milo population exceeds requested capacities");}
    private static Map<String,Integer> index(List<String> labels){var result=new HashMap<String,Integer>();for(int i=0;i<labels.size();i++)result.put(labels.get(i),i);return result;}
    private static List<String> ids(List<String> x,String name,int max,boolean unique){Objects.requireNonNull(x);if(x.isEmpty()||x.size()>max)throw new IllegalArgumentException("Whole Milo "+name+" capacity exceeded");var copy=List.copyOf(x);if(unique&&new HashSet<>(copy).size()!=copy.size())throw new IllegalArgumentException("Duplicate original Milo "+name+"; no identifier repair");return copy;}
    private static void finite(double[]x,String name){for(double v:x)if(!Double.isFinite(v))throw new IllegalArgumentException("Nonfinite original Milo "+name+"; no complete finite analysis and no replacement");}
    private static long product(long...values){long n=1;try{for(long v:values)n=Math.multiplyExact(n,v);}catch(ArithmeticException e){throw new IllegalArgumentException("Milo capacity overflow",e);}return n;}
    private static void products(Limits l,long n){Objects.requireNonNull(l);if(n>l.maximumProducts)throw new IllegalArgumentException("Whole Milo product capacity exceeded; no prefix result");}
    private static void bytes(Limits l,long...entries){long n=0;try{for(long x:entries)n=Math.addExact(n,Math.multiplyExact(x,8));}catch(ArithmeticException e){throw new IllegalArgumentException("Milo numeric capacity overflow",e);}if(n>l.maximumNumericBytes)throw new IllegalArgumentException("Whole Milo numeric-byte capacity exceeded; no prefix result");}
    private static void check(BooleanSupplier c){if(Thread.currentThread().isInterrupted()||c.getAsBoolean())throw new CancellationException("Milo native calculation cancelled; no complete result");}
    private static final class Sum {double sum,correction;void add(double x){double t=sum+x;correction+=Math.abs(sum)>=Math.abs(x)?(sum-t)+x:(x-t)+sum;sum=t;}double value(){return sum+correction;}}
}
