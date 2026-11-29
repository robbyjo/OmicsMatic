/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * Original CellTypist 1.6.0/1.6.3 source behavior: Teichmann Lab, MIT licence.
 * This independent implementation does not fit a classifier or infer a model edition. */
package org.jlinalg.singlecell;

import java.util.*;
import java.util.concurrent.CancellationException;
import java.util.function.BooleanSupplier;

/**
 * Native CellTypist scoring of an explicitly normalized, identified query and an
 * exported original linear model. Query-order gene intersection, scaler values,
 * upper-only clipping, binary sign expansion, independent sigmoids and strict
 * probability thresholds and NumPy's batch-dependent unassigned-label truncation
 * follow the original Python implementations. Source
 * loading, normalization, identifier projections, training, over-clustering and
 * plots require their separately qualified workflows. No missing gene value,
 * identifier, nonfinite value, margin or probability is repaired.
 */
public final class CellTypistInference {
    private CellTypistInference() { }
    public enum Edition { CELLTYPIST_1_6_0, CELLTYPIST_1_6_3 }
    public enum Mode { BEST_MATCH, PROB_MATCH }
    public record Warning(String code,long affected,String message,String requiredAction) { }
    public record Limits(int maximumCells,int maximumGenes,int maximumClasses,
                         long maximumWorkingBytes,long maximumProducts) {
        public Limits {
            if(maximumCells<1||maximumGenes<1||maximumClasses<2||maximumWorkingBytes<0||maximumProducts<0)
                throw new IllegalArgumentException("Invalid CellTypist capacities");
        }
        public static Limits defaults(){return new Limits(1_000_000,1_000_000,10_000,2_147_483_648L,2_000_000_000L);}
    }

    /** Original string labels and feature order are retained, including empty strings. */
    public static final class Model {
        private final Edition edition;
        private final List<String> genes,classes;
        private final double[][] coefficients;
        private final double[] intercepts,means,scales;
        private final boolean withMean;
        public Model(Edition edition,List<String> genes,List<String> classes,double[][] coefficients,
                     double[] intercepts,double[] means,double[] scales,boolean withMean,Limits limits) {
            this.edition=Objects.requireNonNull(edition);Objects.requireNonNull(limits);
            this.genes=identifiers(genes,"model genes",limits.maximumGenes,true);
            this.classes=identifiers(classes,"model classes",limits.maximumClasses,true);
            if(this.classes.size()<2)throw new IllegalArgumentException("An original fitted model needs at least two classes");
            int rows=this.classes.size()==2?1:this.classes.size();Objects.requireNonNull(coefficients);
            if(coefficients.length!=rows)throw new IllegalArgumentException("Original binary model has one coefficient row; multiclass has one per class");
            requireBytes(limits,checkedProduct(rows,this.genes.size()),checkedProduct(3L,this.genes.size()),rows);
            this.coefficients=new double[rows][];
            for(int i=0;i<rows;i++)this.coefficients[i]=vector(coefficients[i],this.genes.size(),"coefficient row");
            this.intercepts=vector(intercepts,rows,"intercepts");this.means=vector(means,this.genes.size(),"scaler means");
            this.scales=vector(scales,this.genes.size(),"scaler scales");this.withMean=withMean;
            for(double scale:this.scales)if(scale<=0)throw new IllegalArgumentException("Original scaler scales must be positive; no zero-scale substitution");
        }
        public Edition edition(){return edition;}
        public List<String> genes(){return genes;}
        public List<String> classes(){return classes;}
        public boolean withMean(){return withMean;}
    }

    /** Cell-major finite expression after the explicitly declared source preprocessing. */
    public static final class Query {
        private final List<String> cells,genes;
        private final double[] expression;
        public Query(List<String> cells,List<String> genes,double[] expression,Limits limits) {
            Objects.requireNonNull(limits);this.cells=identifiers(cells,"query cells",limits.maximumCells,true);
            this.genes=identifiers(genes,"query genes",limits.maximumGenes,true);
            long entries=checkedProduct(this.cells.size(),this.genes.size());requireBytes(limits,entries);
            if(entries>Integer.MAX_VALUE-8)throw new IllegalArgumentException("Complete query exceeds Java array capacity");
            this.expression=vector(expression,(int)entries,"query expression");
        }
        public List<String> cells(){return cells;}
        public List<String> genes(){return genes;}
    }

    public static final class Prediction {
        private final Edition edition;
        private final List<String> cells,classes,labels,matchedGenes;
        private final double[] margins,probabilities;
        private final int sourceLabelWidth;
        private final List<Warning> warnings;
        private Prediction(Edition edition,List<String> cells,List<String> classes,List<String> labels,
                           List<String> matchedGenes,double[] margins,double[] probabilities,int sourceLabelWidth,List<Warning> warnings) {
            this.edition=edition;this.cells=cells;this.classes=classes;this.labels=List.copyOf(labels);
            this.matchedGenes=List.copyOf(matchedGenes);this.margins=margins;this.probabilities=probabilities;
            this.sourceLabelWidth=sourceLabelWidth;this.warnings=List.copyOf(warnings);
        }
        public Edition edition(){return edition;}
        public List<String> cells(){return cells;}
        public List<String> classes(){return classes;}
        public List<String> labels(){return labels;}
        public List<String> matchedGenes(){return matchedGenes;}
        public double margin(int cell,int type){return margins[index(cell,type)];}
        public double probability(int cell,int type){return probabilities[index(cell,type)];}
        public double[] margins(){return margins.clone();}
        public double[] probabilities(){return probabilities.clone();}
        public int sourceLabelWidth(){return sourceLabelWidth;}
        public List<Warning> warnings(){return warnings;}
        private int index(int cell,int type){Objects.checkIndex(cell,cells.size());Objects.checkIndex(type,classes.size());return cell*classes.size()+type;}
    }

    public static Prediction predictNormalized(Model model,Query query,Mode mode,double probabilityThreshold,
                                                Limits limits,BooleanSupplier cancelled) {
        Objects.requireNonNull(model);Objects.requireNonNull(query);Objects.requireNonNull(mode);Objects.requireNonNull(limits);Objects.requireNonNull(cancelled);
        if(!Double.isFinite(probabilityThreshold))throw new IllegalArgumentException("Probability threshold must be finite; it is never clamped");
        if(query.cells.size()>limits.maximumCells||query.genes.size()>limits.maximumGenes||model.genes.size()>limits.maximumGenes||model.classes.size()>limits.maximumClasses)
            throw new IllegalArgumentException("Complete CellTypist population exceeds the declared capacity");
        var modelIndex=new HashMap<String,Integer>();for(int i=0;i<model.genes.size();i++)modelIndex.put(model.genes.get(i),i);
        int[] queryColumns=new int[query.genes.size()],modelColumns=new int[query.genes.size()];var matched=new ArrayList<String>();int matches=0;
        for(int i=0;i<query.genes.size();i++){Integer j=modelIndex.get(query.genes.get(i));if(j!=null){queryColumns[matches]=i;modelColumns[matches++]=j;matched.add(query.genes.get(i));}}
        if(matches==0)throw new IllegalArgumentException("No query features overlap with the original model; identifiers are not normalized or repaired");
        int nc=query.cells.size(),nt=model.classes.size();long entries=checkedProduct(nc,nt);
        if(entries>Integer.MAX_VALUE-8)throw new IllegalArgumentException("Complete CellTypist output exceeds Java array capacity");
        long products=checkedProduct(nc,matches,model.coefficients.length);
        if(products>limits.maximumProducts)throw new IllegalArgumentException("Complete CellTypist score-product capacity exceeded; no prefix result");
        requireBytes(limits,checkedProduct(nc,query.genes.size()),checkedProduct(model.coefficients.length,model.genes.size()),checkedProduct(2,entries),matches,checkedProduct(3,model.genes.size()));
        double[] margins=new double[(int)entries],probabilities=new double[(int)entries],scaled=new double[matches];var labels=new ArrayList<String>(nc);long work=0;
        check(cancelled);
        for(int cell=0;cell<nc;cell++) {
            check(cancelled);
            for(int j=0;j<matches;j++) {
                int g=modelColumns[j];double value=(query.expression[cell*query.genes.size()+queryColumns[j]]-(model.withMean?model.means[g]:0.0))/model.scales[g];
                if(value>10.0)value=10.0;
                if(!Double.isFinite(value))throw new ArithmeticException("Nonfinite original scaled expression; no repaired or partial prediction");
                scaled[j]=value;
            }
            for(int type=0;type<model.coefficients.length;type++) {
                double score=0.0;
                for(int j=0;j<matches;j++){score+=scaled[j]*model.coefficients[type][modelColumns[j]];if((++work&4095)==0)check(cancelled);}
                score+=model.intercepts[type];
                if(!Double.isFinite(score))throw new ArithmeticException("Nonfinite CellTypist margin; no repaired or partial prediction");
                if(nt==2){margins[cell*nt]=-score;margins[cell*nt+1]=score;}else margins[cell*nt+type]=score;
            }
            int best=0;var selected=new ArrayList<String>();
            for(int type=0;type<nt;type++) {
                int k=cell*nt+type;double probability=1.0/(1.0+Math.exp(-margins[k]));probabilities[k]=probability;
                if(margins[k]>margins[cell*nt+best])best=type;
                if(probability>probabilityThreshold)selected.add(model.classes.get(type));
            }
            String label=mode==Mode.BEST_MATCH?model.classes.get(best):String.join("|",selected);
            labels.add(label);
        }
        int width=0;var warnings=new ArrayList<Warning>();
        if(mode==Mode.PROB_MATCH) {
            // Original: np.array(joined_labels), followed by labs[labs == ''] = 'Unassigned'.
            // NumPy chooses a Unicode width from the entire batch before that assignment.
            width=1;for(String label:labels)width=Math.max(width,label.codePointCount(0,label.length()));
            long truncated=0;String placeholder="Unassigned".substring(0,Math.min(width,10));
            for(int i=0;i<labels.size();i++)if(labels.get(i).isEmpty()){labels.set(i,placeholder);if(width<10)truncated++;}
            if(truncated>0)warnings.add(new Warning("SOURCE_UNASSIGNED_LABEL_TRUNCATED",truncated,
                "Original CellTypist NumPy string width "+width+" truncates the Unassigned placeholder to "+placeholder,
                "Retain the original labels and threshold mask. Do not rename a real cell type that happens to share this placeholder; interpret unassigned cells using the original probability-threshold selection."));
        }
        check(cancelled);return new Prediction(model.edition,query.cells,model.classes,labels,matched,margins,probabilities,width,warnings);
    }

    public record VoteGroup(String cluster,String dominantLabel,long cells,long dominantCells,
                            double dominantFraction,String reportedLabel) { }
    public record Voting(List<String> clusters,List<String> labels,List<VoteGroup> groups) {
        public Voting {clusters=List.copyOf(clusters);labels=List.copyOf(labels);groups=List.copyOf(groups);}
    }

    /** Complete, unfiltered original dotplot statistics; rows are assigned types. */
    public static final class Dotplot {
        private final List<String> predictions,references;
        private final double[][] fractions,means;
        private Dotplot(List<String> p,List<String> r,double[][] f,double[][] m){predictions=List.copyOf(p);references=List.copyOf(r);fractions=f;means=m;}
        public List<String> predictions(){return predictions;}
        public List<String> references(){return references;}
        public double fraction(int p,int r){return fractions[p][r];}
        public double meanProbability(int p,int r){return means[p][r];}
    }

    /**
     * Matches original _get_fraction_prob_df, including conditional mean scores,
     * absent-pair zeros and reference ordering. Category orders must be exported
     * from the original categorical view, rather than inferred from model order.
     * A score is the assigned class's sigmoid, or row maximum for a nonclass label.
     */
    public static Dotplot dotplot(Prediction scores,List<String> assigned,List<String> references,
                                 List<String> predictionCategories,List<String> referenceCategories,
                                 Limits limits,BooleanSupplier cancelled) {
        Objects.requireNonNull(scores);Objects.requireNonNull(limits);Objects.requireNonNull(cancelled);
        var a=identifiers(assigned,"dotplot assignments",limits.maximumCells,false);
        var r=identifiers(references,"dotplot references",limits.maximumCells,false);
        var pc=identifiers(predictionCategories,"dotplot prediction categories",limits.maximumClasses,true);
        var rc=identifiers(referenceCategories,"dotplot reference categories",limits.maximumClasses,true);
        if(a.size()!=scores.cells.size()||r.size()!=a.size()||!new HashSet<>(a).equals(new HashSet<>(pc))||!new HashSet<>(r).equals(new HashSet<>(rc)))
            throw new IllegalArgumentException("Complete observed categorical dotplot populations required; no dropped or invented category");
        requireBytes(limits,checkedProduct(3,pc.size(),rc.size()));
        var pi=new HashMap<String,Integer>();var ri=new HashMap<String,Integer>();var ci=new HashMap<String,Integer>();
        for(int i=0;i<pc.size();i++)pi.put(pc.get(i),i);for(int i=0;i<rc.size();i++)ri.put(rc.get(i),i);for(int i=0;i<scores.classes.size();i++)ci.put(scores.classes.get(i),i);
        long[][] counts=new long[pc.size()][rc.size()];long[] totals=new long[rc.size()];double[][] sums=new double[pc.size()][rc.size()];
        for(int i=0;i<a.size();i++){
            if((i&4095)==0)check(cancelled);int p=pi.get(a.get(i)),j=ri.get(r.get(i));Integer type=ci.get(a.get(i));double score;
            if(type!=null)score=scores.probability(i,type);else{score=0;for(int k=0;k<scores.classes.size();k++)score=Math.max(score,scores.probability(i,k));}
            counts[p][j]++;totals[j]++;sums[p][j]+=score;
        }
        int[] best=new int[rc.size()];double[] max=new double[rc.size()];var order=new ArrayList<Integer>();
        for(int j=0;j<rc.size();j++){order.add(j);for(int p=0;p<pc.size();p++){double f=(double)counts[p][j]/totals[j];if(f>max[j]){max[j]=f;best[j]=p;}}}
        // TimSort is stable: original reference category order breaks exact ties.
        order.sort(Comparator.<Integer>comparingInt(j->best[j]).thenComparing((x,y)->Double.compare(max[y],max[x])));
        double[][] fractions=new double[pc.size()][rc.size()],means=new double[pc.size()][rc.size()];var ordered=new ArrayList<String>();
        for(int j=0;j<order.size();j++){int old=order.get(j);ordered.add(rc.get(old));for(int p=0;p<pc.size();p++){fractions[p][j]=(double)counts[p][old]/totals[old];means[p][j]=counts[p][old]==0?0:sums[p][old]/counts[p][old];}}
        check(cancelled);return new Dotplot(pc,ordered,fractions,means);
    }

    /** Default prediction categorical order is Python Unicode code-point order, not model order. */
    public static Voting majorityVote(List<String> predicted,List<String> clusters,double minimumProportion,
                                      Limits limits,BooleanSupplier cancelled) {
        Objects.requireNonNull(limits);Objects.requireNonNull(cancelled);
        List<String> labels=identifiers(predicted,"predicted labels",limits.maximumCells,false);
        List<String> clusterIds=identifiers(clusters,"over-clustering labels",limits.maximumCells,false);
        if(labels.size()!=clusterIds.size()||!Double.isFinite(minimumProportion))throw new IllegalArgumentException("Whole voting population and a finite minimum proportion are required");
        requireBytes(limits,checkedProduct(8L,labels.size()));
        var counts=new HashMap<String,Map<String,Long>>();
        for(int i=0;i<labels.size();i++){if((i&4095)==0)check(cancelled);counts.computeIfAbsent(clusterIds.get(i),k->new HashMap<>()).merge(labels.get(i),1L,Long::sum);}
        var names=new ArrayList<>(counts.keySet());names.sort(CellTypistInference::pythonCompare);var groups=new ArrayList<VoteGroup>();var results=new HashMap<String,String>();
        for(String cluster:names) {
            check(cancelled);long n=0,max=-1;String best=null;
            for(var row:counts.get(cluster).entrySet()) {
                n+=row.getValue();if(row.getValue()>max||row.getValue()==max&&pythonCompare(row.getKey(),best)<0){max=row.getValue();best=row.getKey();}
            }
            double fraction=(double)max/n;String reported=fraction<minimumProportion?"Heterogeneous":best;
            groups.add(new VoteGroup(cluster,best,n,max,fraction,reported));results.put(cluster,reported);
        }
        var voted=new ArrayList<String>(labels.size());for(String cluster:clusterIds)voted.add(results.get(cluster));check(cancelled);
        return new Voting(clusterIds,voted,groups);
    }

    private static int pythonCompare(String a,String b) {
        int i=0,j=0;while(i<a.length()&&j<b.length()){int x=a.codePointAt(i),y=b.codePointAt(j);if(x!=y)return Integer.compare(x,y);i+=Character.charCount(x);j+=Character.charCount(y);}
        return Integer.compare(a.length()-i,b.length()-j);
    }
    private static List<String> identifiers(List<String> values,String name,int maximum,boolean unique) {
        Objects.requireNonNull(values);if(values.isEmpty()||values.size()>maximum)throw new IllegalArgumentException("Invalid complete "+name+" population");var result=List.copyOf(values);
        if(unique&&new HashSet<>(result).size()!=result.size())throw new IllegalArgumentException("Duplicate "+name+"; this native profile requires the declared original unique identifier view and never renames IDs");return result;
    }
    private static double[] vector(double[] values,int expected,String name) {
        Objects.requireNonNull(values);if(values.length!=expected)throw new IllegalArgumentException("Whole "+name+" length differs");double[] result=values.clone();
        for(double value:result)if(!Double.isFinite(value))throw new IllegalArgumentException("Nonfinite "+name+"; no NaN/Inf repair");return result;
    }
    private static long checkedProduct(long...values) {
        long product=1;try{for(long value:values)product=Math.multiplyExact(product,value);}catch(ArithmeticException e){throw new IllegalArgumentException("CellTypist capacity arithmetic overflow",e);}return product;
    }
    private static void requireBytes(Limits limits,long...entries) {
        long total=0;try{for(long n:entries)total=Math.addExact(total,Math.multiplyExact(n,8));}catch(ArithmeticException e){throw new IllegalArgumentException("CellTypist byte capacity overflow",e);}
        if(total>limits.maximumWorkingBytes)throw new IllegalArgumentException("Complete CellTypist working-byte capacity exceeded; no prefix result");
    }
    private static void check(BooleanSupplier cancelled){if(Thread.currentThread().isInterrupted()||cancelled.getAsBoolean())throw new CancellationException("CellTypist native analysis cancelled; no complete result");}
}
