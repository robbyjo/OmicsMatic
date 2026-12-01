/* SPDX-License-Identifier: GPL-3.0-or-later
 * Tree path recurrences adapted from SHAP 0.42.1, Copyright (c) 2018 Scott Lundberg (MIT).
 * The complete upstream notice is retained in org/jlinalg/omics/shap0421/LICENSE-shap.txt.
 */
package org.jlinalg.omics.ml;

import java.io.IOException;
import java.util.*;

/** Native complete-cohort, tree-path-dependent Tree SHAP. Interventional and Deep SHAP are separate algorithms. */
public final class TreeShap {
    private TreeShap(){ }
    public enum Precision { FLOAT32, FLOAT64 }
    /** Source tree arrays. Owned copies retain leaves; internal expectations are initialized as in SHAP. */
    public static final class Tree {
        private final int[] left,right,missing,feature;
        private final double[] threshold,cover;
        private final double[][] value;
        private final int depth,outputs;
        public Tree(int[] left,int[] right,int[] missing,int[] feature,double[] threshold,double[] cover,double[][] value) {
            Objects.requireNonNull(left);int n=left.length;if(n<1||right.length!=n||missing.length!=n||feature.length!=n||threshold.length!=n||cover.length!=n||value.length!=n)throw new IllegalArgumentException("Complete nonempty tree arrays must have the same node population");
            this.left=left.clone();this.right=right.clone();this.missing=missing.clone();this.feature=feature.clone();this.threshold=threshold.clone();this.cover=cover.clone();this.value=new double[n][];
            outputs=value[0].length;if(outputs<1)throw new IllegalArgumentException("Complete leaf output vectors required");
            int[] parents=new int[n];
            for(int i=0;i<n;i++) {
                if(value[i].length!=outputs)throw new IllegalArgumentException("Tree output dimensions differ");this.value[i]=value[i].clone();
                if(!Double.isFinite(cover[i])||cover[i]<0||!Double.isFinite(threshold[i]))throw new IllegalArgumentException("Tree thresholds/covers must be finite and covers nonnegative");
                for(double v:value[i])if(!Double.isFinite(v))throw new IllegalArgumentException("Nonfinite tree outputs are outside the validated native profile; no repair");
                if(left[i]==-1&&right[i]==-1) {if(missing[i]!=-1)throw new IllegalArgumentException("Leaf default child differs");}
                else {
                    if(left[i]<0||right[i]<0||left[i]>=n||right[i]>=n||left[i]==right[i]||feature[i]<0||(missing[i]!=left[i]&&missing[i]!=right[i]))throw new IllegalArgumentException("Invalid split/child/default-child population");
                    if(++parents[left[i]]!=1||++parents[right[i]]!=1)throw new IllegalArgumentException("Tree nodes cannot have multiple parents");
                    double sum=cover[left[i]]+cover[right[i]];
                    if(!Double.isFinite(sum)||Math.abs(sum-cover[i])>1e-10*Math.max(1,Math.abs(cover[i])))throw new IllegalArgumentException("Child training covers do not sum to the parent; no renormalization");
                }
            }
            if(parents[0]!=0)throw new IllegalArgumentException("Tree root has a parent/cycle");for(int i=1;i<n;i++)if(parents[i]!=1)throw new IllegalArgumentException("Unreachable or disconnected tree node");
            int[] stack=new int[n],levels=new int[n],order=new int[n];int pending=1,count=0,maximum=0;stack[0]=0;
            while(pending>0){int node=stack[--pending];order[count++]=node;maximum=Math.max(maximum,levels[node]);if(left[node]!=-1){levels[left[node]]=levels[node]+1;levels[right[node]]=levels[node]+1;stack[pending++]=left[node];stack[pending++]=right[node];}}
            if(count!=n)throw new IllegalArgumentException("Disconnected tree cycle");depth=maximum;
            // Original SHAP initialization recomputes internal expectations from leaves and child covers.
            // The original caller arrays remain unchanged.
            for(int j=n-1;j>=0;j--){int node=order[j];if(left[node]==-1)continue;int l=left[node],r=right[node];double sum=cover[l]+cover[r];for(int k=0;k<outputs;k++)this.value[node][k]=sum>0?(cover[l]*this.value[l][k]+cover[r]*this.value[r][k])/sum:0;}
        }
        public int nodes(){return left.length;}
        public int maximumDepth(){return depth;}
    }
    public static final class Ensemble {
        private final List<Tree> trees;
        private final int features,outputs,depth;
        private final double[] offset;
        private final Precision precision;
        public Ensemble(int features,double[] offset,List<Tree> trees,Precision precision) {
            if(features<1||offset.length<1||trees.isEmpty())throw new IllegalArgumentException("Complete nonempty feature, output and tree populations required");
            this.features=features;this.outputs=offset.length;this.offset=offset.clone();this.trees=List.copyOf(trees);this.precision=Objects.requireNonNull(precision);int maximum=0;
            for(double v:offset)if(!Double.isFinite(v))throw new IllegalArgumentException("Nonfinite base offset");
            for(var tree:trees){if(tree.outputs!=outputs)throw new IllegalArgumentException("Ensemble output dimensions differ");for(int i=0;i<tree.nodes();i++)if(tree.left[i]!=-1&&tree.feature[i]>=features)throw new IllegalArgumentException("Tree split feature exceeds the complete feature population");maximum=Math.max(maximum,tree.depth);}depth=maximum;
        }
        public int features(){return features;}
        public int outputs(){return outputs;}
        public int trees(){return trees.size();}
        public int maximumDepth(){return depth;}
    }
    public record Limits(int maximumRows,int maximumFeatures,int maximumOutputs,int maximumTrees,int maximumDepth,
                         long maximumNodes,long maximumResultValues,long maximumNodeVisits) {
        public Limits {if(maximumRows<1||maximumFeatures<1||maximumOutputs<1||maximumTrees<1||maximumDepth<0||maximumDepth>512||maximumNodes<1||maximumResultValues<1||maximumNodeVisits<1)throw new IllegalArgumentException("Positive complete-population capacities and maximum depth0..512 required");}
    }
    /** Values are [row][feature][output]. All arrays in the result are caller-owned. */
    public record Result(double[] expectedValue,double[][] predictions,double[][][] values,double[][] meanAbsoluteValues,
                         double[][] additivityResiduals,long nodeVisits,long missingInputCells,long infiniteInputCells,
                         long float32OverflowCells,List<String> warnings) { }

    public static Result explain(Ensemble model,double[][] observations,Limits limits)throws IOException {
        Objects.requireNonNull(model);Objects.requireNonNull(observations);Objects.requireNonNull(limits);
        int n=observations.length,f=model.features,o=model.outputs;
        if(n<1||n>limits.maximumRows()||f>limits.maximumFeatures()||o>limits.maximumOutputs()||model.trees.size()>limits.maximumTrees()||model.depth>limits.maximumDepth())throw new IOException("Complete native Tree SHAP population/depth capacity exceeded; no subset admitted");
        long nodes=0;for(var tree:model.trees){nodes=add(nodes,tree.nodes());for(int i=0;i<tree.nodes();i++)if(tree.left[i]==-1&&tree.cover[i]<=0)throw new IOException("Original tree-path-dependent SHAP requires positive training cover for every leaf; no smoothing or interventional substitution");}
        if(nodes>limits.maximumNodes()||multiply(nodes,n)>limits.maximumNodeVisits()||multiply(multiply(n,f),o)>limits.maximumResultValues())throw new IOException("Complete native Tree SHAP node/result/work capacity exceeded; no prefix admitted");
        for(var row:observations)if(row==null||row.length!=f)throw new IOException("Every observation requires the complete ordered feature population");
        double[] expected=model.offset.clone();for(var tree:model.trees)for(int k=0;k<o;k++)expected[k]+=tree.value[0][k];
        for(double v:expected)finite(v,"complete ensemble expectation");
        double[][] predictions=new double[n][o],means=new double[f][o],residuals=new double[n][o];double[][][] values=new double[n][f][o];
        var frames=new Frame[model.depth+2];for(int i=0;i<frames.length;i++)frames[i]=new Frame(model.depth+2);
        long visits=0,missing=0,infinite=0,overflow=0;
        for(int row=0;row<n;row++) {
            interrupted();double[] x=observations[row].clone();
            for(int j=0;j<f;j++){if(Double.isNaN(x[j]))missing++;else if(Double.isInfinite(x[j]))infinite++;if(model.precision==Precision.FLOAT32){double cast=(float)x[j];if(Double.isFinite(x[j])&&Double.isInfinite(cast))overflow++;x[j]=cast;}}
            predictions[row]=model.offset.clone();
            for(var tree:model.trees) {
                int leaf=0;while(tree.left[leaf]!=-1)leaf=child(tree,leaf,x);
                for(int k=0;k<o;k++)predictions[row][k]+=tree.value[leaf][k];
                visits=add(visits,recurse(tree,x,values[row],0,0,0,null,1,1,-1,frames));
            }
            for(int k=0;k<o;k++){finite(predictions[row][k],"ensemble prediction");double sum=expected[k];for(int j=0;j<f;j++){finite(values[row][j][k],"SHAP value");sum+=values[row][j][k];means[j][k]+=Math.abs(values[row][j][k]);}residuals[row][k]=sum-predictions[row][k];finite(residuals[row][k],"additivity residual");
                if(Math.abs(residuals[row][k])/(Math.abs(sum)+1e-2)>1e-2)throw new IOException("Original SHAP0.42.1 additivity criterion failed; no attribution repair or completed result");}
        }
        for(var row:means)for(int k=0;k<o;k++){row[k]/=n;finite(row[k],"mean absolute SHAP value");}
        var warnings=new ArrayList<String>();
        if(missing>0)warnings.add("Retained "+missing+" NaN input cells and followed each source tree's explicit missing branch. Underlying sklearn prediction validation is a separate contract.");
        if(infinite>0||overflow>0)warnings.add("Retained IEEE infinite inputs and declared float32 casting: "+infinite+" original infinite cells; "+overflow+" finite values overflowed on the source float32 cast. No clipping/imputation occurred.");
        warnings.add("Tree-path-dependent output attribution only. Training covers define the missing-feature game; interventional, Deep SHAP and R kernelshap are separate operations. No feature attribution establishes causality or biological validity.");
        return new Result(expected,predictions,values,means,residuals,visits,missing,infinite,overflow,List.copyOf(warnings));
    }
    private static int child(Tree t,int node,double[] x){int feature=t.feature[node];return Double.isNaN(x[feature])?t.missing[node]:x[feature]<=t.threshold[node]?t.left[node]:t.right[node];}
    private static final class Frame {
        final int[] feature;final double[] zero,one,weight;
        Frame(int size){feature=new int[size];zero=new double[size];one=new double[size];weight=new double[size];}
        void copy(Frame parent,int count){System.arraycopy(parent.feature,0,feature,0,count);System.arraycopy(parent.zero,0,zero,0,count);System.arraycopy(parent.one,0,one,0,count);System.arraycopy(parent.weight,0,weight,0,count);}
    }
    private static long recurse(Tree tree,double[] x,double[][] phi,int node,int uniqueDepth,int physicalDepth,Frame parent,double zero,double one,int feature,Frame[] frames)throws IOException {
        interrupted();Frame path=frames[physicalDepth];if(parent!=null)path.copy(parent,uniqueDepth+1);extend(path,uniqueDepth,zero,one,feature);
        if(tree.left[node]==-1){for(int i=1;i<=uniqueDepth;i++){double scale=unwound(path,uniqueDepth,i)*(path.one[i]-path.zero[i]);for(int k=0;k<tree.outputs;k++)phi[path.feature[i]][k]+=scale*tree.value[node][k];}return 1;}
        int hot=child(tree,node,x),cold=hot==tree.left[node]?tree.right[node]:tree.left[node];double total=tree.cover[node],hotZero=tree.cover[hot]/total,coldZero=tree.cover[cold]/total,incomingZero=1,incomingOne=1;int split=tree.feature[node],index=0;
        while(index<=uniqueDepth&&path.feature[index]!=split)index++;
        if(index<=uniqueDepth){incomingZero=path.zero[index];incomingOne=path.one[index];unwind(path,uniqueDepth,index);uniqueDepth--;}
        long first=recurse(tree,x,phi,hot,uniqueDepth+1,physicalDepth+1,path,hotZero*incomingZero,incomingOne,split,frames);
        long second=recurse(tree,x,phi,cold,uniqueDepth+1,physicalDepth+1,path,coldZero*incomingZero,0,split,frames);return add(1,add(first,second));
    }
    private static void extend(Frame p,int depth,double zero,double one,int feature){p.feature[depth]=feature;p.zero[depth]=zero;p.one[depth]=one;p.weight[depth]=depth==0?1:0;for(int i=depth-1;i>=0;i--){p.weight[i+1]+=one*p.weight[i]*(i+1.0)/(depth+1.0);p.weight[i]=zero*p.weight[i]*(depth-i)/(depth+1.0);}}
    private static void unwind(Frame p,int depth,int index){double one=p.one[index],zero=p.zero[index],next=p.weight[depth];for(int i=depth-1;i>=0;i--){if(one!=0){double old=p.weight[i];p.weight[i]=next*(depth+1.0)/((i+1.0)*one);next=old-p.weight[i]*zero*(depth-i)/(depth+1.0);}else p.weight[i]=p.weight[i]*(depth+1.0)/(zero*(depth-i));}for(int i=index;i<depth;i++){p.feature[i]=p.feature[i+1];p.zero[i]=p.zero[i+1];p.one[i]=p.one[i+1];}}
    private static double unwound(Frame p,int depth,int index){double one=p.one[index],zero=p.zero[index],next=p.weight[depth],total=0;for(int i=depth-1;i>=0;i--){if(one!=0){double part=next*(depth+1.0)/((i+1.0)*one);total+=part;next=p.weight[i]-part*zero*((depth-i)/(depth+1.0));}else total+=(p.weight[i]/zero)/((depth-i)/(depth+1.0));}return total;}
    private static void finite(double value,String name)throws IOException{if(!Double.isFinite(value))throw new IOException("Nonfinite "+name+"; no completed native result");}
    private static long add(long a,long b)throws IOException{try{return Math.addExact(a,b);}catch(ArithmeticException e){throw new IOException("Complete native Tree SHAP capacity overflow",e);}}
    private static long multiply(long a,long b)throws IOException{try{return Math.multiplyExact(a,b);}catch(ArithmeticException e){throw new IOException("Complete native Tree SHAP capacity overflow",e);}}
    private static void interrupted()throws IOException{if(Thread.currentThread().isInterrupted())throw new IOException("Native Tree SHAP interrupted; no completed result");}
}
