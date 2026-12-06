/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.optim.MaxIter;
import org.apache.commons.math3.optim.linear.*;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;

/** Identifies variables that can carry positive balanced flow before any likelihood calculation. */
final class AmpliconFlowSupport {
    private AmpliconFlowSupport() {}

    static boolean[] identify(AmpliconFlow model) throws IOException {
        int n=model.segments, m=model.cost.length-n;
        int[][] ends=new int[m][2];
        int[] degree=new int[m];
        for(int r=0;r<model.columns.length;r++) for(int k=0;k<model.columns[r].length;k++) {
            int j=model.columns[r][k]-n;
            if(j<0) continue;
            double count=-model.values[r][k];
            // Released general optimizer controls can use incidence matrices that are not breakpoint graphs.
            if(count!=Math.rint(count) || count>2-degree[j]) return linearSupport(model);
            for(int a=0;a<(int)count;a++) ends[j][degree[j]++]=r;
        }
        // A vertex is the end reached after traversing a sequence. Crossing the next junction
        // enters another sequence at one end and exits at its opposite end (index xor 1).
        // The common boundary vertex closes open source-to-source paths in the same representation.
        int boundary=2*n;
        List<List<Integer>> forward=adjacency(boundary+1),reverse=adjacency(boundary+1);
        for(int j=0;j<m;j++) {
            if(degree[j]==0) continue;
            int a=ends[j][0], b=degree[j]==1?boundary:ends[j][1];
            connect(forward,reverse,a,b==boundary?boundary:b^1);
            connect(forward,reverse,b,a^1);
        }
        int[] component=components(forward,reverse);
        boolean[] result=new boolean[n+m];
        for(int j=0;j<m;j++) {
            if(degree[j]==0) {result[n+j]=true;continue;}
            int a=ends[j][0],b=degree[j]==1?boundary:ends[j][1];
            if(component[a]==component[b==boundary?boundary:b^1] || component[b]==component[a^1]) {
                result[n+j]=true;result[a/2]=true;
                if(b!=boundary) result[b/2]=true;
            }
        }
        return result;
    }
    private static List<List<Integer>> adjacency(int size) {
        List<List<Integer>> graph=new ArrayList<>(size);
        for(int i=0;i<size;i++) graph.add(new ArrayList<>());
        return graph;
    }
    private static void connect(List<List<Integer>> graph,List<List<Integer>> reverse,int a,int b) {
        graph.get(a).add(b);reverse.get(b).add(a);
    }
    private static int[] components(List<List<Integer>> graph,List<List<Integer>> reverse) {
        int n=graph.size(),last=0;
        int[] next=new int[n],order=new int[n],labels=new int[n];
        boolean[] seen=new boolean[n];
        var stack=new ArrayDeque<Integer>();
        for(int start=0;start<n;start++) {
            if(seen[start]) continue;
            stack.push(start);seen[start]=true;
            while(!stack.isEmpty()) {
                int v=stack.peek();
                if(next[v]==graph.get(v).size()) {order[last++]=stack.pop();continue;}
                int to=graph.get(v).get(next[v]++);
                if(!seen[to]) {seen[to]=true;stack.push(to);}
            }
        }
        Arrays.fill(labels,-1);
        for(int i=n-1;i>=0;i--) {
            int start=order[i];
            if(labels[start]>=0) continue;
            labels[start]=start;stack.push(start);
            while(!stack.isEmpty()) for(int to:reverse.get(stack.pop())) {
                if(labels[to]<0) {labels[to]=start;stack.push(to);}
            }
        }
        return labels;
    }
    private static boolean[] linearSupport(AmpliconFlow model) throws IOException {
        boolean[] support=new boolean[model.cost.length];
        if(canCarry(model,-1)) Arrays.fill(support,true);
        else for(int i=0;i<support.length;i++) support[i]=canCarry(model,i);
        return support;
    }
    // With homogeneous equalities, a positive feasible edge can be scaled to carry at least one.
    // Shift those lower bounds into the right hand side, then solve for the nonnegative remainder.
    private static boolean canCarry(AmpliconFlow model,int selected) throws IOException {
        List<LinearConstraint> constraints=new ArrayList<>();
        for(int r=0;r<model.columns.length;r++) {
            double[] row=new double[model.cost.length];
            double rhs=0;
            for(int k=0;k<model.columns[r].length;k++) {
                int j=model.columns[r][k];row[j]=model.values[r][k];
                if(selected==-1 || selected==j) rhs-=row[j];
            }
            constraints.add(new LinearConstraint(row,Relationship.EQ,rhs));
        }
        try {
            var fit=new SimplexSolver(1e-10,10,1e-12).optimize(new MaxIter(Math.max(1000,10*model.cost.length)),
                    new LinearObjectiveFunction(new double[model.cost.length],0),new LinearConstraintSet(constraints),
                    GoalType.MINIMIZE,new NonNegativeConstraint(true),PivotSelectionRule.BLAND);
            double[] x=fit.getPoint();
            for(int j=0;j<x.length;j++) {
                if(x[j]<-1e-8 || !Double.isFinite(x[j])) throw new IOException("Invalid flow feasibility witness");
                if(selected==-1 || selected==j) x[j]++;
            }
            for(double v:model.multiply(x)) if(!Double.isFinite(v) || Math.abs(v)>1e-7)
                throw new IOException("Could not certify the flow feasibility witness");
            return true;
        } catch(NoFeasibleSolutionException impossible) {return false;}
    }
}
