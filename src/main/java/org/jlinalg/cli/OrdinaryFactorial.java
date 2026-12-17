/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;

/** Complete two-factor fixed-effects layout, including unbalanced independent cells. */
final class OrdinaryFactorial {
    private OrdinaryFactorial() {}
    record Row(String a,String b,double value) {}
    record Mean(String level,String a,String b,double estimate,double variance,int observations) {}
    record Family(String id,List<Mean> means) {}
    record Effect(String term,double ss,int df,double errorSS,int errorDf,double f,double p) {}
    record Result(List<Effect> effects,List<Mean> cells,List<Family> families,int errorDf) {}

    private static final class Cell {
        int n;
        double mean,ss;
        void add(double x) {
            double delta=x-mean;
            mean+=delta/++n;
            ss+=delta*(x-mean);
        }
    }

    static Result fit(List<Row> data,String type,String compare,boolean additive) throws IOException {
        var a=new LinkedHashMap<String,Integer>();
        var b=new LinkedHashMap<String,Integer>();
        if (data.isEmpty()) throw new IOException("Supply observations");
        if (!Set.of("I","II","III").contains(type)) throw new IOException("Choose --ss I, II or III");
        double origin=data.get(0).value;
        for (var row:data) {
            if (!Double.isFinite(row.value) || row.a.isBlank() || row.b.isBlank())
                throw new IOException("Supply two factors and finite values");
            a.computeIfAbsent(row.a, key->a.size());
            b.computeIfAbsent(row.b, key->b.size());
        }
        int m=a.size(),n=b.size();
        if (m<2 || n<2 || (long)m*n>4096 || m+n>512)
            throw new IOException("Supply at least two levels per factor, at most 512 total levels and 4096 cells");
        if (additive && !Set.of("none","A","B").contains(compare))
            throw new IOException("Choose marginal A or B comparisons with the additive model");
        int df=data.size()-(additive ? m+n-1 : m*n);
        if (df<1) throw new IOException("Supply replication to estimate residual variance");
        Cell[][] x=new Cell[m][n];
        for (int i=0;i<m;i++) for (int j=0;j<n;j++) x[i][j]=new Cell();
        for (var row:data) x[a.get(row.a)][b.get(row.b)].add(row.value-origin);
        double sse=0;
        for (var row:x) for (var c:row) {
            if (c.n==0) throw new IOException("Empty cell. Supply every combination of factor levels");
            if (additive && c.n!=x[0][0].n)
                throw new IOException("The additive model requires balanced cells");
            sse+=c.ss;
        }
        double[] parts=decompose(x);
        if (additive) sse+=parts[3];
        double mse=sse/df;
        if (!(mse>0) || !Double.isFinite(mse)) throw new IOException("Check for zero residual variance or rescale responses");
        var aNames=List.copyOf(a.keySet());
        var bNames=List.copyOf(b.keySet());
        List<Mean> cells=new ArrayList<>();
        for (int i=0;i<m;i++) for (int j=0;j<n;j++) {
            Cell c=x[i][j];
            cells.add(new Mean("C"+(cells.size()+1),aNames.get(i),bNames.get(j),origin+c.mean,mse/c.n,c.n));
        }
        var marginalA=marginal(x,aNames,n,true,mse,origin);
        var marginalB=marginal(x,bNames,m,false,mse,origin);
        var families=new ArrayList<Family>();
        switch (compare) {
            case "none" -> { }
            case "cells" -> families.add(new Family("cells",cells));
            case "A" -> families.add(new Family("A",marginalA));
            case "B" -> families.add(new Family("B",marginalB));
            case "A-within-B" -> {
                for (int j=0;j<n;j++) {
                    var group=new ArrayList<Mean>();
                    for (int i=0;i<m;i++) group.add(cells.get(i*n+j));
                    families.add(new Family("B"+(j+1),group));
                }
            }
            case "B-within-A" -> {
                for (int i=0;i<m;i++) families.add(new Family("A"+(i+1),cells.subList(i*n,i*n+n)));
            }
            default -> throw new IOException("Choose none, cells, A, B, A-within-B or B-within-A");
        }

        double ssa=switch (type) {
            case "I" -> parts[0];
            case "II" -> parts[1];
            default -> equalMargins(marginal(x,aNames,n,true,1,0));
        };
        double ssb=type.equals("III") ? equalMargins(marginal(x,bNames,m,false,1,0)) : parts[2];
        List<Effect> effects=new ArrayList<>();
        effects.add(effect("A",ssa,m-1,sse,df));
        effects.add(effect("B",ssb,n-1,sse,df));
        if (!additive) effects.add(effect("A:B",parts[3],(m-1)*(n-1),sse,df));
        return new Result(effects,cells,families,df);
    }

    private static Effect effect(String term,double ss,int df,double sse,int residualDf) throws IOException {
        double f=(ss/df)/(sse/residualDf);
        double p=jdistlib.F.cumulative(f,df,residualDf,false,false);
        if (!(p>=0 && p<=1) || !Double.isFinite(f))
            throw new IOException("Unresolved ANOVA statistic. Check scales and residuals");
        return new Effect(term,ss,df,sse,residualDf,f,p);
    }

    private static List<Mean> marginal(Cell[][] x,List<String> names,int other,boolean first,
                                       double mse,double origin) {
        var estimates=new ArrayList<Mean>();
        for (int i=0;i<names.size();i++) {
            double sum=0,v=0;
            int count=0;
            for (int j=0;j<other;j++) {
                Cell c=first ? x[i][j] : x[j][i];
                sum+=c.mean/other;
                v+=1.0/c.n;
                count+=c.n;
            }
            String name=names.get(i);
            estimates.add(new Mean((first ? "A" : "B")+(i+1),first ? name : "",first ? "" : name,
                    origin+sum,mse*(v/other/other),count));
        }
        return estimates;
    }

    // Wald test of equal unweighted marginal means. The cells are disjoint.
    private static double equalMargins(List<Mean> estimates) {
        double s=0,weights=0;
        for (var x:estimates) {
            weights+=1/x.variance;
            s+=x.estimate/x.variance;
        }
        double ss=0;
        for (var x:estimates) {
            double diff=x.estimate-s/weights;
            ss+=diff*diff/x.variance;
        }
        return ss;
    }

    // Weighted projection of cell means onto the additive subspace.
    // Use differences between nested fits to avoid subtracting nearly equal residual sums.
    private static double[] decompose(Cell[][] x) {
        int m=x.length,n=x[0].length;
        double[] target=new double[m*n],sumA=new double[m],sumB=new double[n];
        int[] countA=new int[m],countB=new int[n];
        double sum=0,total=0;
        var design=new Array2DRowRealMatrix(m*n,m+n-1);
        for (int i=0;i<m;i++) for (int j=0;j<n;j++) {
            Cell c=x[i][j];
            double w=Math.sqrt(c.n);
            int row=i*n+j;
            target[row]=c.mean*w;
            design.setEntry(row,i,w);
            if (j>0) design.setEntry(row,m+j-1,w);
            countA[i]+=c.n;
            countB[j]+=c.n;
            total+=c.n;
            sumA[i]+=c.mean*c.n;
            sumB[j]+=c.mean*c.n;
            sum+=c.mean*c.n;
        }
        var beta=new QRDecomposition(design).getSolver().solve(new ArrayRealVector(target,false));
        var fitted=design.operate(beta);
        double[] parts=new double[4];
        for (int i=0;i<m;i++) for (int j=0;j<n;j++) {
            int row=i*n+j;
            double w=Math.sqrt(x[i][j].n);
            double a=w*(sumA[i]/countA[i]),b=w*(sumB[j]/countB[j]);
            double fit=fitted.getEntry(row);
            parts[0]+=square(a-w*(sum/total));
            parts[1]+=square(fit-b);
            parts[2]+=square(fit-a);
            parts[3]+=square(target[row]-fit);
        }
        return parts;
    }

    private static double square(double x) { return x*x; }
}
