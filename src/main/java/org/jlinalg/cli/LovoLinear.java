/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.jlinalg.cli.LovoInput.Cohort;
import org.jlinalg.cli.UkbCarrierRegression.*;

/** Fixed nuisance subspace for Gaussian refits. Removed subjects are absent from every normal equation. */
final class LovoLinear {
    private final Cohort data;
    private final Design design;

    LovoLinear(Cohort data) {
        this.data=data;
        double[][] x=Arrays.stream(data.x()).map(double[]::clone).toArray(double[][]::new);
        design=UkbCarrierRegression.prepare(data.y().clone(),x,data.group(),data.levels());
    }

    Fit fit(BitSet carrier, int[] removed) throws IOException {
        if (removed.length==0 || design.failure()!=null) return design.fit(carrier);
        int groups=data.levels(), k=groups+design.basis().length;
        int n=data.size()-removed.length, count=carrier.cardinality();
        if (n<=k+1 || count==0 || count==n || k>256 || design.scale()==0) return direct(carrier,removed);

        // Q includes normalized batch indicators. y is already residualized on the full cohort.
        // On deletion, Q'Q becomes I-Q_removed'Q_removed. Regress the remaining x and y
        // on these restricted columns before computing the coefficient and residual variance.
        double[][] gram=MatrixUtils.createRealIdentityMatrix(k).getData();
        double[] qx=new double[k], qy=new double[k], row=new double[k];
        double xy=0, yy=design.normY2();
        for (int i=carrier.nextSetBit(0);i>=0;i=carrier.nextSetBit(i+1)) {
            axis(i,row);
            for (int j=0;j<k;j++) qx[j]+=row[j];
            xy+=design.y()[i];
        }
        for (int i:removed) {
            axis(i,row);
            double y=design.y()[i];
            yy-=y*y;
            for (int j=0;j<k;j++) {
                qy[j]-=row[j]*y;
                for (int h=0;h<k;h++) gram[j][h]-=row[j]*row[h];
            }
        }
        var svd=new SingularValueDecomposition(new Array2DRowRealMatrix(gram,false));
        if (svd.getInverseConditionNumber()<1e-6) return direct(carrier,removed);
        var solver=svd.getSolver();
        var a=new ArrayRealVector(qx,false);
        var b=new ArrayRealVector(qy,false);
        var projection=solver.solve(b);
        double xx=count-a.dotProduct(solver.solve(a));
        xy-=a.dotProduct(projection);
        yy-=b.dotProduct(projection);
        if (!(xx>1e-6*count)) return direct(carrier,removed);
        double rss=yy-xy*xy/xx;
        if (!(rss>1e-6*design.normY2())) return direct(carrier,removed);
        double beta=(xy/xx)*design.scale();
        double se=Math.sqrt(rss/(n-k-1)/xx)*design.scale();
        if (!(se>0) || !Double.isFinite(se) || !Double.isFinite(beta)) return direct(carrier,removed);
        return new Fit(design.basis().length<data.x().length ? "OK_REDUNDANT" : "OK", beta,se,k+1);
    }

    private void axis(int i, double[] row) {
        int group=data.group()[i];
        Arrays.fill(row,0,data.levels(),0);
        row[group]=1/Math.sqrt(design.counts()[group]);
        for (int j=0;j<design.basis().length;j++) row[data.levels()+j]=design.basis()[j][i];
    }

    // Rebuild on the selected sample near rank loss or cancellation. Drop empty batch levels.
    private Fit direct(BitSet carrier, int[] removed) throws IOException {
        BitSet exclude=new BitSet(), keep=new BitSet();
        for (int i:removed) exclude.set(i);
        int n=data.size()-removed.length;
        if (n<=1 || carrier.isEmpty() || carrier.cardinality()==n)
            return new Fit("ALIASED_CARRIER",Double.NaN,Double.NaN,0);
        double[] y=new double[n];
        double[][] x=new double[data.x().length][n];
        int[] group=new int[n];
        var levels=new HashMap<Integer,Integer>();
        for (int i=0,r=0;i<data.size();i++) if (!exclude.get(i)) {
            group[r]=levels.computeIfAbsent(data.group()[i],ignored -> levels.size());
            y[r]=data.y()[i];
            for (int j=0;j<x.length;j++) x[j][r]=data.x()[j][i];
            if (carrier.get(i)) keep.set(r);
            r++;
        }
        return UkbCarrierRegression.prepare(y,x,group,levels.size()).fit(keep);
    }
}
