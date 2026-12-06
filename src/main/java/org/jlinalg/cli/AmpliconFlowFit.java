/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Damped Newton on the Poisson flow dual. A vanishing barrier handles zero-support edges. */
final class AmpliconFlowFit {
    private AmpliconFlowFit() {}
    private static double dot(double[] x,double[] y) {
        double sum=0;
        for(int i=0;i<x.length;i++) sum+=x[i]*y[i];
        return sum;
    }
    private static double maxAbs(double[] x) {
        double m=0;
        for(double v:x) m=Math.max(m,Math.abs(v));
        return m;
    }
    private static void add(double[] x,double a,double[] step) {
        for(int i=0;i<x.length;i++) x[i]+=a*step[i];
    }
    // Dual Hessian A diag(x / d) A'. Redundant endpoint equations have consistent right hand sides.
    private static double[] direction(AmpliconFlow model,double[] residual,double[] scale) throws IOException {
        double[] x=new double[residual.length], r=residual.clone(), z=new double[r.length], p=new double[r.length];
        double[] diagonal=new double[r.length];
        for(int i=0;i<r.length;i++) {
            for(int k=0;k<model.columns[i].length;k++) {
                double v=model.values[i][k];
                diagonal[i]+=v*v*scale[model.columns[i][k]];
            }
            if (diagonal[i]==0 && r[i]==0) diagonal[i]=1; // A vacuous row after forced-zero removal.
            if (!(diagonal[i]>0) || !Double.isFinite(diagonal[i])) throw new IOException("Nonfinite flow Hessian diagonal");
            z[i]=r[i]/diagonal[i]; p[i]=z[i];
        }
        double rz=dot(r,z);
        double target=maxAbs(residual)*1e-9;
        for(int k=0;k<Math.max(100,5*r.length);k++) {
            double[] d=model.transpose(p);
            double denom=0;
            for(int i=0;i<d.length;i++) {denom+=d[i]*d[i]*scale[i]; d[i]*=scale[i];}
            if (!(denom>0) || !Double.isFinite(denom)) break;
            double step=rz/denom;
            add(x,step,p); add(r,-step,model.multiply(d));
            if (maxAbs(r)<=target) return x;
            for(int i=0;i<r.length;i++) z[i]=r[i]/diagonal[i];
            double next=dot(r,z);
            for(int i=0;i<p.length;i++) p[i]=z[i]+next/rz*p[i];
            rz=next;
        }
        if (maxAbs(r)<=1e-5*maxAbs(residual)) return x;
        throw new IOException("The flow Newton system did not converge. Check the endpoint incidence and use fit-flow-original for comparison");
    }
    static Map<String,Object> run(Map<String,String> opts, Path dest) throws IOException {
        var model=AmpliconFlow.load(opts);
        double[] y=new double[model.columns.length], x=new double[model.cost.length];
        boolean[] supported=AmpliconFlowSupport.identify(model);
        int forced=0;
        boolean zero=false;
        double total=0;
        for(int i=0;i<supported.length;i++) {
            double w=model.observed[i];
            if(!supported[i]) {
                forced++;
                if(w>0) throw new IOException("No balanced flow can carry the positive observed count on "+model.labels.get(i));
            } else if(w==0) zero=true;
            total+=w;
        }
        if(!Double.isFinite(total)) throw new IOException("Nonfinite total observed support");
        double mu=zero && total>0 ? 1 : 0;
        int iterations=0;
        double gap=0, objective=0, residual=0;
        if (total>0) {
            for(;;) {
                boolean converged=false;
                for(int iter=0;iter<180;iter++) {
                    iterations++;
                    double[] d=model.transpose(y), scale=new double[d.length];
                    double dual=0;
                    for(int i=0;i<d.length;i++) {
                        if(!supported[i]) {d[i]=1; continue;}
                        d[i]+=model.cost[i];
                        if (!(d[i]>0) || !Double.isFinite(d[i])) throw new IOException("The flow dual left its finite domain");
                        double w=model.observed[i];
                        x[i]=(w+mu)/d[i];
                        scale[i]=x[i]/d[i];
                        if(!Double.isFinite(x[i]) || !Double.isFinite(scale[i])) throw new IOException("Nonfinite flow iterate");
                        if(w>0) dual+=w*(1+Math.log(d[i])-Math.log(w));
                    }
                    double[] balance=model.multiply(x);
                    residual=maxAbs(balance);
                    objective=model.objective(x);gap=Math.abs(objective-dual);
                    if(!Double.isFinite(gap) || !Double.isFinite(residual)) throw new IOException("Nonfinite flow objective, gap or residual");
                    boolean balanced=true;
                    for(int r=0;r<balance.length;r++) {
                        double magnitude=0;
                        for(int k=0;k<model.columns[r].length;k++) magnitude+=Math.abs(model.values[r][k]*x[model.columns[r][k]]);
                        if(Math.abs(balance[r])>1e-9*Math.max(1,magnitude)) {balanced=false;break;}
                    }
                    if(balanced) {
                        converged=true;
                        break;
                    }
                    double[] step=direction(model,balance,scale), delta=model.transpose(step);
                    double amount=1;
                    for(int i=0;i<d.length;i++) if(supported[i] && delta[i]<0) amount=Math.min(amount,-0.99*d[i]/delta[i]);
                    double slope=dot(balance,step);
                    if (!(slope>0) || !Double.isFinite(slope)) throw new IOException("The flow Newton descent direction failed");
                    boolean accepted=false;
                    for(int trial=0;trial<65;trial++,amount*=0.5) {
                        double change=0;
                        for(int i=0;i<d.length;i++) if(supported[i]) change-=(model.observed[i]+mu)*Math.log1p(amount*delta[i]/d[i]);
                        if(change<=-0.01*amount*slope) {add(y,amount,step);accepted=true;break;}
                    }
                    if(!accepted) throw new IOException("The flow line search failed to reduce its objective");
                }
                if(!converged) throw new IOException("Copy-number fit did not converge at the requested flow tolerance");
                double accuracy=1e-8*Math.max(1,Math.max(total,Math.abs(objective)));
                if(mu*x.length<=accuracy && gap<=accuracy) break;
                if(mu==0 || mu<1e-13) throw new IOException("Copy-number fit failed its primal/dual gap check");
                mu*=0.1;
            }
        }
        try(var table=Files.newBufferedWriter(dest.resolve("flow-support.tsv"))) {
            table.write("edge\tcan_carry_balanced_flow\n");
            for(int i=0;i<supported.length;i++) table.write(model.labels.get(i)+"\t"+supported[i]+"\n");
        }
        model.writeCopies(x,dest);
        return Map.of("optimizer","Poisson flow dual Newton", "segments",model.segments,"edges",x.length,
                "structurally_zero_edges",forced,"iterations",iterations,"barrier",mu,"objective",objective,"absolute_duality_gap",gap,
                "maximum_flow_residual",residual,"warnings",List.of());
    }
}
