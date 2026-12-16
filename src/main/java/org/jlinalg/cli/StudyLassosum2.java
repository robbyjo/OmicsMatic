/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Sparse, signed-LD coordinate descent. Grid semantics follow bigsnpr 1.12.21. */
final class StudyLassosum2 {
    private StudyLassosum2() {}

    private record Summary(String id, double beta, double scale, double n) {}
    private record Fit(double[] coefficients, int iterations, int active, String status) {}

    // The diagonal is implicit in the updates. Keep only off-diagonal neighbors.
    private static final class Column {
        int size;
        int[] index = new int[4];
        double[] value = new double[4];
        void append(int j, double r) {
            if (size == index.length) {
                index = Arrays.copyOf(index, size*2);
                value = Arrays.copyOf(value, size*2);
            }
            index[size]=j;
            value[size++]=r;
        }
    }

    private static Column[] readLd(Path path, Map<String,Integer> ids) throws IOException {
        int m = ids.size();
        var ld = new Column[m];
        boolean[] diagonal = new boolean[m];
        Arrays.setAll(ld, i -> new Column());
        try (var input = open(path,"variant1","variant2","r")) {
            for (var row : input) {
                Integer i=ids.get(field(row,"variant1")), j=ids.get(field(row,"variant2"));
                if (i==null || j==null) throw new IOException("Unknown LD variant at record "+row.getRecordNumber());
                double r=number(field(row,"r"),"signed correlation");
                if (Math.abs(r)>1) throw new IOException("Use signed LD correlations in [-1,1]");
                if (i.equals(j)) {
                    if (diagonal[i] || r!=1) throw new IOException("Supply one unit diagonal per variant");
                    diagonal[i]=true;
                } else {
                    ld[i].append(j,r);
                    ld[j].append(i,r);
                }
            }
        }
        int[] seen = new int[m];
        for (int i=0; i<m; i++) {
            if (!diagonal[i]) throw new IOException("Missing LD diagonal for summary row "+(i+1));
            for (int k=0; k<ld[i].size; k++) {
                int j=ld[i].index[k];
                if (seen[j]==i+1) throw new IOException("Repeated LD pair. Supply only one triangle");
                seen[j]=i+1;
            }
        }
        return ld;
    }

    private static Fit fit(Column[] ld, double[] y, double[] penalty, double lambda, double delta,
                           int maximum, int dfmax, double tolerance) {
        int m=y.length, active=0;
        double[] b = new double[m], product = new double[m];
        double sum=0;
        for (double v : y) sum+=v*v;
        for (int iter=1; iter<=maximum; iter++) {
            active=0;
            double change=0, square=0;
            for (int j=0; j<m; j++) {
                double residual=y[j]-(product[j]-b[j]);
                double mag=Math.max(0, Math.abs(residual)-penalty[j]*lambda);
                double next=mag==0 ? 0 : Math.copySign(mag/(1+penalty[j]*delta),residual);
                square+=next*next;
                if (next!=0) active++;
                double step=next-b[j];
                if (step==0) continue;
                b[j]=next;
                change=Math.max(change,Math.abs(step));
                product[j]+=step;
                Column col=ld[j];
                for (int k=0; k<col.size; k++) product[col.index[k]]+=step*col.value[k];
            }
            if (!Double.isFinite(square) || square>2*sum) return new Fit(null,iter,active,"diverged");
            if (change<=tolerance) return new Fit(b,iter,active,"converged");
            if (active>dfmax) return new Fit(b,iter,active,"dfmax");
        }
        // The reference exposes the loop counter plus one even on exhaustion.
        return new Fit(b,maximum+1,active,"maxiter");
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var pin=input(opts,"ld");
        var deltas=new LinkedHashSet<Double>();
        for (String d : opts.getOrDefault("delta","0.001,0.01,0.1,1").split(",",-1)) {
            double x=number(d,"delta");
            if (x<=0 || !deltas.add(x)) throw new IOException("Use distinct positive --delta values");
        }
        double ratio=number(opts.getOrDefault("lambda-min-ratio","0.01"),"lambda-min-ratio");
        double tol=number(opts.getOrDefault("tol","0.00001"),"tol");
        int count=positive(opts.getOrDefault("nlambda","30"),"nlambda");
        int maximum=positive(opts.getOrDefault("maxiter","1000"),"maxiter");
        int dfmax=positive(opts.getOrDefault("dfmax","200000"),"dfmax");
        if (ratio<=0 || ratio>=1 || tol<=0 || maximum==Integer.MAX_VALUE || (long)count*deltas.size()>=Integer.MAX_VALUE)
            throw new IOException("Check grid size, 0 < lambda-min-ratio < 1 and tol > 0");
        var rows=new ArrayList<Summary>();
        var ids=new HashMap<String,Integer>();
        double largest=0;
        try (var in=open(path,"variant","beta","beta_se","n_eff")) {
            for (var row: in) {
                String id=field(row,"variant");
                if (id.matches("(?s).*[\\t\\r\\n].*") || ids.put(id,rows.size())!=null)
                    throw new IOException("Use unique single-line variant identifiers");
                double b=number(field(row,"beta"),"beta");
                double se=number(field(row,"beta_se"),"beta_se");
                double n=number(field(row,"n_eff"),"n_eff");
                double scale=Math.sqrt(n*se*se+b*b);
                if (n<=0 || se<=0 || !(scale>0) || !Double.isFinite(scale))
                    throw new IOException("Check effect scale, positive beta_se and n_eff for "+id);
                largest=Math.max(largest,n);
                rows.add(new Summary(id,b,scale,n));
            }
        }
        int m=rows.size();
        if (m==0) throw new IOException("No summary statistics");
        Column[] ld=readLd(pin.path(),ids);
        pin.check();
        double[] y=new double[m], pf=new double[m];
        double start=0;
        for (int j=0;j<m;j++) {
            Summary s=rows.get(j);
            y[j]=s.beta/s.scale;
            pf[j]=Math.sqrt(largest/s.n);
            if (!Double.isFinite(pf[j])) throw new IOException("Invalid effective sample size ratio");
            start=Math.max(start,Math.abs(y[j]/pf[j]));
        }
        if (!(start>0) || start*ratio==0) throw new IOException("No positive lambda grid. Check effects and ratio");
        int model=0, valid=0;
        var counts=new TreeMap<String,Integer>();
        try (var grid=Files.newBufferedWriter(dir.resolve("grid.tsv"));
             var estimates=Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            grid.write("model\tlambda\tdelta\tnum_iter\tsparsity\tstatus\n");
            estimates.write("model\tvariant\tweight\tstatus\n");
            for (double d:deltas) {
                for (int i=1;i<=count;i++) {
                    double lambda=i==count ? start*ratio : Math.exp(Math.log(start)+Math.log(ratio)*i/count);
                    Fit fit=fit(ld,y,pf,lambda,d,maximum,dfmax,tol);
                    boolean converged=fit.status.equals("converged");
                    if (converged) valid++;
                    counts.merge(fit.status,1,Integer::sum);
                    String sparsity=fit.coefficients==null ? "NA" : Double.toString((m-fit.active)/(double)m);
                    grid.write(++model+"\t"+lambda+"\t"+d+"\t"+fit.iterations+"\t"+sparsity+"\t"+fit.status+"\n");
                    for (int j=0;j<m;j++) {
                        Summary s=rows.get(j);
                        String value="NA";
                        if (fit.coefficients!=null) {
                            double w=fit.coefficients[j]*s.scale;
                            if (!Double.isFinite(w)) throw new IOException("Overflow in weight for "+s.id);
                            value=Double.toString(w);
                        }
                        estimates.write(model+"\t"+s.id+"\t"+value+"\t"+fit.status+"\n");
                    }
                }
            }
        }
        manifest.put("ld_sha256",pin.sha256());
        manifest.put("grid_status",counts);
        manifest.put("variants",m);
        if (valid==0) throw new IOException("No converged grid point. Check signed LD and sample sizes, raise maxiter or adjust penalties");
        if (valid<model) warnings.add("Use only converged rows. Diverged fits have NA weights. dfmax and maxiter retain the reference's last iterate. "+counts);
        warnings.add("Check effect allele alignment and LD population before scoring. Omitted pairs are zero. Select the model in separate validation data.");
    }
}
