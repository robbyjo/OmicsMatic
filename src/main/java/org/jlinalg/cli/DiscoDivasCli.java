/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P205. Interpolate precomputed scores from aligned cohort medians and individual PCs. */
final class DiscoDivasCli {
    private DiscoDivasCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    discodivas combine --medians MED.tsv --pcs PCS.tsv --scores PRS.tsv --out NEW
                      [--shrinkage 1,0.9,1,1] [--mode adjusted|raw-formula]
                    Medians: POP PC1 ... PCk (at least two rows). Individual PCs: IID PC1 ... PCk.
                    Use k >= 5 and the same axes. Scores: IID and one column per POP, matched by name.
                    Tab-separated files. Provide shrinkage multipliers in median row order.
                    Default adjusted mode fits each score on PCs and scales residuals within matched rows.
                    WARNING: raw-formula differs from the unadjusted R script on data.table 1.18.6.1.
                    Scores are research summaries. Check coefficients, overlap and WARNINGS.md before use.
                    SKIP3 missing input. FAIL2 invalid inputs, undefined weights or unstable fit.
                    See docs/literature/discodivas.md for the comparison and excluded cases.""");
            return 0;
        }
        try {
            if (!"combine".equals(args[0])) throw new IOException("Select combine");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("medians","pcs","scores","out","mode","shrinkage"));
            return VariantScoreAnalysis.execute("discodivas","combine",opts,out,err,
                    (dir,manifest,warnings)->combine(opts,dir,manifest,warnings));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See discodivas --help.");
            return 2;
        }
    }

    record Matrix(List<String> names, LinkedHashMap<String,double[]> rows) {}

    private static Matrix read(Pin file,String key,List<String> expected,boolean scores) throws IOException {
        var rows=new LinkedHashMap<String,double[]>();
        try (var table=open(file.path(),key)) {
            var head=table.getHeaderNames();
            var cols=head.subList(1,head.size());
            if (!head.get(0).equals(key)) throw new IOException("First column must be "+key);
            if (scores) {
                if (cols.size()!=expected.size() || !cols.containsAll(expected))
                    throw new IOException("Use exactly one score column for every POP");
                cols=expected;
            } else {
                if (cols.size()<5) throw new IOException("Use at least five PC columns");
                for (int j=0;j<cols.size();j++) if (!cols.get(j).equals("PC"+(j+1)))
                    throw new IOException("Order columns PC1 through PCk without gaps");
                if (expected!=null && !cols.equals(expected)) throw new IOException("Match PC columns exactly");
            }
            for (var row:table) {
                String id=field(row,key);
                if (id.chars().anyMatch(Character::isISOControl) || !id.equals(id.strip()) ||
                        key.equals("POP") && id.equals("IID")) throw new IOException("Invalid "+key+" at row "+row.getRecordNumber());
                double[] v=new double[cols.size()];
                for (int j=0;j<v.length;j++) v[j]=number(field(row,cols.get(j)),cols.get(j));
                if (rows.putIfAbsent(id,v)!=null) throw new IOException("Duplicate "+key+" at row "+row.getRecordNumber());
            }
            if (rows.isEmpty()) throw new IOException("No data rows in "+file.path());
            return new Matrix(List.copyOf(cols),rows);
        }
    }

    private static double distance(double[] a,double[] b) throws IOException {
        double value=0;
        for (int j=0;j<a.length;j++) {
            double d=a[j]-b[j];
            value+=d*d;
        }
        if (!Double.isFinite(value)) throw new IOException("Check PC scale. Euclidean distance overflow");
        return Math.sqrt(value);
    }

    static double[] shrink(double[][] medians) throws IOException {
        int n=medians.length;
        if (n<2) throw new IOException("Provide at least two fine-tuning cohorts");
        double[][] d=new double[n][n];
        for (int i=0;i<n;i++) for (int j=0;j<i;j++) d[i][j]=d[j][i]=distance(medians[i],medians[j]);
        var matrix=new Array2DRowRealMatrix(d,false);
        double norm=matrix.getNorm();
        if (!(norm>0) || !Double.isFinite(norm)) throw new IOException("Check cohort distances and PC scale");
        var solver=new LUDecomposition(matrix,Math.max(Double.MIN_NORMAL,Math.ulp(norm)*n)).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Singular distance matrix. Check for repeated cohort medians");
        var inverse=solver.getInverse();
        if (!(inverse.getNorm()*norm<1e14)) throw new IOException("Ill-conditioned distances. Check cohort medians");
        double[] ones=new double[n];
        Arrays.fill(ones,1);
        return inverse.operate(ones);
    }

    static double[] coefficients(double[] x,double[][] medians,double[] d,double[] scale) throws IOException {
        double[] weights=new double[d.length];
        double sum=0,total=0;
        for (int i=0;i<weights.length;i++) {
            double dist=distance(x,medians[i]);
            if (dist==0) throw new IOException("An individual exactly matches a cohort median. The distance formula divides by zero");
            weights[i]=d[i]*scale[i]/dist;
            sum+=weights[i];
            total+=Math.abs(weights[i]);
        }
        if (!Double.isFinite(total) || Math.abs(sum)<=1e-14*total)
            throw new IOException("Undefined weight sum. Check shrinkage values and PCA coordinates");
        for (int i=0;i<weights.length;i++) weights[i]/=sum;
        return weights;
    }

    // Center and scale columns for QR. An intercept gives the same fitted subspace.
    static void adjust(double[][] pc,double[][] scores) throws IOException {
        int n=pc.length,k=pc[0].length;
        if (n<=k+1) throw new IOException("Adjustment needs more than k+1 matched individuals");
        double[][] design=new double[n][k+1];
        for (double[] row:design) row[0]=1;
        for (int j=0;j<k;j++) {
            double center=0;
            for (double[] row:pc) center+=row[j]/n;
            double max=0;
            for (int i=0;i<n;i++) max=Math.max(max,Math.abs(design[i][j+1]=pc[i][j]-center));
            if (!(max>0) || !Double.isFinite(max)) throw new IOException("Check constant PCs and scale");
            for (double[] row:design) row[j+1]/=max;
        }
        var matrix=new Array2DRowRealMatrix(design,false);
        var solver=new QRDecomposition(matrix,1e-10*Math.sqrt(n)).getSolver();
        if (!solver.isNonSingular()) throw new IOException("Adjustment needs linearly independent PCs");
        for (int j=0;j<scores[0].length;j++) {
            double[] y=new double[n];
            for (int i=0;i<n;i++) y[i]=scores[i][j];
            var response=new ArrayRealVector(y,false);
            var residual=response.subtract(matrix.operate(solver.solve(response)));
            double mean=0;
            for (int i=0;i<n;i++) mean+=residual.getEntry(i)/n;
            residual.mapSubtractToSelf(mean);
            double norm=residual.getNorm();
            if (!Double.isFinite(norm) || norm<=1e-12*response.getNorm())
                throw new IOException("Insufficient residual variation. Check constant or perfectly predicted scores");
            double sd=norm/Math.sqrt(n-1);
            for (int i=0;i<n;i++) scores[i][j]=residual.getEntry(i)/sd;
        }
    }

    private static void combine(Map<String,String> opts,Path dir,Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        String mode=opts.getOrDefault("mode","adjusted");
        if (!mode.equals("adjusted") && !mode.equals("raw-formula"))
            throw new IOException("Select adjusted or raw-formula");
        Pin med=input(opts,"medians"), pcs=input(opts,"pcs"), prs=input(opts,"scores");
        var reference=read(med,"POP",null,false);
        var groups=List.copyOf(reference.rows.keySet());
        var coordinates=read(pcs,"IID",reference.names,false);
        var scores=read(prs,"IID",groups,true);
        int n=groups.size();
        double[][] centers=reference.rows.values().toArray(double[][]::new);
        double[] d=shrink(centers),scale=new double[n];
        Arrays.fill(scale,1);
        if (opts.containsKey("shrinkage")) {
            String[] values=opts.get("shrinkage").split(",",-1);
            if (values.length!=n) throw new IOException("Supply one shrinkage multiplier per cohort in median row order");
            for (int j=0;j<n;j++) {
                scale[j]=number(values[j],"shrinkage multiplier");
                if (scale[j]<0) throw new IOException("Use nonnegative shrinkage multipliers");
            }
        }
        var ids=new ArrayList<String>();
        for (String id:coordinates.rows.keySet()) if (scores.rows.containsKey(id)) ids.add(id);
        int matched=ids.size(),p=coordinates.rows.size(),s=scores.rows.size();
        if (matched==0) throw new IOException("No overlapping IID values. Check sample identifiers");
        if (matched!=p || matched!=s) warnings.add("Scored "+matched+" matched IDs. Excluded "+(p-matched)+
                " PC-only and "+(s-matched)+" score-only IDs. Check overlap.tsv.");
        if (matched<.4*Math.min(p,s)) warnings.add("Under 40% overlap. Verify ID formatting before using scores.");
        double[][] x=new double[matched][],y=new double[matched][];
        for (int i=0;i<matched;i++) {
            x[i]=coordinates.rows.get(ids.get(i));
            y[i]=scores.rows.get(ids.get(i));
        }
        if (mode.equals("adjusted")) adjust(x,y);
        else warnings.add("RAW FORMULA. The original unadjusted R path returned constant scores with data.table 1.18.6.1. "+
                "This mode multiplies the supplied raw scores by their coefficients. Do not claim equivalence to that path.");
        try (var factors=output(dir,"shrinkage.tsv","POP","distance_factor","multiplier");
             var overlap=output(dir,"overlap.tsv","IID","status")) {
            for (int j=0;j<n;j++) factors.printRecord(groups.get(j),d[j],scale[j]);
            for (String id:coordinates.rows.keySet()) overlap.printRecord(id,scores.rows.containsKey(id)?"matched":"pcs_only");
            for (String id:scores.rows.keySet()) if (!coordinates.rows.containsKey(id)) overlap.printRecord(id,"scores_only");
        }
        String[] header=new String[n+1];
        header[0]="IID";
        for (int j=0;j<n;j++) header[j+1]=groups.get(j)+".a";
        int negative=0;
        try (var result=output(dir,"scores.tsv","IID","PRS");
             var coef=output(dir,"coefficients.tsv",header)) {
            for (int i=0;i<matched;i++) {
                double[] a=coefficients(x[i],centers,d,scale);
                Object[] row=new Object[n+1];
                row[0]=ids.get(i);
                double value=0;
                for (int j=0;j<n;j++) {
                    row[j+1]=a[j];
                    if (a[j]<0) negative++;
                    value+=a[j]*y[i][j];
                }
                if (!Double.isFinite(value)) throw new IOException("Nonfinite score. Check input scales");
                result.printRecord(ids.get(i),value);
                coef.printRecord(row);
            }
        }
        if (negative>0) warnings.add("Retained "+negative+" negative interpolation coefficients. Check extrapolation in coefficients.tsv.");
        warnings.add("Verify consistent PC projection and comparable input scores. Research use only. These values are not clinical probabilities.");
        med.check();pcs.check();prs.check();
        manifest.put("input_sha256",Map.of("medians",med.sha256(),"pcs",pcs.sha256(),"scores",prs.sha256()));
        manifest.put("mode",mode);manifest.put("cohorts",groups);manifest.put("pc_count",reference.names.size());
        manifest.put("matched",matched);manifest.put("negative_coefficients",negative);
    }
}
