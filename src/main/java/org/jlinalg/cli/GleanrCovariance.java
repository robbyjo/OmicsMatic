/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Coupled screening, covariance construction and whitening for P244. */
final class GleanrCovariance {
    private GleanrCovariance() {}

    static final Set<String> OPTIONS=Set.of("traits","diagnostics","screen","filter","block-threshold","reciprocal","out");
    static final String HELP="""
            ldsc-tools gleanr-covariance --traits SELECTED.tsv --diagnostics diagnostics.tsv --out NEW
              [--screen ALL.tsv] [--filter bh|prepared] [--block-threshold 0.2] [--reciprocal true]
              Supply ordered trait and sample_sd (SD of munged Z scores), plus complete fitted
              rg-batch diagnostics with trait1, trait2, status, gcov_intercept, gcov_intercept_se.
              Default BH and 1.96 filters run before subsetting. Supply the original trait screen
              for a larger testing universe. Use prepared only for prefiltered estimates.
              Outputs include scaled.tsv, blocked.tsv, adjusted.tsv and whitener.tsv.
              Use --reciprocal true only for separate directional fits. Inspect screening.tsv and WARNINGS.md. See docs/literature/ldsc-gleanr.md.
            """;
    private record Estimate(int left, int right, double value, double se, double p) {}

    private static List<String> roster(Path file, List<Double> sd) throws IOException {
        var ids=new LinkedHashSet<String>();
        try (var table=PhmTables.open(file,sd==null ? new String[]{"trait"} : new String[]{"trait","sample_sd"})) {
            for (var row:table) {
                String id=PhmTables.field(row,"trait");
                if (!id.equals(id.strip()) || id.equals("trait") || !ids.add(id))
                    throw new IOException("Check for duplicate, padded or reserved trait names");
                if (sd!=null) {
                    double s=PhmTables.number(row,"sample_sd");
                    if (!(s>0)) throw new IOException("Each sample_sd must be positive");
                    sd.add(s);
                }
            }
        }
        if (ids.size()<2 || ids.size()>512) throw new IOException("Supply 2 to 512 traits in each roster");
        return List.copyOf(ids);
    }

    private static List<Estimate> pairs(Path file, List<String> names, boolean reciprocal) throws IOException {
        int n=names.size(), expected=n*(n-1)/2;
        var index=new HashMap<String,Integer>();
        for (int i=0;i<n;i++) index.put(names.get(i),i);
        var seen=new Estimate[n][n];
        var rows=new ArrayList<Estimate>();
        int count=0;
        try (var table=PhmTables.open(file,"trait1","trait2","status","gcov_intercept","gcov_intercept_se")) {
            for (var row:table) {
                if (!"OK".equals(PhmTables.field(row,"status")))
                    throw new IOException("Non-OK pair at row "+row.getRecordNumber()+". Resolve the upstream fit first");
                Integer i=index.get(PhmTables.field(row,"trait1")), j=index.get(PhmTables.field(row,"trait2"));
                if (i==null || j==null || i.equals(j)) throw new IOException("Unknown trait or self pair at row "+row.getRecordNumber());
                double v=PhmTables.number(row,"gcov_intercept"), se=PhmTables.number(row,"gcov_intercept_se");
                if (se<0) throw new IOException("Negative gcov_intercept_se at row "+row.getRecordNumber());
                Estimate reverse=seen[j][i];
                if (seen[i][j]!=null || (reverse!=null && !reciprocal))
                    throw new IOException("Duplicate or undeclared reciprocal pair at row "+row.getRecordNumber());
                if (reverse==null) count++;
                double p=se==0 ? (v==0 ? Double.NaN : 0) : 2*jdistlib.Normal.cumulative(Math.abs(v/se),0,1,false,false);
                if (se>0 && !(p>=0 && p<=1)) throw new IOException("Invalid normal probability at row "+row.getRecordNumber());
                rows.add(seen[i][j]=new Estimate(i,j,v,se,p));
            }
        }
        if (count!=expected) throw new IOException("Incomplete screen. Require all "+expected+" distinct pairs, received "+count);
        return rows;
    }

    private static double[] adjustedP(List<Estimate> rows) {
        double[] q=new double[rows.size()];
        Arrays.fill(q,1);
        var order=new ArrayList<Integer>();
        for (int i=0;i<rows.size();i++) if (Double.isFinite(rows.get(i).p)) order.add(i);
        order.sort(Comparator.comparingDouble(i->rows.get(i).p));
        double bound=1;
        for (int i=order.size()-1;i>=0;i--) {
            int pos=order.get(i);
            bound=Math.min(bound,((double)order.size()/(i+1))*rows.get(pos).p);
            q[pos]=bound;
        }
        return q;
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws IOException {
        boolean prepared=switch (opts.getOrDefault("filter","bh")) {
            case "prepared" -> true;
            case "bh" -> false;
            default -> throw new IOException("Choose --filter bh or prepared");
        };
        boolean reciprocal=PhmTables.flag(opts,"reciprocal",false);
        double threshold=PhmTables.number(opts.getOrDefault("block-threshold","0.2"),"block-threshold");
        if (threshold<0 || threshold>1) throw new IOException("Choose --block-threshold between 0 and 1");
        var panel=PhmTables.input(opts,"traits");
        var diagnostics=PhmTables.input(opts,"diagnostics");
        var all=opts.containsKey("screen") ? PhmTables.input(opts,"screen") : null;
        var deviations=new ArrayList<Double>();
        List<String> names=roster(panel.path(),deviations), screen=all==null ? names : roster(all.path(),null);
        int n=names.size();
        if (!screen.containsAll(names)) throw new IOException("Every selected trait must be in the full screen");
        if (prepared) warnings.add("Prepared estimates. No intercept filtering performed. Verify the upstream testing family and selection.");
        else if (screen.size()==n) warnings.add("BH uses only the supplied panel. If screening preceded selection, supply --screen and all original diagnostics.");
        List<Estimate> rows=pairs(diagnostics.path(),screen,reciprocal);
        int tests=screen.size()*(screen.size()-1)/2;
        if (rows.size()>tests) warnings.add("Directional estimates counted as separate rows. Confirm the original testing family.");
        double[] q=adjustedP(rows);
        var selected=new HashMap<String,Integer>();
        for (int i=0;i<n;i++) selected.put(names.get(i),i);
        double[][] c=new double[n][n], se=new double[n][n];
        boolean[][] supplied=new boolean[n][n];
        int zeroErrors=0, undefined=0, asymmetric=0;
        for (int i=0;i<n;i++) c[i][i]=1;
        try (var audit=output(out,"screening.tsv","trait1","trait2","gcov_intercept","gcov_intercept_se",
                "two_sided_p","bh_q","filter","in_panel","filtered_intercept")) {
            for (int k=0;k<rows.size();k++) {
                Estimate r=rows.get(k);
                String a=screen.get(r.left), b=screen.get(r.right);
                boolean included=selected.containsKey(a) && selected.containsKey(b);
                if (r.se==0) zeroErrors++;
                if (Double.isNaN(r.p)) undefined++;
                // The archived R filter executes the 1.96 interval check after BH.
                String decision=prepared ? "PREPARED" : q[k]>0.05 ? "BH" :
                        r.value-1.96*r.se<0 && r.value+1.96*r.se>0 ? "INTERVAL" : "PASS";
                double v=prepared || decision.equals("PASS") ? r.value : 0;
                audit.printRecord(a,b,r.value,r.se,prepared || Double.isNaN(r.p) ? "NA" : r.p,
                        prepared ? "NA" : q[k],decision,included,v);
                if (included) {
                    int i=selected.get(a), j=selected.get(b);
                    supplied[i][j]=true;
                    c[i][j]=v;
                    se[i][j]=r.se;
                    if (!supplied[j][i]) {
                        c[j][i]=v;
                        se[j][i]=r.se;
                    } else if (v!=c[j][i] || r.se!=se[j][i]) asymmetric++;
                }
            }
        }
        if (asymmetric>0) warnings.add("DIRECTIONAL DIFFERENCES. "+asymmetric+" selected pairs disagree after filtering. "
                +"Inspect both entries. Clustering uses the lower triangle, shrinkage uses both, whitening uses the upper triangle.");
        if (zeroErrors>0) warnings.add(zeroErrors+" zero standard errors. Verify precision before interpreting uncertainty."
                +(prepared ? "" : " Excluded "+undefined+" undefined 0/0 statistics from BH and assigned q=1."));
        var fit=GleanrOverlap.fit(c,se,deviations.stream().mapToDouble(x->x).toArray(),threshold);
        if (fit.coerced()>0) warnings.add("SOURCE SIGN CHANGE. "+fit.coerced()+" out-of-range intercept pairs set to signed 0.98. "
                +fit.flipped()+" other negative matrix entries became positive under the archived R rule. Inspect screening.tsv and filtered.tsv before using the matrices.");
        if (Arrays.stream(se).flatMapToDouble(Arrays::stream).anyMatch(x->x>1))
            warnings.add("The source reader replaces standard errors above one with 0.98. Check the fitted input errors.");
        if (fit.retained()==0) warnings.add("No nonzero within-block pairs. Identity returned without estimating gamma. Check SDs, filtering and block threshold.");
        matrix(out,"filtered.tsv",names,c);
        matrix(out,"scaled.tsv",names,fit.scaled());
        matrix(out,"blocked.tsv",names,fit.blocked());
        matrix(out,"adjusted.tsv",names,fit.adjusted());
        matrix(out,"whitening-input.tsv",names,fit.whiteningInput());
        matrix(out,"whitener.tsv",names,fit.whitener());
        try (var groups=output(out,"blocks.tsv","trait","sample_sd","group")) {
            for (int i=0;i<n;i++) groups.printRecord(names.get(i),deviations.get(i),fit.groups()[i]);
        }
        try (var summary=output(out,"summary.tsv","screen_traits","screen_pairs","input_rows","bh_tests","traits","pairs",
                "block_threshold","retained_pairs","gamma","minimum_eigenvalue","max_whitening_error","coerced_pairs","flipped_entries","asymmetric_pairs")) {
            summary.printRecord(screen.size(),tests,rows.size(),prepared ? "NA" : rows.size()-undefined,n,n*(n-1)/2,threshold,
                    fit.retained(),fit.retained()==0 ? "NA" : fit.gamma(),fit.minEigenvalue(),fit.residual(),fit.coerced(),fit.flipped(),asymmetric);
        }
        panel.check();
        diagnostics.check();
        if (all!=null) { all.check(); manifest.put("screen_sha256",all.sha256()); }
        manifest.put("traits_sha256",panel.sha256());
        manifest.put("diagnostics_sha256",diagnostics.sha256());
        manifest.put("traits_in_column_order",names);
        manifest.put("filter",prepared ? "prepared" : "BH 0.05 then 1.96 interval");
        manifest.put("block_threshold",threshold);
        manifest.put("reciprocal",reciprocal);
        manifest.put("source","aomdahl/gleanr_workflow bbda8297ed2e26d11cbdb71ade1641f3989cbf31");
    }

    private static void matrix(Path out, String file, List<String> names, double[][] values) throws IOException {
        var header=new ArrayList<>(names);
        header.add(0,"trait");
        try (var table=output(out,file,header.toArray(String[]::new))) {
            for (int i=0;i<names.size();i++) {
                Object[] row=new Object[names.size()+1];
                row[0]=names.get(i);
                for (int j=0;j<names.size();j++) row[j+1]=values[i][j];
                table.printRecord(row);
            }
        }
    }
}
