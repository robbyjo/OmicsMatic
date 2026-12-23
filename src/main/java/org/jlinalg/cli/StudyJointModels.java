/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.ols.*;
import org.jlinalg.stats.JointLeadSelection;
import org.jlinalg.stats.JointLeadSelection.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.StudyJointLeads.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two Gaussian fits from a single participant table. Recompute complete cases after screening. */
final class StudyJointModels {
    private StudyJointModels() {}
    private static final String[] FIXED = "sample phenotype age sex pc1 pc2 pc3 pc4 pc5 pc6 pc7 pc8 pc9 pc10".split(" ");
    private record Estimate(double beta, double se, double t, double p) {}
    private record Fit(int n, int df, Map<Integer,Estimate> estimates) {}

    static void run(Path samples, Path dir, List<Variant> variants, Scan scan, double[][] ld,
                    List<String> warnings) throws IOException {
        var candidates = new ArrayList<>(scan.leads().values());
        candidates.sort(Comparator.comparing(i -> variants.get(i).marker()));
        var records = read(samples,variants,candidates);
        Fit initial = fit(records,candidates,candidates,warnings);
        List<Integer> retained = new ArrayList<>();
        try (var out = output(dir,"selection.tsv","variant_id","cs","beta","log10p","joint_beta","joint_se",
                "joint_t","joint_p","marginal","joint","direction","magnitude","keep")) {
            for (int i : candidates) {
                Variant v = variants.get(i);
                Estimate e = initial.estimates.get(i);
                Decision d = JointLeadSelection.select(v.beta(),v.logP(),e.beta,e.p);
                out.printRecord(v.id(),scan.assignments().get(i).cs(),v.beta(),display(v.logP()),
                        e.beta,e.se,e.t,e.p,d.marginal(),d.joint(),d.direction(),d.magnitude(),d.keep());
                if (d.keep()) retained.add(i);
            }
        }
        if (initial.estimates.values().stream().anyMatch(e -> e.p == 0))
            warnings.add("Initial P underflow. A stored zero is a numerical limit.");
        if (retained.isEmpty()) {
            fallback(dir,"NO_PASSING_LEADS",warnings);
            return;
        }
        Fit refit = fit(records,candidates,retained,warnings);
        if (refit.n != initial.n) warnings.add("Complete cases changed from " + initial.n + " to " + refit.n
                + " after removing dosage columns. Check missingness before comparing fits.");
        if (refit.estimates.values().stream().anyMatch(e -> e.p == 0))
            warnings.add("Joint P underflow. A stored zero or infinite -log10(P) is a numerical limit.");
        int changed = 0;
        for (int i : retained) {
            Variant v = variants.get(i);
            Estimate e = refit.estimates.get(i);
            if (!JointLeadSelection.select(v.beta(),v.logP(),e.beta,e.p).keep()) changed++;
        }
        if (changed > 0) warnings.add(changed + " retained leads fall outside the original criteria after refitting. "
                + "The study does not filter a second time.");
        try (var out = output(dir,"summary.tsv","status","L","samples","initial_n","initial_df","refit_n","refit_df",
                "candidates","retained","outside_after_refit")) {
            out.printRecord("REFIT",scan.effects(),records.size(),initial.n,initial.df,refit.n,refit.df,
                    candidates.size(),retained.size(),changed);
        }
        export(dir,variants,scan,ld,refit.estimates,warnings);
    }

    private static List<double[]> read(Path path, List<Variant> variants, List<Integer> candidates) throws IOException {
        List<double[]> records = new ArrayList<>();
        Set<String> samples = new HashSet<>();
        Set<String> allowed = new HashSet<>(List.of(FIXED));
        variants.forEach(v -> allowed.add(v.dosage()));
        try (var table = open(path,FIXED)) {
            var header = table.getHeaderNames();
            if (!allowed.containsAll(header)) throw new IOException("Check sample columns and variant_id@allele1 dosage labels");
            List<String> cols = new ArrayList<>(List.of(FIXED).subList(1,FIXED.length));
            for (int i : candidates) {
                String key = variants.get(i).dosage();
                if (!header.contains(key)) throw new IOException("Supply an aligned dosage column named " + key);
                cols.add(key);
            }
            for (var row : table) {
                String id = field(row,"sample");
                if (!samples.add(id) || id.equals("NA") || !id.equals(id.strip()))
                    throw new IOException("Expected a unique sample ID at row " + row.getRecordNumber());
                double[] values = new double[cols.size()];
                for (int j = 0; j < cols.size(); j++) {
                    String col = cols.get(j), raw = field(row,col);
                    values[j] = raw.equals("NA") ? Double.NaN : number(raw,col);
                    if (j >= FIXED.length-1 && (values[j]<0 || values[j]>2))
                        throw new IOException("Expected allele dosage between 0 and 2 for " + col);
                }
                records.add(values);
            }
        }
        if (records.isEmpty()) throw new IOException("No eligible participants");
        return records;
    }

    private static Fit fit(List<double[]> data, List<Integer> candidates, List<Integer> active, List<String> warnings) throws IOException {
        int covariates = FIXED.length - 2;
        int p = 1 + active.size() + covariates;
        int[] index = active.stream().mapToInt(i -> 1 + covariates + candidates.indexOf(i)).toArray();
        var complete = new ArrayList<double[]>();
        rows: for (double[] row : data) {
            for (int i=0;i<=covariates;i++) if (Double.isNaN(row[i])) continue rows;
            for (int j : index) if (Double.isNaN(row[j])) continue rows;
            complete.add(row);
        }
        if (complete.size() <= 1 + active.size()) throw new IOException("Insufficient complete cases for dosage effects");
        double[] y = new double[complete.size()], design = new double[Math.multiplyExact(y.length,p)];
        for (int i = 0; i < y.length; i++) {
            double[] row = complete.get(i);
            y[i] = row[0];
            int offset = i*p;
            design[offset++] = 1;
            for (int j : index) design[offset++] = row[j];
            System.arraycopy(row,1,design,offset,covariates);
        }
        design = independentColumns(design,y.length,p,active.size(),warnings);
        OlsResult result = Ols.fit(y,design,y.length,design.length/y.length,OlsOptions.defaults(),BackendPolicy.CPU);
        if (result.rankDeficient() || result.residualDegreesOfFreedom() <= 0)
            throw new IOException("Insufficient complete cases or collinear predictors");
        double[] beta = result.coefficients(), se = result.standardErrors();
        double[] t = result.tStatistics(), prob = result.pValues();
        Map<Integer,Estimate> estimates = new HashMap<>();
        for (int j = 1; j <= active.size(); j++) {
            if (!Double.isFinite(beta[j]) || !Double.isFinite(se[j]) || !(se[j] > 0)
                    || !Double.isFinite(t[j]) || !(prob[j] >= 0 && prob[j] <= 1))
                throw new IOException("Unestimable joint statistic. Check collinearity and residual variance");
            estimates.put(active.get(j-1),new Estimate(beta[j],se[j],t[j],prob[j]));
        }
        return new Fit(result.observations(),result.residualDegreesOfFreedom(),estimates);
    }

    // Preserve the glm predictor order. Reorthogonalization finds redundant nuisance columns
    // without forming X'X. Missingness has already been evaluated on the entire model frame.
    private static double[] independentColumns(double[] x, int n, int p, int leads,
                                                List<String> warnings) throws IOException {
        List<double[]> basis = new ArrayList<>();
        List<Integer> kept = new ArrayList<>();
        for (int j=0; j<p; j++) {
            double[] v = new double[n];
            double scale = 0;
            for (int i=0; i<n; i++) {
                v[i] = x[i*p+j];
                scale = Math.max(scale,Math.abs(v[i]));
            }
            if (scale != 0) for (int i=0; i<n; i++) v[i] /= scale;
            double initial = Math.sqrt(dot(v,v));
            for (int pass=0; pass<2; pass++) for (double[] unit : basis) {
                double projection = dot(v,unit);
                for (int i=0; i<n; i++) v[i] -= projection * unit[i];
            }
            double norm = Math.sqrt(dot(v,v));
            if (norm == 0 || norm < 1e-11 * initial) {
                if (j <= leads) throw new IOException("Redundant candidate dosage. Check LD and participant genotypes");
                warnings.add("Aliased covariate " + FIXED[j-leads+1] + " omitted from the " + leads + "-lead fit.");
                continue;
            }
            for (int i=0; i<n; i++) v[i] /= norm;
            kept.add(j);
            basis.add(v);
        }
        if (kept.size()==p) return x;
        double[] reduced = new double[n*kept.size()];
        int k = 0;
        for (int i=0; i<n; i++) for (int j : kept) reduced[k++] = x[i*p+j];
        return reduced;
    }

    private static double dot(double[] a, double[] b) {
        double d = 0;
        for (int i=0;i<a.length;i++) d += a[i]*b[i];
        return d;
    }

    private static void export(Path dir, List<Variant> vars, Scan scan, double[][] ld, Map<Integer,Estimate> refit,
                               List<String> warnings) throws IOException {
        // The source merges by MarkerName after the refit, so ties for the final LD lead
        // follow marker order. Regression coefficients stay on the original dosage leads.
        Map<Integer,Integer> ldTop = new HashMap<>();
        for (int i=0; i<vars.size(); i++) {
            var v = scan.assignments().get(i);
            Integer j = scan.leads().get(v.cs());
            if (j == null || !refit.containsKey(j) || v.pip() != scan.assignments().get(j).pip()) continue;
            Integer previous = ldTop.get(v.cs());
            if (previous == null || vars.get(i).marker().compareTo(vars.get(previous).marker()) < 0) ldTop.put(v.cs(),i);
        }
        if (ldTop.entrySet().stream().anyMatch(e -> !e.getValue().equals(scan.leads().get(e.getKey()))))
            warnings.add("Final LD and regression leads differ on a PIP tie. Verify marker collation before interpreting r².");
        try (var out = output(dir,"variants.tsv","variant_id","marker","allele0","allele1","beta","se","log10p",
                "initial_cs","cs","pip","ld_lead","r2_lead","refit_beta","refit_se","refit_p","refit_log10p")) {
            for (int i=0; i<vars.size(); i++) {
                Variant v = vars.get(i);
                var a = scan.assignments().get(i);
                Integer lead = ldTop.get(a.cs());
                Estimate e = refit.get(i);
                out.printRecord(v.id(),v.marker(),v.allele0(),v.allele1(),v.beta(),v.se(),display(v.logP()),a.cs(),
                        lead == null ? -1 : a.cs(),a.pip(),lead == null ? "NA" : vars.get(lead).id(),
                        lead == null ? "NA" : ld[i][lead]*ld[i][lead],e == null ? "NA" : e.beta,
                        e == null ? "NA" : e.se,e == null ? "NA" : e.p,e == null ? "NA" : display(-Math.log10(e.p)));
            }
        }
    }
}
