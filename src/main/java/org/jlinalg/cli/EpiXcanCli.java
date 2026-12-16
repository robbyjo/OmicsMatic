/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R015. Weighted final cis expression fit with the study's EpiXcan calibration. */
final class EpiXcanCli {
    private EpiXcanCli() {}

    private static final String HELP = """
            epixcan train --samples FILE --priors FILE --start BP --end BP --max-weight X
              --lambdas L1,L2,... --out NEW
              One gene and chromosome. Supply a positive descending grid and fixed folds 1..4.
              TSV samples: sample_id, fold, response, then effect-allele dosages by variant ID.
              TSV priors: variant, position, ref, effect, prior. Use . for unmatched annotations.
              Supply the full tissue annotation maximum. Expression is standardized here.
              Perform covariate adjustment upstream. See docs/gwas-models-family.md.
              SKIP3. Restore inputs. FAIL2. Check folds, coordinates, annotation and dosages.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("train")) throw new IllegalArgumentException("Use epixcan train");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("samples","priors","start","end","max-weight","lambdas","out"));
            return VariantScoreAnalysis.execute("epixcan","train",opts,out,err,
                    (dir,m,w) -> train(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See epixcan --help.");
            return 2;
        }
    }

    private record Snp(String id, int position, String ref, String effect, double prior, double penalty) {}

    // Re-express the study's quadratic calibration in normalized coordinates.
    static double penalty(double prior, double max) {
        double a = 1.9 / 4.69250216;
        double u = Math.max(0,prior) / max;
        double t = u / (Math.sqrt(a*a + (1-2*a)*u) + a);
        return .7 + .3*(1-t)*(1-t);
    }

    private static void train(Map<String,String> opts, Path dir, Map<String,Object> m,
                              List<String> warnings) throws IOException {
        int start = positive(FollowupSupport.required(opts,"start"),"start");
        int end = positive(FollowupSupport.required(opts,"end"),"end");
        double max = number(FollowupSupport.required(opts,"max-weight"),"max-weight");
        if (end<start || max<=0) throw new IOException("Check gene interval and positive annotation maximum");
        Pin priors = input(opts,"priors"), samples = input(opts,"samples");
        var map = new HashMap<String,Snp>();
        try (var t = open(priors.path(),"variant","position","ref","effect","prior")) {
            for (var row : t) {
                String id = field(row,"variant");
                int bp = positive(field(row,"position"),"position");
                String ref = field(row,"ref"), effect = field(row,"effect"), raw = field(row,"prior");
                if (ref.equalsIgnoreCase(effect)) throw new IOException("Identical alleles at " + id);
                double v = raw.equals(".") ? Double.NaN : number(raw,"prior");
                if (v>max) throw new IOException("Prior exceeds tissue maximum for " + id);
                Snp snp = new Snp(id,bp,ref,effect,v,raw.equals(".") ? 1 : penalty(v,max));
                if (map.putIfAbsent(id,snp)!=null) throw new IOException("Duplicate variant " + id);
            }
        }

        String grid = FollowupSupport.required(opts,"lambdas");
        var raw = GlmnetInput.read(samples.path(),Map.of("family","gaussian","alpha","0.5","lambdas",grid),false,false).data();
        if (Arrays.stream(raw.folds()).max().orElseThrow()!=4) throw new IOException("Use four folds");
        if (raw.lambdas().length<2 || raw.lambdas()[raw.lambdas().length-1]<=0)
            throw new IOException("Use at least two positive descending lambdas");
        if (!map.keySet().equals(Set.of(raw.featureNames()))) throw new IOException("Supply matching dosage columns and variant IDs");
        int n = raw.y().length, outside = 0, fixed = 0, missing = 0, negative = 0;
        var keep = new ArrayList<Integer>();
        var variants = new ArrayList<Snp>();
        for (int j=0;j<raw.featureNames().length;j++) {
            Snp snp = map.get(raw.featureNames()[j]);
            if (snp.position()<start-1000000L || snp.position()>end+1000000L) { outside++; continue; }
            double sum = 0;
            for (double[] row : raw.x()) {
                if (row[j]<0 || row[j]>2) throw new IOException("Use diploid dosage in [0,2]");
                sum += row[j];
            }
            if (sum==0 || sum==2.0*n) { fixed++; continue; }
            if (Double.isNaN(snp.prior())) missing++;
            if (snp.prior()<0) negative++;
            keep.add(j);
            variants.add(snp);
        }
        if (missing==keep.size()) throw new IOException("No annotated cis variants retained");
        if (missing+negative>0) warnings.add("WARNING. Used zero prior for " + missing + " unmatched and "
                + negative + " negative cis priors. Confirm annotation coverage.");
        if (keep.size()<2) throw new IOException("Need at least two cis SNPs with mean dosage in (0,2)");
        double[][] x = new double[n][keep.size()];
        double[] y = new double[n];
        double mean = Arrays.stream(raw.y()).average().orElseThrow();
        double norm = 0;
        for (int i=0;i<n;i++) {
            y[i] = raw.y()[i]-mean;
            norm = Math.hypot(norm,y[i]);
            for (int j=0;j<keep.size();j++) x[i][j] = raw.x()[i][keep.get(j)];
        }
        double sd = norm / Math.sqrt(n-1);
        if (!Double.isFinite(sd) || sd<=0) throw new IOException("Invalid expression scale");
        for (int i=0;i<n;i++) y[i] /= sd;
        var d = new GlmnetInput(raw.sampleIds(),variants.stream().map(Snp::id).toArray(String[]::new),
                x,y,raw.folds(),raw.lambdas(),.5,"gaussian",true,true);
        fit(d,variants,dir,mean,sd,warnings);
        samples.check();
        priors.check();
        m.put("samples_sha256",samples.sha256());
        m.put("priors_sha256",priors.sha256());
        m.put("tissue_max_weight",max);
        m.put("cis_window_bp",1000000);
        m.put("outside_window",outside);
        m.put("excluded_fixed_dosages",fixed);
    }

    private static void fit(GlmnetInput d,List<Snp> variants,Path dir,double mean,double sd,
                            List<String> warnings) throws IOException {
        double[] factors = variants.stream().mapToDouble(Snp::penalty).toArray();
        int n = d.y().length, best = 0;
        double[][] held = new double[d.lambdas().length][n];
        int[] sizes = new int[4];
        for (int f=1;f<=4;f++) {
            var path = GlmnetNative.train(d,f,factors);
            for (int i=0;i<n;i++) if (d.folds()[i]==f) {
                sizes[f-1]++;
                for (int k=0;k<path.length;k++) held[k][i] = path[k].predict(d.x()[i],false);
            }
        }
        double min = Double.POSITIVE_INFINITY;
        try (var cv = output(dir,"cv.tsv","lambda","mse","se")) {
            for (int k=0;k<held.length;k++) {
                var stat = GlmnetNative.cv(d.y(),held[k],d.folds(),sizes,false);
                cv.printRecord(d.lambdas()[k],stat[0],stat[1]);
                if (stat[0]<min) { best = k; min = stat[0]; }
            }
        }
        var model = GlmnetNative.train(d,0,factors)[best];
        if (best==0 || best==held.length-1)
            warnings.add("WARNING. Selected lambda is at a grid boundary. Review cv.tsv and consider widening the grid.");
        try (var meta = output(dir,"model.tsv","lambda","intercept","expression_mean","expression_sd","nonzero");
             var weights = output(dir,"weights.tsv","variant","position","ref","effect","prior","penalty_factor","weight");
             var pred = output(dir,"predictions.tsv","sample_id","fold","standardized","held_out","fitted")) {
            int active = 0;
            for (int j=0;j<factors.length;j++) {
                Snp s = variants.get(j);
                double b = model.coefficients()[j];
                if (b!=0) active++;
                weights.printRecord(s.id(),s.position(),s.ref(),s.effect(),Double.isNaN(s.prior()) ? "." : s.prior(),factors[j],b);
            }
            if (active==0) warnings.add("WARNING. Intercept-only optimum. No cis variants selected.");
            meta.printRecord(d.lambdas()[best],model.intercept(),mean,sd,active);
            for (int i=0;i<n;i++) {
                double fitted = model.predict(d.x()[i],false);
                if (!Double.isFinite(fitted)) throw new IOException("Nonfinite fitted expression");
                pred.printRecord(d.sampleIds()[i],d.folds()[i],d.y()[i],held[best][i],fitted);
            }
        }
    }
}
