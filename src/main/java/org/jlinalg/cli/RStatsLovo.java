/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import jdistlib.T;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.LovoInput.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Leave one variant out of each binary carrier mask. Compare the unmodified mask first. */
final class RStatsLovo {
    private RStatsLovo() {}
    static final String HELP = """
            r-stats lovo --samples FILE --masks FILE --carriers FILE --out NEW
              --response COLUMN --family gaussian|binomial [--covariates age,sex] [--batch COLUMN]
              [--omission recode|exclude]   Refit each mask and each variant omission.
              Samples contain sample and model columns. Masks contain gene,mask,variant.
              Supply sample,variant pairs for all positive calls. Unlisted pairs count as noncarriers.
              recode (default) keeps every complete case. exclude removes carriers of the omitted variant.
              For R009 compare both policies. Check n, lost_carriers and status in results.tsv.
              See docs/literature/lovo.md. Restore missing files on SKIP3. Correct inputs on FAIL2.
            """;
    static final Set<String> OPTIONS=Set.of("samples","masks","carriers","response","family",
            "covariates","batch","omission","out");
    private static final int[] NONE=new int[0];

    private record Fit(String status, double beta, double se, int df) {
        Fit(String status) { this(status,Double.NaN,Double.NaN,0); }
        boolean ok() { return status.equals("OK") || status.equals("OK_REDUNDANT"); }
        double statistic() { return beta/se; }
        double logP() {
            double z=Math.abs(statistic());
            return Math.min(0,Math.log(2)+(df==0 ? Normal.cumulative(z,0,1,false,true)
                                                : T.cumulative(z,df,false,true)));
        }
    }

    private static final class Model {
        final Cohort data;
        final LovoLinear linear;
        final ComputeBackend backend;
        final double[][] covariates;
        final double[] exposure;
        final int cases;

        Model(Cohort data, boolean binary, ComputeBackend backend) throws IOException {
            this.data=data;
            this.backend=backend;
            linear=binary ? null : new LovoLinear(data);
            cases=binary ? (int)Arrays.stream(data.y()).sum() : 0;
            int len=data.x().length+(binary ? data.levels()-1 : 0);
            exposure=binary ? new double[data.size()] : null;
            if (binary && (8.0*data.size()*(6.0*(len+2)+10)>Runtime.getRuntime().maxMemory()*.85))
                throw new IOException("Binomial working matrices may exceed the heap. Check batch levels or increase -Xmx");
            covariates=Arrays.copyOf(data.x(),len);
            if (binary) for (int j=1;j<data.levels();j++) {
                double[] indicator=new double[data.size()];
                for (int i=0;i<indicator.length;i++) if (data.group()[i]==j) indicator[i]=1;
                covariates[data.x().length+j-1]=indicator;
            }
        }

        Fit fit(BitSet carriers, int[] removed, int nCases, int carrierCases) throws IOException {
            int n=data.size()-removed.length, nc=carriers.cardinality();
            if (nc==0 || nc==n) return new Fit("CONSTANT_CARRIER");
            if (linear!=null) {
                var r=linear.fit(carriers,removed);
                return new Fit(r.status(),r.beta(),r.se(),n-r.rank());
            }
            if (nCases==0 || nCases==n) return new Fit("CONSTANT_OUTCOME");
            if (carrierCases==0 || carrierCases==nc || carrierCases==nCases || nc-carrierCases==n-nCases)
                return new Fit("SEPARATED_CARRIER");
            Arrays.fill(exposure,0);
            for (int i=carriers.nextSetBit(0);i>=0;i=carriers.nextSetBit(i+1)) exposure[i]=1;
            for (int i:removed) exposure[i]=Double.NaN;
            var test=PhewasAssociation.test("response","carrier",data.y(),exposure,covariates,
                    true,false,1,backend);
            if (test.total()!=n || test.cases()!=nCases) throw new IOException("Inconsistent logistic sample");
            if (test.estimate()==null) return new Fit(test.note().toUpperCase(Locale.ROOT));
            return new Fit("OK",test.estimate().beta(),test.estimate().se(),0);
        }
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        String response=FollowupSupport.required(opts,"response"), family=FollowupSupport.required(opts,"family");
        String mode=opts.getOrDefault("omission","recode");
        if (!Set.of("gaussian","binomial").contains(family) || !Set.of("recode","exclude").contains(mode))
            throw new IOException("Choose --family gaussian or binomial and --omission recode or exclude");
        boolean binary=family.equals("binomial"), exclude=mode.equals("exclude");
        var pins=new LinkedHashMap<String,Pin>();
        var hashes=new LinkedHashMap<String,String>();
        for (var key:List.of("samples","masks","carriers")) {
            Pin p=input(opts,key);
            for (Pin other:pins.values()) if (java.nio.file.Files.isSameFile(other.path(),p.path()))
                throw new IOException("Use separate sample, mask and carrier files");
            pins.put(key,p);
            hashes.put(key,p.sha256());
        }
        var data=samples(pins.get("samples").path(),response,opts.get("covariates"),opts.get("batch"),binary);
        var panels=masks(pins.get("masks").path());
        var events=calls(pins.get("carriers").path(),data,panels);
        int missing=data.index().size()-data.size();
        meta.put("input_sha256",hashes);
        meta.put("omission",mode);
        meta.put("complete_cases",data.size());
        meta.put("excluded_incomplete",missing);
        meta.put("batch_levels",data.levels());
        meta.put("masks",panels.size());
        meta.put("variants",events.size());
        if (missing>0) warnings.add("Excluded "+missing+" incomplete samples before forming masks.");
        warnings.add("Unlisted sample and variant pairs count as noncarriers. Confirm complete callability.");
        warnings.add(exclude ? "Excluded every carrier of the omitted variant, including overlapping carriers. Check n."
                : "Kept all complete cases. Multi-variant carriers remain positive if another qualifying variant remains.");
        var counts=new TreeMap<String,Integer>();
        try (var context=BackendContext.select(BackendPolicy.CPU);
             var out=output(dir,"results.tsv","gene","mask","variant_excluded","n","carriers","lost_carriers",
                    "beta","se","statistic","p","status","log_p","df","cases","carrier_cases",
                    "variant_carriers","overlapping_carriers","delta_beta","omission")) {
            Model model=new Model(data,binary,context.backend());
            for (var panel:panels.entrySet()) write(panel.getKey(),panel.getValue(),events,model,exclude,counts,out);
        }
        for (var p:pins.values()) p.check();
        meta.put("fit_counts",counts);
        for (var entry:counts.entrySet()) if (!entry.getKey().equals("OK"))
            warnings.add(entry.getKey()+": "+entry.getValue()+" rows. "+
                    (entry.getKey().equals("OK_REDUNDANT") ? "Review redundant adjustment terms. Used numerical rank."
                    : "Estimate unavailable. Review variation, rank, separation and sample counts. Do not interpret NA as zero."));
    }

    private static void write(Mask mask, Set<String> variants, Map<String,int[]> calls, Model model,
                              boolean exclude, Map<String,Integer> counts, VariantScoreAnalysis.TableWriter out)
            throws IOException {
        BitSet all=new BitSet(), multiple=new BitSet();
        for (String v:variants) for (int i:calls.get(v)) {
            if (all.get(i)) multiple.set(i);
            all.set(i);
        }
        int full=all.cardinality();
        boolean binary=model.linear==null;
        Fit baseline=null;
        var order=new ArrayList<String>();
        order.add("ALL");
        order.addAll(variants);
        for (String v:order) {
            int[] members=v.equals("ALL") ? NONE : calls.get(v);
            BitSet current=(BitSet)all.clone();
            int overlap=0;
            for (int i:members) {
                if (multiple.get(i)) overlap++;
                if (exclude || !multiple.get(i)) current.clear(i);
            }
            int[] removed=exclude ? members : NONE;
            int n=model.data.size()-removed.length, count=current.cardinality();
            int cases=model.cases, carrierCases=0;
            if (binary) {
                for (int i:removed) cases-=(int)model.data.y()[i];
                for (int i=current.nextSetBit(0);i>=0;i=current.nextSetBit(i+1))
                    carrierCases+=(int)model.data.y()[i];
            }
            Fit fit=baseline!=null && full==count ? baseline : model.fit(current,removed,cases,carrierCases);
            if (baseline==null) baseline=fit;
            counts.merge(fit.status(),1,Integer::sum);
            boolean ok=fit.ok();
            double lp=ok ? fit.logP() : Double.NaN;
            if (ok && (!Double.isFinite(lp) || !Double.isFinite(fit.statistic())))
                throw new IOException("Nonfinite Wald statistic or log probability. Check the model and scale");
            out.printRecord(mask.gene(),mask.mask(),v,n,count,full-count,
                    ok ? fit.beta() : "NA",ok ? fit.se() : "NA",ok ? fit.statistic() : "NA",
                    ok ? Math.exp(lp) : "NA",fit.status(),ok ? lp : "NA",ok && !binary ? fit.df() : "NA",
                    binary ? cases : "NA",binary ? carrierCases : "NA",members.length,overlap,
                    ok && baseline.ok() ? fit.beta()-baseline.beta() : "NA",exclude ? "exclude" : "recode");
        }
    }
}
