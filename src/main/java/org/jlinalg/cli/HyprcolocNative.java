/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Independent-trait rapid branch of Foley and Staley's HyPrColoc 1.0. */
final class HyprcolocNative {
    static final String HELP = """
            hyprcoloc coloc --betas B.tsv[.gz] --ses SE.tsv[.gz] --out NEW
              Both matrices: variant then identically ordered trait names, identical variant rows.
              [--binary-traits NAME,NAME] [--prior-1 0.0001] [--prior-2 0.98]
              [--uniform-priors false] [--branch-bound true] [--reg-threshold P] [--align-threshold P]
              Independent summary estimates. One causal variant per trait. Beta and SE on the same
              scale. For binary traits use log-odds effects. The R adapter supports correlated traits.
              Default regional-first clustering. Set --branch-bound false to score the full trait set.
              Outputs results.tsv (unrounded) and snp-scores.tsv (conditional variant probabilities).
            """;
    static final Set<String> OPTIONS = Set.of("betas","ses","out","binary-traits","prior-1","prior-2",
            "uniform-priors","branch-bound","reg-threshold","align-threshold");
    private HyprcolocNative() {}

    record Input(List<String> traits, List<String> variants, double[][] labf) {}
    record Settings(double prior1, double prior2, boolean uniform, boolean partition,
                    double regionalThreshold, double alignmentThreshold) {}
    record Evidence(double regional, double alignment, int lead, int regionalDrop,
                    int alignmentDrop, double[] scores) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("hyprcoloc","coloc",options,out,err,
                    (dir,manifest,warnings) -> {
                        Path betas = Path.of(FollowupSupport.required(options,"betas"));
                        Path ses = Path.of(FollowupSupport.required(options,"ses"));
                        Settings settings = settings(options);
                        Input input = read(betas,ses,options.get("binary-traits"));
                        write(dir,input,settings,manifest);
                        manifest.put("betas_sha256",FollowupSupport.hash(betas));
                        manifest.put("ses_sha256",FollowupSupport.hash(ses));
                        manifest.put("binary_traits",options.getOrDefault("binary-traits",""));
                        manifest.put("prior_1",settings.prior1);
                        manifest.put("prior_2",settings.prior2);
                        manifest.put("uniform_priors",settings.uniform);
                        manifest.put("branch_bound",settings.partition);
                        manifest.put("reg_threshold",settings.regionalThreshold);
                        manifest.put("align_threshold",settings.alignmentThreshold);
                        manifest.put("independent_traits",true);
                        warnings.add("The rapid model assumes independent trait estimates and one causal variant per trait. For correlated estimates supply the required matrices to fit-original.");
                    });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See hyprcoloc coloc --help.");
            return 2;
        }
    }

    private static Settings settings(Map<String,String> options) {
        double p1=FollowupSupport.number(options,"prior-1",0.0001);
        double p2=FollowupSupport.number(options,"prior-2",0.98);
        boolean uniform=FollowupSupport.bool(options,"uniform-priors",false);
        boolean partition=FollowupSupport.bool(options,"branch-bound",true);
        double reg=FollowupSupport.number(options,"reg-threshold",uniform ? 0.7 : 0.5);
        double align=FollowupSupport.number(options,"align-threshold",uniform ? 0.7 : 0.5);
        if (!(p1>0 && p1<1 && p2>=0 && p2<1))
            throw new IllegalArgumentException("Require prior-1 in (0,1) and prior-2 in [0,1)");
        double minimum=partition ? (uniform ? 0.6 : 0.5) : 0;
        if (!(reg>=minimum && reg<=1 && align>=minimum && align<=1))
            throw new IllegalArgumentException("Thresholds for these settings must lie between "+minimum+" and 1");
        return new Settings(p1,p2,uniform,partition,reg,align);
    }

    static Input read(Path betaFile,Path seFile,String binaryNames) throws IOException {
        try (var betas=IntogenTables.reader(betaFile); var ses=IntogenTables.reader(seFile)) {
            String header=betas.readLine();
            if (header==null || !header.equals(ses.readLine())) throw new IOException("Different or missing matrix headers");
            var columns=Arrays.asList(header.split("\\t",-1));
            if (columns.size()<3 || !columns.get(0).equals("variant") || columns.stream().anyMatch(String::isBlank)
                    || new HashSet<>(columns).size()!=columns.size())
                throw new IOException("Require variant and at least two distinct, nonempty trait names");
            List<String> traits=List.copyOf(columns.subList(1,columns.size()));
            var binary=new HashSet<String>();
            if (binaryNames!=null) for (String name:binaryNames.split(",",-1)) {
                if (!traits.contains(name) || !binary.add(name)) throw new IOException("Unknown or repeated binary trait: "+name);
            }
            double[] widths=traits.stream().mapToDouble(t->binary.contains(t) ? 0.2 : 0.15).toArray();
            List<String> variants=new ArrayList<>();
            Set<String> seen=new HashSet<>();
            List<double[]> data=new ArrayList<>();
            String row;
            while ((row=betas.readLine())!=null) {
                String other=ses.readLine();
                String[] b=row.split("\\t",-1), s=other==null ? new String[0] : other.split("\\t",-1);
                if (b.length!=columns.size() || s.length!=b.length || !b[0].equals(s[0]) || b[0].isBlank() || !seen.add(b[0]))
                    throw new IOException("Unaligned, duplicate, blank or incomplete variant at data row "+(data.size()+1));
                variants.add(b[0]);
                double[] values=new double[traits.size()];
                for (int j=0;j<values.length;j++) {
                    try {
                        double beta=Double.parseDouble(b[j+1]), se=Double.parseDouble(s[j+1]);
                        double z=beta/se, w=widths[j]/se;
                        double w2=1/(1+w*w);
                        values[j]=0.5*(Math.log(w2)+(z*z)*(1-w2));
                        if (!(Double.isFinite(beta) && Double.isFinite(se) && se>0 && Double.isFinite(values[j])))
                            throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Require finite beta and positive finite SE yielding a finite log Bayes factor, variant "+b[0]+", trait "+traits.get(j));
                    }
                }
                data.add(values);
            }
            if (ses.readLine()!=null || data.size()<2) throw new IOException("Require at least two aligned variants and identical matrix lengths");
            return new Input(traits,List.copyOf(variants),data.toArray(double[][]::new));
        }
    }

    private static double prior(double p1,double p2,int count) {
        double log=Math.log(p1);
        for (int k=1;k<count;k++) log+=Math.log(1-Math.pow(p2,k));
        return log;
    }

    private static int firstMax(double[] values) {
        int best=0;
        for (int j=1;j<values.length;j++) if (values[j]>values[best]) best=j;
        return best;
    }

    static Evidence evaluate(Input input,List<Integer> traits,Settings settings) throws IOException {
        int n=input.variants.size(), m=traits.size();
        double[] sum=new double[n], max=new double[m];
        Arrays.fill(max,Double.NEGATIVE_INFINITY);
        for (int i=0;i<n;i++) {
            for (int j=0;j<m;j++) {
                double x=input.labf[i][traits.get(j)];
                sum[i]+=x;
                max[j]=Math.max(max[j],x);
            }
        }
        int lead=firstMax(sum);
        double[] scores=new double[n];
        for (int i=0;i<n;i++) scores[i]=Math.exp(sum[i]-sum[lead]);
        double all=Arrays.stream(scores).sum();
        for (int i=0;i<n;i++) scores[i]/=all;

        double[] regionalAlternatives=new double[m], alignedAlternatives=new double[m];
        double[] shifted=new double[n];
        double[] minusOne=new double[n], alternatives=new double[n];
        for (int j=0;j<m;j++) {
            int t=traits.get(j);
            for (int i=0;i<n;i++) shifted[i]=Math.exp(input.labf[i][t]-max[j]);
            double columnTotal=Arrays.stream(shifted).sum();
            for (int i=0;i<n;i++) {
                // Preserve the release's subtraction of the focal SNP from the column sum.
                double without=sum[i]-sum[lead]-input.labf[i][t];
                minusOne[i]=Math.exp(without);
                alternatives[i]=Math.exp(without+max[j])*(columnTotal-shifted[i]);
            }
            regionalAlternatives[j]=Arrays.stream(minusOne).sum();
            alignedAlternatives[j]=Arrays.stream(alternatives).sum();
        }
        double logAll, logSubset, logAlign;
        if (settings.uniform) {
            logAll=Math.log(settings.prior1/n);
            logSubset=logAll;
            logAlign=Math.log(settings.prior1/((double)m*n*(n-1))*(m==2 ? 2 : 1));
        } else {
            logAll=prior(settings.prior1,settings.prior2,m);
            logSubset=prior(settings.prior1,settings.prior2,m-1);
            logAlign=Math.log(settings.prior1)+logSubset;
        }
        double reg=all/(Math.exp(-sum[lead]-logAll)+all+
                Math.exp(logSubset-logAll)*Arrays.stream(regionalAlternatives).sum());
        double align=all/(all+(m==2 ? 0.25 : 1)*Math.exp(logAlign-logAll)*Arrays.stream(alignedAlternatives).sum());
        if (!Double.isFinite(reg) || !Double.isFinite(align) || Double.isInfinite(Arrays.stream(regionalAlternatives).max().orElseThrow())
                || Double.isInfinite(Arrays.stream(alignedAlternatives).max().orElseThrow()))
            throw new IOException("Nonfinite intermediate or posterior in the original rapid approximation; inspect input scales and fit a smaller trait set");
        return new Evidence(reg,align,lead,firstMax(regionalAlternatives),firstMax(alignedAlternatives),scores);
    }

    private static String names(Input input,List<Integer> traits) {
        return String.join(", ",traits.stream().map(input.traits::get).toList());
    }

    private static void write(Path dir,Input input,Settings settings,Map<String,Object> manifest) throws IOException {
        var remaining=new ArrayList<Integer>();
        for (int i=0;i<input.traits.size();i++) remaining.add(i);
        manifest.put("variants",input.variants.size());
        manifest.put("traits",input.traits);
        try (var rows=VariantScoreAnalysis.output(dir,"results.tsv","iteration","traits","posterior_prob","regional_prob",
                         "candidate_snp","posterior_explained_by_snp","dropped_trait","alignment_prob");
             var snps=VariantScoreAnalysis.output(dir,"snp-scores.tsv","iteration","variant","probability")) {
            int iteration=0;
            while (remaining.size()>1) {
                iteration++;
                var group=new ArrayList<>(remaining);
                Evidence e=evaluate(input,group,settings);
                while (settings.partition && group.size()>1) {
                    if (e.regional<=settings.regionalThreshold) group.remove(e.regionalDrop);
                    else if (e.alignment<=settings.alignmentThreshold) group.remove(e.alignmentDrop);
                    else break;
                    if (group.size()>1) e=evaluate(input,group,settings);
                }
                if (group.size()==1) {
                    rows.printRecord(iteration,"None","NA",e.regional,"NA","NA",names(input,group),"NA");
                } else {
                    rows.printRecord(iteration,names(input,group),e.regional*e.alignment,e.regional,
                            input.variants.get(e.lead),e.scores[e.lead],"NA",e.alignment);
                    for (int i=0;i<e.scores.length;i++) snps.printRecord(iteration,input.variants.get(i),e.scores[i]);
                }
                remaining.removeAll(group);
            }
            if (!remaining.isEmpty()) manifest.put("untested_final_singleton",names(input,remaining));
        }
    }
}
