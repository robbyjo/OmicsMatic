/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class ApexQtlCli {
    private ApexQtlCli() {}
    static final String HELP="""
            apex-qtl frequencies --results FILE --metal FILE --build ASSEMBLY --scope gene|variant --out NEW
            Results TSV: gene build variant (ALT dosage). METAL TSV: MarkerName Allele1 Allele2 Freq1.
            MarkerName is gene|CHROM:POS:REF:ALT or CHROM:POS:REF:ALT for shared frequencies.
            Use forward alleles on the declared build. See docs/literature/apex/FREQUENCIES.md.
            apex-qtl marginal --scores FILE [--weight ivw0|ivw1] --out NEW
            apex-qtl stepwise --scores FILE --covariance FILE [--pvalue 1e-5] [--rsq 0.7]
              [--backward] [--max-signals 10] [--import-receipt FILE] --out NEW
            Scores TSV: gene study build variant n null_df null_rss score variance.
            Covariance TSV: gene study variant1 variant2 covariance. Supply each shared off-diagonal
            once. Both inputs must be ordered by gene. Use forward CHROM:POS:REF:ALT keys; scores are
            raw ALT-oriented G'Py. Reported beta is per ALT of the first contributing observation.
            A first testable lead may be weak. Inspect entry_passes_threshold and joint_passes_threshold.
            Decode upstream prefixes with import-original. Keep scores.tsv, covariance.tsv and apex-import.json together.
            Original commands: cohort-original, store-original, cis-original, marginal-original, stepwise-original.
            See docs/literature/apex/NATIVE.md.
            """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("frequencies")) {
            if (tail.length==1 && Set.of("help","-h","--help").contains(tail[0])) {out.print(HELP);return 0;}
            return ApexFrequency.run(tail,out,err);
        }
        if (op.equals("import-original")) return ApexQtlImport.run(tail,out,err);
        if (op.endsWith("-original")) return ApexQtlOriginal.run(op,tail,out,err);
        if (!Set.of("marginal","stepwise").contains(op)) {err.println("FAIL2. Choose apex-qtl marginal, stepwise or frequencies. See apex-qtl --help.");return 2;}
        if (tail.length==1 && Set.of("help","-h","--help").contains(tail[0])) {out.print(HELP);return 0;}
        boolean stepwise=op.equals("stepwise");
        try {
            var flags=new ArrayList<>(List.of(tail));
            boolean backward=stepwise && flags.remove("--backward");
            var keys=stepwise ? Set.of("scores","covariance","out","pvalue","rsq","max-signals","import-receipt") : Set.of("scores","weight","out");
            var opts=FollowupSupport.options(flags.toArray(String[]::new),keys);
            return VariantScoreAnalysis.execute("apex-qtl",op,opts,out,err,(dir,manifest,warnings)->
                    analyze(dir,opts,stepwise,backward,manifest,warnings));
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See apex-qtl --help.");return 2;}
    }
    private static Object value(double x) {return Double.isNaN(x) ? "NA" : x;}
    private static void analyze(Path dir,Map<String,String> opts,boolean stepwise,boolean backward,
            Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path scoreFile=Path.of(FollowupSupport.required(opts,"scores"));
        Path covFile=stepwise ? Path.of(FollowupSupport.required(opts,"covariance")) : null;
        String weight=opts.getOrDefault("weight",stepwise ? "ivw0" : "ivw1");
        if (!Set.of("ivw0","ivw1").contains(weight)) throw new IOException("Choose ivw0 or ivw1 for --weight");
        double alpha=Double.parseDouble(opts.getOrDefault("pvalue","1e-5"));
        double rsq=Double.parseDouble(opts.getOrDefault("rsq","0.7"));
        int limit=Integer.parseInt(opts.getOrDefault("max-signals","10"));
        if (!(alpha>0 && alpha<=1 && rsq>0 && rsq<=1) || limit<1)
            throw new IOException("pvalue and rsq must be in (0,1]; max-signals must be positive");
        String scoresHash=FollowupSupport.hash(scoreFile);
        String covHash=stepwise ? FollowupSupport.hash(covFile) : null;
        Path receipt=stepwise ? ApexStorePrecision.resolve(opts.get("import-receipt"),scoreFile,covFile) : null;
        String receiptHash=receipt==null ? null : FollowupSupport.hash(receipt);
        String encodedBuild=receipt==null ? null : ApexStorePrecision.verify(receipt,scoresHash,covHash);
        String precision=receipt==null ? "FULL_PRECISION" : "ORIGINAL_STORE";
        manifest.put("scores_sha256",scoresHash);manifest.put("weight",weight);
        if (stepwise) {
            manifest.put("covariance_sha256",covHash);manifest.put("pvalue",alpha);manifest.put("rsq",rsq);
            manifest.put("covariance_precision",precision);
            if (receipt!=null) manifest.put("import_receipt_sha256",receiptHash);
            manifest.put("backward",backward);manifest.put("max_signals",limit);
            manifest.put("conditional_model","homogeneous fixed effect; unadjusted P for selection");
        }
        long genes=0,unshared=0,undefined=0,weak=0,capped=0,noLead=0,discrepant=0;
        try (var scores=new ApexQtlData.Rows(scoreFile);
             var cov=stepwise ? new ApexQtlData.Rows(covFile) : null;
             var marginal=VariantScoreAnalysis.output(dir,"marginal.tsv","gene","build","variant","studies","n","null_df",
                     "residual_df","weight","beta","se","pvalue","log_pvalue","status");
             var summary=VariantScoreAnalysis.output(dir,"gene-summary.tsv","gene","build","studies","n","null_df",
                     "input_variants","shared_variants","testable_marginal","signals","stop");
             var signals=stepwise ? VariantScoreAnalysis.output(dir,"signals.tsv","gene","build","variant","studies","n",
                     "signal","signals_in_model","marginal_beta","marginal_se","marginal_pvalue","entry_beta","entry_se",
                     "entry_pvalue","beta","se","pvalue","log_pvalue","residual_df","entry_passes_threshold",
                     "joint_passes_threshold","status") : null;
             var qc=stepwise ? VariantScoreAnalysis.output(dir,"covariance-qc.tsv","gene","study","precision","excess_correlation_pairs","whole_shared_gram") : null;
             var excess=stepwise ? VariantScoreAnalysis.output(dir,"covariance-discrepancies.tsv","gene","study","variant1","variant2","local_correlation") : null;
             var trace=stepwise ? VariantScoreAnalysis.output(dir,"selection.tsv","gene","event","action","variant") : null) {
            for (String name : List.of("study","build","variant","n","null_df","null_rss","score","variance")) scores.table.column(name);
            if (cov!=null) for (String name : List.of("study","variant1","variant2","covariance")) cov.table.column(name);
            while (scores.gene()!=null) {
                var g=ApexQtlData.gene(scores);
                if (encodedBuild!=null && !encodedBuild.equals(g.build())) throw new IOException("Gene build does not match the original-store import receipt: "+g.name());
                var matrices=stepwise ? ApexQtlData.Covariances.read(g,cov,receipt!=null) : null;
                var model=new ApexQtlModel(g,matrices);
                genes++;unshared+=g.unionSize()-g.shared().size();
                int ok=0,selected=0;String stop="MARGINAL";
                for (int i=0;i<g.shared().size();i++) {
                    var f=model.marginal(i,weight.equals("ivw1"));
                    if (f.testable()) ok++; else undefined++;
                    marginal.printRecord(g.name(),g.build(),g.shared().get(i),model.studyNames,model.n,model.df,f.df(),
                            weight,value(f.beta()),value(f.se()),value(f.p()),value(f.logP()),f.status());
                }
                if (stepwise) {
                    var counts=new HashMap<String,Integer>();
                    for (var pair:matrices.excess) {
                        counts.merge(pair.study(),1,Integer::sum);
                        excess.printRecord(g.name(),pair.study(),pair.variant1(),pair.variant2(),pair.correlation());
                    }
                    for (int s=0;s<g.cohorts().size();s++) {
                        String study=g.cohorts().get(s).name();
                        int count=counts.getOrDefault(study,0);
                        if (matrices.failedGram[s] || count>0) discrepant++;
                        qc.printRecord(g.name(),study,precision,count,matrices.failedGram[s] ? "INCONSISTENT" : "PASS");
                    }
                    var result=model.select(alpha,rsq,backward,limit);
                    selected=result.leads().size();stop=result.stop();
                    if (selected==0) noLead++;
                    if (!stop.equals("CONVERGED")) capped++;
                    for (int i=0;i<selected;i++) {
                        var lead=result.leads().get(i);var m=lead.marginal();var e=lead.entry();var j=result.joint().get(i);
                        boolean passes=e.logP()<Math.log(alpha),jointPasses=j.logP()<Math.log(alpha);
                        if (i==0 && !passes) weak++;
                        signals.printRecord(g.name(),g.build(),g.shared().get(lead.index()),model.studyNames,model.n,
                                i+1,selected,value(m.beta()),value(m.se()),value(m.p()),value(e.beta()),value(e.se()),
                                value(e.p()),value(j.beta()),value(j.se()),value(j.p()),value(j.logP()),j.df(),
                                passes,jointPasses,j.status());
                    }
                    for (int i=0;i<result.steps().size();i++) {
                        String[] e=result.steps().get(i).split(" ",2);
                        trace.printRecord(g.name(),i+1,e[0],e[1]);
                    }
                }
                summary.printRecord(g.name(),g.build(),model.studyNames,model.n,model.df,g.unionSize(),g.shared().size(),
                        ok,stepwise ? selected : "NA",stop);
            }
            if (cov!=null && cov.gene()!=null) throw new IOException("Covariance gene has no matching score block: "+cov.gene());
        }
        if (!FollowupSupport.hash(scoreFile).equals(scoresHash) || (stepwise && !FollowupSupport.hash(covFile).equals(covHash)))
            throw new IOException("An input changed during analysis. Restore the original files and retry.");
        if (receipt!=null && !receiptHash.equals(FollowupSupport.hash(receipt))) throw new IOException("Original-store receipt changed during analysis. Restore and retry.");
        if (stepwise) manifest.put("discrepant_covariance_blocks",discrepant);
        if (discrepant>0) warnings.add(discrepant+" original-store gene/study blocks have inconsistent whole-matrix rank or covariance. See covariance-qc.tsv and covariance-discrepancies.tsv for affected studies and pairs. Fits use the stored values unchanged and require positive conditional variance and residual degrees of freedom. Supply full-precision cross-products to enforce whole-matrix consistency.");
        manifest.put("genes",genes);manifest.put("unshared_gene_variants",unshared);manifest.put("undefined_marginal_rows",undefined);
        if (genes==0) warnings.add("The score table contains no genes. Supply at least one gene with sufficient statistics.");
        if (unshared>0) warnings.add(unshared+" gene-variant records occur in only some contributing studies. Check allele, build and variant coverage before interpreting the intersection.");
        if (undefined>0) warnings.add(undefined+" marginal estimates are undefined. Inspect status and verify genotype variance and residual sums of squares.");
        if (weak>0) warnings.add(weak+" gene(s) retain a first lead above or at the chosen P threshold under the APEX selection convention. Use entry_passes_threshold to distinguish them.");
        if (noLead>0) warnings.add(noLead+" gene(s) have no testable stepwise lead. Inspect their input scores, variances and residual degrees of freedom.");
        if (capped>0) warnings.add(capped+" gene(s) reached a selection limit. Inspect stop in gene-summary.tsv and the selection trace.");
    }
}
