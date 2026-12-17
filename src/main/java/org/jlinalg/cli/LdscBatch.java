/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.LdscBatchTables.Reference;
import org.jlinalg.cli.LdscBatchTables.Trait;
import org.jlinalg.xwas.LdscGeneticCorrelation;

/** Observed-scale, unpartitioned genetic correlations from independently munged summary tables. */
final class LdscBatch {
    private LdscBatch() {}
    static final String HELP = """
            ldsc-tools rg-batch --traits TRAITS.tsv --reference LD.tsv --m M --pairs all|PAIRS.tsv --out NEW
              [--model two-step|free|independent|fixed] [--n-blocks 200] [--chisq-max VALUE]
              [--audit-variants yes|no] [--out-of-range-policy source-summary|retain-raw]
            Tab-separated files, optional .gz. Traits header: trait file. Resolve paths from TRAITS.tsv.
            Each munged trait needs SNP A1 A2 Z N (A1 effect allele). LD reference in genome order:
            CHR SNP BP L2 W_L2 and optionally A1 A2. Supply reference M, not the overlap count.
            For all pairs, free (default) uses one step. two-step fits free intercepts with cutoff 30.
            independent fixes covariance intercept to 0. fixed also fixes both h2 intercepts to 1.
            Use fixed intercepts only with independent supporting evidence. For a specific pair plan omit
            --model. Header: trait1 trait2 h2_intercept1 h2_intercept2 gcov_intercept two_step
            Set intercepts to free or finite numbers. Use off or a positive cutoff with all intercepts free.
            Zero jackknife SE or a nonfinite test leaves the raw fit in diagnostics.tsv.
            Only OK pairs enter correlations.tsv. Check pairs.tsv and WARNINGS.md before using results.
            SKIP3 restore missing files. FAIL2 correct inputs or review unreportable fits. Retry in NEW.
            See docs/literature/ldsc-batch.md for filtering, model assumptions and audit outputs.
            """;
    private static final Set<String> OPTIONS = Set.of("traits","reference","m","pairs","out","model",
            "n-blocks","chisq-max","audit-variants","out-of-range-policy");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            FollowupSupport.externalTransaction(opts,"ldsc-tools rg-batch",(root,manifest)->{
                Path work = Files.createDirectory(root.resolve("work"));
                LdscBatchReport report = null;
                try {
                    report = analyse(work,opts,manifest,warnings);
                    code[0] = report.failed>0 ? 2 : report.skipped>0 ? 3 : 0;
                } catch (IOException | IllegalArgumentException ex) {
                    code[0] = unavailable(ex) ? 3 : 2;
                    warnings.add("Batch could not be completed. " + message(ex));
                }
                if (report!=null) {
                    try (var paths = Files.list(work)) {
                        for (Path f : paths.toList()) Files.move(f,root.resolve(f.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                int count = report==null ? 0 : report.ok;
                String status = code[0]==0 ? "completed" : count>0 ? "partial" : code[0]==3 ? "skipped" : "failed";
                if (code[0]!=0) warnings.add(0,(code[0]==3 ? "SKIP3. Restore the inaccessible input files." :
                        "FAIL2. Correct invalid inputs or review unreportable estimates and the model.")
                        + " Retry with a new output path. Only OK rows in pairs.tsv have admitted correlations.");
                if (report!=null && report.skipped>0 && code[0]==2)
                    warnings.add(1,"SKIP3. Restore missing files for skipped pairs.");
                manifest.put("analysis_status",status);
                manifest.put("admitted_pairs",count);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+",\"admitted_pairs\":"+count
                                +",\"skipped_pairs\":"+(report==null?0:report.skipped)
                                +",\"failed_pairs\":"+(report==null?0:report.failed)+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# LDSC batch — "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.stream().limit(10).forEach(err::println);
            if (warnings.size()>10) err.println("Review all "+warnings.size()+" notices in WARNINGS.md.");
            out.println("LDSC batch status and diagnostics in " + opts.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. "+message(ex)+". Check paths and ldsc-tools rg-batch --help. Retry in a new directory.");
            return 2;
        }
    }

    private static boolean unavailable(Exception ex) {
        return ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof NoSuchFileException
                || ex instanceof AccessDeniedException;
    }
    private static String message(Exception ex) {
        return Objects.toString(ex.getMessage(),ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }

    private record Loaded(Trait trait,String status,String problem) {}
    /** Keep at most two loaded traits. Missing or malformed inputs stay failed for this batch. */
    private static final class Cache {
        private final Map<String,Trait> loaded = new LinkedHashMap<>(4,0.75f,true);
        private final Map<String,Loaded> failures = new HashMap<>();
        private final Map<String,Pin> pins = new LinkedHashMap<>();
        private final Map<String,Path> paths;
        private final Reference ref;

        Cache(Map<String,Path> paths,Reference ref) { this.paths=paths; this.ref=ref; }

        Loaded read(String id) {
            if (failures.containsKey(id)) return failures.get(id);
            Trait t = loaded.get(id);
            if (t!=null) return new Loaded(t,"OK","");
            try {
                Pin pin = pins.get(id);
                if (pin==null) {
                    pin=Pin.read(paths.get(id));
                    pins.put(id,pin);
                }
                pin.check();
                if (loaded.size()==2) loaded.remove(loaded.keySet().iterator().next());
                t=LdscBatchTables.trait(pin.path(),ref);
                pin.check();
                loaded.put(id,t);
                return new Loaded(t,"OK","");
            } catch (IOException | IllegalArgumentException ex) {
                var failure=new Loaded(null,unavailable(ex) ? "SKIP3" : "FAIL2", id + " " + message(ex));
                failures.put(id,failure);
                return failure;
            }
        }
    }

    private static LdscBatchReport analyse(Path dir, Map<String,String> opts, Map<String,Object> meta,
                                            List<String> warnings) throws IOException {
        var pin=AnalysisFileSupport.input(opts,"reference");
        var plan=LdscBatchPlan.parse(opts,pin);
        var ref=LdscBatchTables.reference(pin.path());
        var cache=new Cache(plan.traits(),ref);
        meta.put("reference_rows",ref.snps().length);
        meta.put("reference_alleles",ref.alleles()[0]!=0);
        meta.put("reference_m",plan.m());
        meta.put("requested_pairs",plan.pairs().size());
        meta.put("requested_blocks",plan.blocks());
        meta.put("out_of_range_policy",plan.retainRaw()?"retain-raw":"source-summary");
        meta.put("source_revision","6c673952cee74bd5c57aef1555a03b1c015399a0");
        warnings.add("Use compatible ancestry, assembly, allele definitions and LD weights. Verify reference M and sample overlap. "
                + "Each pair has its own SNP intersection. These observed-scale estimates do not supply joint sampling covariance.");
        if (plan.pairs().stream().anyMatch(p->p.h1()!=null || p.h2()!=null || p.covariance()!=null))
            warnings.add("Check fixed intercepts against your design. Their standard errors are NA. A fixed zero covariance intercept assumes no correlated errors.");
        if (Arrays.stream(ref.ld()).anyMatch(v->v<1) || Arrays.stream(ref.weights()).anyMatch(v->v<1))
            warnings.add("The weighting model floors LD scores at one. Signed regression predictors are retained.");
        LdscBatchReport report;
        try (var pairs=Files.newBufferedWriter(dir.resolve("pairs.tsv"));
             var admitted=Files.newBufferedWriter(dir.resolve("correlations.tsv"));
             var fits=Files.newBufferedWriter(dir.resolve("diagnostics.tsv"));
             var deletes=Files.newBufferedWriter(dir.resolve("deletes.tsv"))) {
            report=new LdscBatchReport(pairs,admitted,fits,deletes,warnings);
            int i=0;
            for (var p : plan.pairs()) {
                analysePair(++i,p,plan,cache,dir,report,warnings);
            }
        }
        var inputs = new LinkedHashMap<String,String>();
        for (var p : plan.pinned()) { p.check(); inputs.put(p.path().toString(),p.sha256()); }
        for (var p : cache.pins.values()) { p.check(); inputs.put(p.path().toString(),p.sha256()); }
        meta.put("input_sha256",inputs);
        return report;
    }

    private static void analysePair(int index, LdscBatchPlan.Pair p, LdscBatchPlan plan, Cache cache,
                                    Path dir,LdscBatchReport report,List<String> warnings) throws IOException {
        Loaded a=cache.read(p.left()), b=cache.read(p.right());
        if (a.trait()==null || b.trait()==null) {
            String status = a.status().equals("FAIL2") || b.status().equals("FAIL2") ? "FAIL2" : "SKIP3";
            report.pair(index,p,null,null,null,null,null,status,(a.problem()+" "+b.problem()).strip());
            return;
        }
        LdscBatchJoin.Result data=null;
        LdscGeneticCorrelation.Result fit=null;
        Integer blocks=null;
        String status="OK", reason=".";
        try {
            try (var audit=plan.audit() ? LdscBatchReport.audit(dir,index) : null) {
                data=LdscBatchJoin.join(cache.ref,a.trait(),b.trait(),plan.chiMax(),audit);
            }
            int n=data.z1().length;
            if (n<3) throw new IllegalArgumentException("Fewer than three eligible SNPs. Check variant IDs and allele alignment.");
            String label=p.left()+" / "+p.right();
            var counts = data.counts();
            int incompatible = counts.get("invalid")+counts.get("ambiguous")+counts.get("mismatch")
                    +counts.get("reference_mismatch");
            if (incompatible>0) warnings.add(label+". Excluded "+incompatible+" incompatible or ambiguous allele pairs. "
                    +"The pinned Python reader can reject these inputs. Verify the matched SNP set in pairs.tsv and the optional audit.");
            if (n<200000) warnings.add(label+". Only "+n+" SNPs remain. Review exclusions and precision before interpretation.");
            blocks=Math.min(n,plan.blocks());
            if (blocks!=plan.blocks()) warnings.add(label+". Reduced block count to the retained SNP count.");
            fit=LdscGeneticCorrelation.fit(data.z1(),data.z2(),data.ld(),data.weights(),data.n1(),data.n2(),
                    plan.m(),blocks,p.h1(),p.h2(),p.covariance(),p.step());
            if (!fit.finiteCorrelationInference()) {
                status="FAIL2";
                reason=fit.correlationStatus()+". Review heritability and block deletions.";
            } else if (!(fit.correlationStandardError()>0) || !Double.isFinite(fit.correlationStandardError())
                    || !Double.isFinite(fit.correlationTest().z()) || !Double.isFinite(fit.correlationTest().logP())
                    || !Double.isFinite(fit.correlationTest().p())) {
                // The source returns +Inf and zero for a zero SE, even for a negative rg.
                status="FAIL2";
                reason="Unreportable correlation test. Check zero jackknife SE or nonfinite test values in diagnostics.tsv.";
            } else if (fit.sourceSummaryOutOfRange() && !plan.retainRaw()) {
                status="FAIL2";
                reason="Source summary suppresses |rg| > 1.2. Review diagnostics and LD matching.";
            }
        } catch (LdscBatchJoin.NonfiniteProduct ex) {
            if (ex.getSuppressed().length>0) throw ex;
            if (plan.audit()) Files.deleteIfExists(dir.resolve("variants-"+index+".tsv.gz"));
            status="FAIL2";
            reason=message(ex);
        } catch (IllegalArgumentException | ArithmeticException ex) {
            status="FAIL2";
            reason=message(ex);
        }
        report.pair(index,p,a.trait().outside(),b.trait().outside(),data,blocks,fit,status,reason);
    }
}
