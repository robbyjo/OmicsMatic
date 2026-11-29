/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.FollowupSupport.*;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Typed original gene tests with complete native membership/count admission. */
public final class SaigeGeneToolsCli {
    private SaigeGeneToolsCli() { }
    private static final Set<String> ALLOWED=Set.of("recipe","home","out","timeout","options-file","verify","replay","scratch");
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==1&&args[0].equals("--help")){out.println(help());return 0;}
        try {
            var options=parse(args);
            if(options.containsKey("verify")) {
                if(options.keySet().stream().anyMatch(k->!Set.of("verify","scratch","options-file","options-sha256").contains(k)))
                    throw new IOException("Native verification accepts only --verify and --scratch");
                SaigeGeneBundle.verify(Path.of(required(options,"verify")),Path.of(required(options,"scratch")));
                out.println("Complete original SAIGE gene bundle verified natively; source was not executed");return 0;
            }
            final Path baseline=options.containsKey("replay")?Path.of(options.get("replay")).toAbsolutePath().normalize():null;
            if(baseline!=null){SaigeGeneBundle.verify(baseline,Path.of(required(options,"scratch")));SaigeGeneBundle.admitReplay(baseline,Path.of(required(options,"recipe")));}
            else if(options.containsKey("scratch"))throw new IOException("--scratch requires --verify or --replay");
            required(options,"out");int[] code={0};
            externalTransaction(options,"original-saige-gene-typed-audited-operation",(directory,manifest)->{
                var session=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
                session.put("requested_options",options);SaigeGeneInputs.Spec[] completedSpec={null};
                try {
                    int timeout=integer(options,"timeout",3600,1,86400);
                    var spec=SaigeGeneInputs.read(Path.of(required(options,"recipe")));
                    Path supplied=directory.resolve("supplied-recipe.json");Files.copy(spec.structural().recipe(),supplied);
                    if(!hash(supplied).equals(spec.structural().recipeSha256()))throw new IOException("Gene recipe changed during whole snapshot");
                    session.put("operation","gene");session.put("recipe",spec.structural().source());
                    session.put("recipe_sha256",spec.structural().recipeSha256());
                    String home=options.get("home");
                    if(home==null||home.isBlank())throw new SaigeRuntime.Unavailable("No admitted original SAIGE --home supplied; gene analysis never installs dependencies");
                    var runtime=SaigeRuntime.open(Path.of(home));SaigeRuntime.provenance(runtime,session);
                    SaigeRuntime.probe(runtime,directory,timeout,session);
                    SaigeGeneBundle.start(directory);
                    var inputs=SaigeGeneInputs.prepare(spec,directory,runtime);var immutable=new TreeMap<String,String>();
                    inputs.structural().model().immutable().forEach((p,h)->immutable.put(p.toString(),h));
                    inputs.structural().immutable().forEach((p,h)->immutable.put(p.toString(),h));
                    inputs.immutable().forEach((p,h)->immutable.put(p.toString(),h));session.put("immutable_input_sha256",immutable);
                    // Prove the whole requested source population is supportable
                    // before running R. Keep original physical genotype/group files.
                    SaigeGeneAudit.population(inputs,directory);inputs.verify();
                    int exit=SaigeRuntime.execute(runtime,SaigeRuntime.program(runtime,"step2_SPAtests.R"),
                            SaigeGeneInputs.command(inputs,directory),directory,"gene",timeout,session);
                    inputs.verify();runtime.verify();
                    if(exit!=0)throw new IOException("Original SAIGE gene tests returned "+exit+"; inspect gene.stdout and gene.stderr");
                    var audit=SaigeGeneAudit.audit(inputs,directory);
                    if(baseline!=null)SaigeGeneBundle.compareReplay(baseline,directory,spec);
                    Files.writeString(directory.resolve("native-audit.json"),RegenieRuntime.json(audit)+"\n",StandardCharsets.UTF_8);
                    long withheld=((Number)audit.get("unreportable_rows_statistics_withheld")).longValue();
                    long reportable=((Number)audit.get("reportable_rows")).longValue();
                    warnings.add("SCIENTIFIC REVIEW REQUIRED — GENE RESULTS: read gene-member-ledger.tsv, gene-mask-ledger.tsv, gene-variant-ledger.tsv and genotype-sample-ledger.tsv. All model IIDs are mandatory; declared extra genotype participants remain outside the model. Original BIM IDs, allele coding, post-imputation QC, annotation unions, MAF thresholds, weighted per-person MAX ultra-rare collapse and burden selection are retained. Empty/unrequested/below-threshold masks are omissions, not negative associations. Required action: review every omission, original weight token, cohort, model, allele declaration and biological annotation before interpreting gene-associations.tsv.");
                    warnings.add("SCIENTIFIC REVIEW REQUIRED — ORIGINAL ESTIMATORS: native validation covers complete membership, the expected result population and count fields; printed positive decimal P tokens are checked without conversion to zero. Mixed-model fitting, SKAT/SKAT-O, Cauchy combination, SPA, efficient resampling, effect/SE estimation and sparse-PCG remain original SAIGE1.5.2. This is not an independent estimator re-fit, calibration certificate or historical/full-paper reproduction. Source versions in the reviewed papers were not established. Required action: assess numerical convergence, calibration, model and mask suitability with a qualified analyst.");
                    warnings.add("AUXILIARY SINGLE-VARIANT OUTPUT: original-gene-results.tsv.singleAssoc.txt remains an unadmitted source diagnostic. Required action: do not treat that file as a separately validated single-variant analysis; use the typed saige-tools single workflow for that purpose.");
                    if(inputs.structural().model().sparseRatio())warnings.add("ORIGINAL SPARSE STORAGE: admitted SAIGE1.5.2 Step2 passes stored MatrixMarket coordinates to Sigma without reflecting a symmetric triangle. Controlled source evidence retained5122entries instead of9244reflected entries and asymmetric conditioning covariance. Native count compatibility does not establish valid covariance or calibrated P values. Required action: assess this original sparse profile's suitability, original diagnostics and variance-ratio calibration. A separately declared full-GRM model is a distinct analysis; the wrapper does not repair the supplied sparse matrix.");
                    if(((Number)audit.get("original_PCG_nonconvergence_messages")).longValue()>0)
                        warnings.add(0,"ORIGINAL PCG NONCONVERGENCE: source iteration-limit failures do not identify every affected mask. All potentially affected sparse-profile statistical fields are withheld under explicit retention; otherwise the analysis fails. Required action: inspect original logs and gene-result-audit.tsv, resolve the numerical/model cause and rerun to a NEW directory. Raw source statistics are not converged estimates.");
                    if(withheld>0)warnings.add(0,"UNREPORTABLE GENE RESULTS: "+withheld+" rows have numerical/estimability limitations; canonical P/effect/SE fields are withheld. Original rows remain unchanged. Required action: investigate the named reason for every row; do not interpret missing fields as zero effects, null associations or valid original P values.");
                    for(String stage:List.of("runtime-probe","gene")) {
                        Path log=directory.resolve(stage+".stderr");
                        if(Files.size(log)>8L*1048576)throw new IOException("Original gene diagnostic log exceeds 8MiB");
                        if(Files.size(log)>0)warnings.add("ORIGINAL DIAGNOSTICS: inspect "+stage+".stderr and "+stage+".stdout. Required action: review every original warning; package-version/import notices are retained, and exit0 alone does not admit results.");
                    }
                    if(options.containsKey("options-file")&&!hash(Path.of(options.get("options-file"))).equals(options.get("options-sha256")))
                        throw new IOException("Gene CLI options changed during execution");
                    inputs.verify();runtime.verify();
                    var results=new LinkedHashMap<String,Object>();results.put("status","completed-with-review-warnings");
                    results.put("operation","gene");results.put("associations","gene-associations.tsv");
                    results.put("native_audit_sha256",hash(directory.resolve("native-audit.json")));
                    results.put("returned_rows",audit.get("returned_rows"));results.put("reportable_rows",reportable);
                    results.put("unreportable_rows_statistics_withheld",withheld);
                    results.put("scientific_outcome",reportable==0?"no-reportable-gene-associations":"gene-associations-require-source-estimator-review");
                    results.put("native_independent_scope",audit.get("independent_native_scope"));
                    Files.writeString(directory.resolve("results.json"),RegenieRuntime.json(results)+"\n",StandardCharsets.UTF_8);
                    session.put("results",results);manifest.put("analysis_status","completed-with-review-warnings");completedSpec[0]=spec;
                }catch(SaigeRuntime.Unavailable unavailable) {
                    code[0]=3;manifest.put("analysis_status","skipped-unavailable-dependency");session.put("error",unavailable.getMessage());
                    RnaToolRuntime.quarantine(directory);session.put("retained_files_location","partial/");
                    warnings.add(0,"ANALYSIS SKIPPED: "+unavailable.getMessage()+". Required action: follow the runtime recovery below; retained partial files are not admitted results.");
                }catch(Exception failure) {
                    code[0]=2;manifest.put("analysis_status","failed");session.put("error",failure.toString());
                    RnaToolRuntime.quarantine(directory);session.put("retained_files_location","partial/");
                    warnings.add(0,"ANALYSIS FAILED: "+failure.getMessage()+". Required action: inspect session.json and original logs under partial/, correct the exact named input/process/numerical/audit cause and rerun to a NEW directory. Retained partial outputs are not admitted results.");
                }
                metadata(directory,manifest,session,warnings,code[0]);
                if(code[0]==0)try{SaigeGeneBundle.finish(directory,completedSpec[0]);}
                catch(Exception failure){code[0]=2;manifest.put("analysis_status","failed");session.put("error",failure.toString());
                    RnaToolRuntime.quarantine(directory);session.put("retained_files_location","partial/");
                    warnings.add(0,"ANALYSIS FAILED — COMPLETE EVIDENCE CAPTURE: "+failure.getMessage()+". Required action: retain all original/partial files and producing JAR; resolve the exact storage/identity cause and rerun to a NEW directory. No completed result is admitted.");
                    metadata(directory,manifest,session,warnings,code[0]);}
            });
            err.println((code[0]==0?"ANALYSIS WARNINGS: ":code[0]==3?"ANALYSIS SKIPPED: ":"ANALYSIS FAILED: ")+Path.of(options.get("out"),"WARNINGS.md"));
            if(code[0]==0)out.println("Original SAIGE gene tests and native membership/count audit completed: "+options.get("out"));
            return code[0];
        }catch(Exception failure){err.println("jlinalg: "+failure.getMessage()+"\n"+SaigeRuntime.recovery());return 2;}
    }

    private static void metadata(Path directory,Map<String,Object> manifest,Map<String,Object> session,List<String> warnings,int code) throws IOException {
        session.put("status",manifest.get("analysis_status"));session.put("warnings",warnings);
        Files.writeString(directory.resolve("session.json"),RegenieRuntime.json(session)+"\n",StandardCharsets.UTF_8);
        Files.writeString(directory.resolve("analysis-status.json"),RegenieRuntime.json(Map.of("status",manifest.get("analysis_status")))+"\n",StandardCharsets.UTF_8);
        Files.writeString(directory.resolve("WARNINGS.md"),"# SAIGE-GENE "+(code==0?"WARNINGS REQUIRE REVIEW":code==3?"ANALYSIS SKIPPED":"ANALYSIS FAILED")+"\n\n"+String.join("\n\n",warnings)+"\n\n"+SaigeRuntime.recovery()+"\n",StandardCharsets.UTF_8);
    }

    private static Map<String,String> parse(String[] args) throws Exception {
        var direct=options(args,ALLOWED);if(!direct.containsKey("options-file"))return direct;
        Path path=Path.of(direct.get("options-file")).toAbsolutePath().normalize();
        if(!Files.isRegularFile(path)||Files.size(path)>1048576)throw new IOException("Require a UTF8 options object at most1MiB");
        byte[] raw=Files.readAllBytes(path);Object parsed=SimpleJson.parse(StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(raw)).toString());
        if(!(parsed instanceof Map<?,?> map))throw new IOException("Gene options must be a JSON object");
        var result=new LinkedHashMap<String,String>();
        for(var entry:map.entrySet()) {
            String key=String.valueOf(entry.getKey());
            if(!ALLOWED.contains(key)||key.equals("options-file")||!(entry.getValue() instanceof String value))
                throw new IOException("Unknown,recursive or non-string gene option");
            result.put(key,value);
        }
        result.putAll(direct);result.put("options-sha256",HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(raw)));
        return result;
    }

    static String help(){return """
        saige-gene-tools --recipe TYPED_GENE_RECIPE.json --home ADMITTED_PRIVATE_SAIGE_HOME
          --out NEW_DIRECTORY [--timeout 3600] [--options-file ASCII_UTF8_OPTIONS.json]
        saige-gene-tools --verify PRIVATE_BUNDLE --scratch NEW_DIRECTORY
        saige-gene-tools --replay PRIVATE_BUNDLE --recipe SAME_SCIENTIFIC_RECIPE.json
          --home ADMITTED_PRIVATE_SAIGE_HOME --out NEW_DIRECTORY --scratch NEW_DIRECTORY
        Original SAIGE1.5.2/R4.5.2 gene tests on Ubuntu24.04 Linux x86_64/WSL Linux Java.
        Whole diploid-autosomal PLINK and completed typed null-model bundles; exact
        chromosome, cohort, allele order, post-imputation gene QC, annotation unions,
        MAF bounds, ultra-rare collapse, beta(1,25)/equal/custom-nonnegative weights.
        Native complete membership/count/omission checks; SKAT/SKAT-O, Cauchy, SPA,
        PCG and effect estimation remain upstream. Conditional, dosage/BGEN/VCF,
        signed weights and tied genomic positions require separate qualification.
        Explicit unreportable policy withholds canonical P/effect/SE fields and
        retains original failed/unreportable attempts. Auxiliary singleAssoc is
        an unadmitted diagnostic. Read WARNINGS.md and every Required action.
        Exit0 completed with review warnings; exit3 SKIP missing/changed dependency;
        exit2 FAIL invalid input, numerical/process/timeout/audit failure.
        Native verification needs no R/Linux and requires the exact producing JAR.
        Replay requires every unchanged original physical input/scientific setting.
        Private evidence is bounded to4096members; hashes establish consistency,
        not authenticity. Keep complete bundles and their original producing JARs.
        Analysis never installs. Existing directories and original inputs preserved.
        """;}
}
