/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native calculations on measured P144 reporter tables and a distinct later impurity model. */
public final class MaxQuantTmtCli {
    private MaxQuantTmtCli() {}
    private static final String HELP = """
            maxquant-tmt infer --peptides peptides.txt [--reporters tmt10|none] --out NEW
              Infer observed protein groups from Sequence, Proteins, id and Score alone.
              Default tmt10 also sums unique and razor reporter signals. Use none for membership only.
              Check possible memberships, unresolved ties and WARNINGS.md. See maxquant-inference.md.
            maxquant-tmt aggregate --peptides peptides.txt --groups proteinGroups.txt --peptides-used unique|razor
              [--evidence evidence.txt [--msms msms.txt --mqpar mqpar.xml]] --out NEW
              [--evidence-policy all|linked] requires --evidence. Default all retains unlinked signals.
              linked uses only rows with MS/MS IDs. Review evidence-types.tsv and group-evidence.tsv.
              With --msms and --mqpar, recompute linked features before peptide selection.
            maxquant-tmt precision --groups proteinGroups.txt --out NEW
              Bound TMT10 export-rounding sensitivity for two independent triplicates.
              Optional --digits 5 --channels 3,5,7,2,4,6 --permutations 250 --t-seed 7.
              Use --permutations all without --t-seed for all 72 balanced paths.
              Review precision.tsv, arithmetic.tsv and WARNINGS.md. See docs/literature/tmt-precision.md.
            maxquant-tmt figure --groups proteinGroups.txt --figure plot.xlsx|plot.tsv --out NEW
              Compare the P144 Figure 3r worksheet or literal Name, logp1, logFC1 columns.
              Optional --effect-tolerance 0.0000024 --logp-tolerance 0.005. Inspect figure.tsv and panel.tsv.
              All ten channels must be positive. Ties remain unresolved. See docs/literature/tmt-figure.md.
            maxquant-tmt effects --groups proteinGroups.txt --profiles profiles.tsv --design design.tsv --out NEW
              Compare profiles with published corrected intensities on their own and common complete panels.
              Three groups of three channels. The t test compares the first two groups. ANOVA uses all three.
              Use --permutations all without seeds for 72 t-test and 1296 ANOVA paths.
              Optional --permutations 250 --t-seed 7 --anova-seed 0. See docs/literature/tmt-effects.md.
            maxquant-tmt score --ranks candidates.tsv --out NEW
              Evaluate 2011 Andromeda probabilities for supplied per-rank trial and match counts.
              See docs/literature/andromeda.md. Original search and FDR estimation remain unavailable.
            maxquant-tmt fragments --msms msms.txt --mqpar mqpar.xml [--all-ions true] --out NEW
              Recalculate annotated P144 HCD fragment masses and compare exported candidate scores.
              Preserve original input order and check exceptions.tsv. Optional ions.tsv may be large.
            maxquant-tmt spectra --msms msms.txt --mqpar mqpar.xml --out NEW
            maxquant-tmt correct --input observations.tsv --matrix response.tsv --out NEW
              aggregate sums TMT10 measurements for channels 1..10. Supply complete reciprocal IDs.
              The P144 study used unique peptides. With --evidence, recompute peptide signals first.
              spectra reconstructs linked evidence from P144 MS2 reporter intensities and PIF.
              correct applies the separate 2025 row-normalized procedure to a labeled square matrix.
              Licensed MaxQuant execution, database searches and FDR estimation are skipped.
              SKIP3. Restore missing files or skip. FAIL2. Check format, profile, IDs and values.
              NO_RESULT. No positive result. Inspect summary.tsv and WARNINGS.md before using the data.
              See docs/literature/maxquant-tmt.md. Always choose a new directory.
            """;

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    public static int run(String[] raw, PrintStream out, PrintStream err) {
        String[] args = Arrays.stream(raw).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                .toArray(String[]::new);
        if (args.length == 0 || args.length <= 2 && Set.of("-h","--help").contains(args[args.length-1])) {
            out.print(HELP);
            return 0;
        }
        String action = args[0];
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            var inputs = new ArrayList<>(switch (action) {
                case "infer" -> List.of("peptides");
                case "precision" -> List.of("groups");
                case "figure" -> List.of("groups","figure");
                case "effects" -> List.of("groups","profiles","design");
                case "aggregate" -> List.of("peptides","groups");
                case "score" -> List.of("ranks");
                case "spectra","fragments" -> List.of("msms","mqpar");
                case "correct" -> List.of("input","matrix");
                default -> throw new IllegalArgumentException("Choose infer, aggregate, precision, figure, effects, spectra, fragments, score or correct");
            });
            var allowed = new HashSet<>(inputs);
            allowed.add("out");
            if (action.equals("infer")) allowed.add("reporters");
            if (action.equals("figure")) allowed.addAll(List.of("effect-tolerance","logp-tolerance"));
            if (action.equals("precision")) allowed.addAll(List.of("digits","channels","permutations","t-seed"));
            if (action.equals("effects")) allowed.addAll(List.of("permutations","t-seed","anova-seed"));
            if (action.equals("aggregate")) allowed.addAll(List.of("peptides-used","evidence","msms","mqpar","evidence-policy"));
            if (action.equals("fragments")) allowed.add("all-ions");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            if (action.equals("aggregate") && (options.containsKey("msms") || options.containsKey("mqpar")))
                inputs.addAll(List.of("evidence","msms","mqpar"));
            else if (options.containsKey("evidence") || options.containsKey("evidence-policy")) inputs.add("evidence");
            FollowupSupport.Job job=(root,manifest)->{
                manifest.put("reference",action.equals("score")?"doi:10.1021/pr101065j.s002":
                        action.equals("correct")?"doi:10.1021/acs.jproteome.4c00869":
                        "P144, doi:10.1038/s41588-025-02374-0, PXD057390");
                warnings.add(action.equals("infer")
                        ? "Licensed MaxQuant search skipped. Observed mapping only. Missing or filtered proteins can change "
                            + "uniqueness, group boundaries and reporter sums. No protein FDR or site-only filtering."
                        : action.equals("score")
                        ? "Licensed search skipped. These scores use supplied counts and the published 2011 calibration. "
                            + "Do not infer q ranks from the matches column or interpret these scores as FDR."
                        : action.equals("fragments")
                        ? "Licensed search skipped. This check uses only the reported candidates and assigned ions."
                        : "Licensed search skipped. This command processes exported reporter data only.");
                Path work=Files.createDirectory(root.resolve("run"));
                Path output=Files.createDirectory(work.resolve("out"));
                String status;
                try {
                    var files=new TreeMap<String,Path>();
                    var hashes=new TreeMap<String,String>();
                    for (String name:inputs) {
                        Path file=Path.of(FollowupSupport.required(options,name));
                        if (!Files.isRegularFile(file) || !Files.isReadable(file))
                            throw new NoSuchFileException("Supply a readable --"+name+" file");
                        files.put(name,file);
                        hashes.put(name,FollowupSupport.hash(file));
                    }
                    manifest.put("input_sha256",hashes);
                    var totals = new TreeMap<String,Long>();
                    switch (action) {
                        case "infer" -> MaxQuantInference.run(files.get("peptides"),
                                options.getOrDefault("reporters","tmt10"),output,totals,warnings,manifest);
                        case "precision" -> MaxQuantPrecision.run(options,files.get("groups"),output,totals,warnings,manifest);
                        case "figure" -> MaxQuantFigure.analyze(options,files,output,totals,warnings,manifest);
                        case "effects" -> MaxQuantEffects.analyze(options,files,hashes,output,totals,warnings,manifest);
                        case "aggregate" -> {
                            String method = FollowupSupport.required(options,"peptides-used");
                            manifest.put("peptides_used",method);
                            String policyName = options.getOrDefault("evidence-policy","all");
                            var policy = MaxQuantEvidence.Policy.parse(policyName);
                            if (files.containsKey("evidence")) manifest.put("evidence_policy",policyName);
                            Map<Integer,MaxQuantSpectra.Linked> links = null;
                            if (files.containsKey("msms")) {
                                links = new LinkedHashMap<>();
                                totals.putAll(MaxQuantSpectra.calculate(files,output,warnings,manifest,links));
                                manifest.put("measurements",policy==MaxQuantEvidence.Policy.ALL
                                        ? "MS2 reporters plus unlinked evidence" : "linked MS2 reporters only");
                            } else manifest.put("measurements",files.containsKey("evidence")?"evidence":"peptides");
                            totals.putAll(MaxQuantRollup.aggregate(files,method,output,warnings,links,policy));
                            warnings.add("No normalization or identification filters applied. Review flags before downstream analysis.");
                        }
                        case "score" -> AndromedaScores.score(files.get("ranks"),output,totals,warnings);
                        case "fragments" -> MaxQuantPsm.analyze(files.get("msms"), hashes.get("mqpar"),
                                FollowupSupport.bool(options,"all-ions",false),output,totals,warnings,manifest);
                        case "spectra" -> totals.putAll(MaxQuantSpectra.calculate(files,output,warnings,manifest,new LinkedHashMap<>()));
                        case "correct" -> {
                            totals.putAll(MaxQuantRollup.correct(files,output));
                            warnings.add("The 2025 row-normalized procedure differs from P144. Use spectra for the study profile.");
                        }
                    }
                    manifest.put("totals",totals);
                    try (var summary = Files.newBufferedWriter(output.resolve("summary.tsv"))) {
                        summary.write("metric\tvalue\n");
                        for (var e : totals.entrySet()) summary.write(e.getKey()+"\t"+e.getValue()+"\n");
                    }
                    long positives=totals.get(switch (action) {
                        case "infer" -> "groups";
                        case "aggregate" -> "groups_with_signal";
                        case "precision" -> "complete";
                        case "figure" -> "comparisons";
                        case "effects" -> "tested_profile_rows";
                        case "score" -> "candidates";
                        case "fragments" -> "comparisons";
                        default -> "with_signal";
                    });
                    for (String name:inputs) if (!hashes.get(name).equals(FollowupSupport.hash(files.get(name))))
                        throw new IOException("Input changed while reading --"+name);
                    status=positives>0?"completed":"NO_RESULT";
                    if (positives==0 && action.equals("infer"))
                        warnings.add(0,"NO_RESULT. No mapped peptides. Check the Proteins column and input selection.");
                    else if (positives==0 && action.equals("score"))
                        warnings.add(0,"NO_RESULT. No input candidates. Supply per-rank counts.");
                    else if (positives==0 && action.equals("figure"))
                        warnings.add(0,"NO_RESULT. No comparable points. Check complete measurements, labels and tolerances.");
                    else if (positives==0 && action.equals("fragments"))
                        warnings.add(0,"NO_RESULT. No supported ions or distinct competing candidates. Check the export.");
                    else if (positives==0) warnings.add(0,"NO_RESULT. No positive result. Check the measured channels, profile and inclusion rules.");
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip=ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0]=skip?3:2;
                    status=skip?"skipped":"failed";
                    warnings.add(0,(skip?"SKIP3. Restore the required inputs or skip. ":"FAIL2. Check input settings, values and links. ")+message(ex)+". See maxquant-tmt --help and retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(output)) {
                        for (Path p : files.toList()) Files.move(p,root.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(work);
                manifest.put("analysis_status",status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"),"# maxquant-tmt "+action+" — "+status+"\n\n"+
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings))+"\n");
            };
            FollowupSupport.transaction(options,"maxquant-tmt "+action,job);
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            if (ex instanceof InterruptedException) Thread.currentThread().interrupt();
            err.println("FAIL2. "+message(ex)+". See maxquant-tmt --help and choose a new output directory.");
            return 2;
        }
    }

    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
}
