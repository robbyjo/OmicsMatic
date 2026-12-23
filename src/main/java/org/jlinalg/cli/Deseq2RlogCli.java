/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.Deseq2Rlog;
import org.jlinalg.sequence.Deseq2SizeFactors;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Native regularized log with either supplied or freshly fitted dispersions. */
final class Deseq2RlogCli {
    private Deseq2RlogCli() {}
    private static final List<String> FILES = List.of("counts","factors","normalization-factors",
            "dispersions","intercepts","groups");
    private static final Set<String> FIT = Set.of("fit","rscript","libraries","timeout","groups");
    private static final String HELP = """
            deseq2-normalize rlog --counts FILE --out NEW
              (--dispersions FILE | --fit parametric|local|mean --rscript PATH
                [--libraries PATHS] [--groups FILE] [--timeout SECONDS])
              [--factors FILE | --normalization-factors FILE | --type ratio|poscounts]
              [--intercepts FILE] [--beta-prior-var NUMBER]
            Supply integer counts (gene then samples) and fitted dispersions (gene, dispersion).
            Java estimates the prior and transforms counts. With --fit, R 4.6.1 and DESeq2 1.52.0
            estimate dispersions and replay any rows at the fit limit. Review last-iterate.tsv.
            Read rlog.tsv, fit.tsv, prior.tsv and WARNINGS.md. Preserve the raw counts for inference.
            SKIP3 means restore a missing prerequisite. FAIL2 means correct inputs and retry in a new folder.
            See docs/literature/deseq2-rlog.md for frozen transforms and cross-checks.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var keys = new HashSet<>(FILES);
            keys.addAll(FIT);
            keys.addAll(List.of("out","type","beta-prior-var"));
            var local = Arrays.stream(args).filter(s -> !s.equals("--no-config") && !s.equals("--no-log"))
                    .toArray(String[]::new);
            var opts = FollowupSupport.options(local,keys);
            return VariantScoreAnalysis.execute("deseq2-normalize","rlog",
                    Map.of("out",FollowupSupport.required(opts,"out")),out,err,
                    (dir,meta,warnings) -> run(opts,dir,meta,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See deseq2-normalize rlog --help");
            return 2;
        }
    }

    private static void run(Map<String,String> opts, Path dir, Map<String,Object> meta,
                            List<String> warnings) throws Exception {
        boolean supplied = opts.containsKey("dispersions");
        if (supplied == opts.containsKey("fit") || supplied && !Collections.disjoint(FIT,opts.keySet()))
            throw new IOException("Choose --dispersions alone or --fit with fitting options");
        if (List.of("factors","normalization-factors","type").stream().filter(opts::containsKey).count() > 1)
            throw new IOException("Choose only one normalization input");
        if (!opts.containsKey("counts")) throw new VariantScoreAnalysis.Unavailable("Supply --counts counts.tsv");
        Double prior = opts.containsKey("beta-prior-var") ? number(opts.get("beta-prior-var"),"beta-prior-var") : null;
        if (prior != null && prior <= 0) throw new IOException("Use a positive prior variance");
        var inputs = new LinkedHashMap<String,Pin>();
        for (String key : FILES) {
            if (!opts.containsKey(key)) continue;
            var pin = input(opts,key);
            inputs.put(key,pin);
            meta.put(key+"_sha256",pin.sha256());
        }

        var data = Deseq2NormalizationCli.counts(inputs.get("counts").path(),Deseq2SizeFactors.Limits.defaults());
        var groups = Deseq2VstCli.groupCodes(inputs,data.samples(),meta);
        double[] sf;
        double[][] offsets = null;
        if (inputs.containsKey("normalization-factors")) {
            offsets = offsets(inputs.get("normalization-factors").path(),data);
            // The bridge transports sample groups separately from column offsets.
            sf = new double[data.samples().size()];
            Arrays.fill(sf,1);
            meta.put("normalization","supplied gene-by-sample factors");
        } else if (!supplied && !inputs.containsKey("factors")) {
            String type = opts.getOrDefault("type","ratio");
            if (!Set.of("ratio","poscounts").contains(type)) throw new IOException("Use ratio or poscounts");
            sf = new double[data.samples().size()];
            Arrays.fill(sf,1);
            meta.put("normalization","DESeq2 "+type);
        } else {
            sf = Deseq2VstCli.sizeFactors(opts,inputs,data,meta);
        }
        double[] intercept = inputs.containsKey("intercepts")
                ? vector(inputs.get("intercepts").path(),data.genes(),"intercept") : null;
        double[] dispersion;
        if (supplied) {
            dispersion = vector(inputs.get("dispersions").path(),data.genes(),"dispersion");
            meta.put("actual_fit","supplied");
            warnings.add("WARNING. Confirm fitted dispersions and normalization match these genes and samples.");
        } else {
            Deseq2TrendFit.rlog(opts,dir,data,sf,offsets,groups,meta,warnings);
            Path fitted = dir.resolve("disp-fit.txt");
            dispersion = vector(fitted,data.genes(),null);
            Files.delete(fitted);
            if (!opts.get("fit").equals(meta.get("actual_fit")))
                warnings.add("WARNING. DESeq2 changed the requested fit to " + meta.get("actual_fit")
                        + ". Check fit-messages.txt before use.");
        }
        var fit = offsets == null
                ? Deseq2Rlog.transform(data.values(),sf,dispersion,intercept,prior)
                : Deseq2Rlog.transformWithOffsets(data.values(),offsets,dispersion,intercept,prior);
        if (offsets == null) Deseq2VstCli.writeFactors(dir,data,sf);
        if (!supplied) Deseq2TrendFit.replay(dir,opts,meta,warnings,fit.iterations(),intercept,prior);
        Path replay = dir.resolve("replayed.txt");
        boolean replayed = !supplied && Arrays.stream(fit.iterations()).anyMatch(n -> n == 100);
        int limited = 0, omitted = 0;
        double maxChange = 0;
        try (var upstream = replayed ? Files.newBufferedReader(replay) : null;
             var original = replayed ? Files.newBufferedWriter(dir.resolve("last-iterate.tsv")) : null;
             var matrix = Files.newBufferedWriter(dir.resolve("rlog.tsv"));
             var baseline = Files.newBufferedWriter(dir.resolve("intercepts.tsv"));
             var dispersions = Files.newBufferedWriter(dir.resolve("dispersions.tsv"));
             var diagnostics = Files.newBufferedWriter(dir.resolve("fit.tsv"))) {
            matrix.write("feature_id\t"+String.join("\t",data.samples())+"\n");
            baseline.write("gene\tintercept\n");
            dispersions.write("gene\tdispersion\n");
            diagnostics.write("gene\titerations\tstatus\tsource\tmax_abs_change\n");
            if (replayed)
                original.write("gene\tintercept\t"+String.join("\t",data.samples())+"\n");
            for (int i = 0; i < data.genes().size(); i++) {
                String id = data.genes().get(i);
                double change = 0;
                boolean replaced = replayed && fit.iterations()[i] == 100;
                if (replaced) {
                    String line = upstream.readLine();
                    String[] f = line == null ? new String[0] : line.split("\t",-1);
                    if (f.length != sf.length+2 || !f[0].equals(Integer.toString(i+1)))
                        throw new IOException("Unexpected DESeq2 limit-row result at "+id);
                    original.write(id+"\t"+fit.intercept()[i]);
                    fit.intercept()[i] = number(f[1],"DESeq2 intercept");
                    for (int j = 0; j < sf.length; j++) {
                        double initial = fit.values()[i][j];
                        original.write("\t"+initial);
                        double result = number(f[j+2],"DESeq2 last estimate");
                        change = Math.max(change,Math.abs(initial-result));
                        fit.values()[i][j] = result;
                    }
                    original.write('\n');
                    maxChange = Math.max(maxChange,change);
                }
                matrix.write(id);
                for (double x : fit.values()[i]) matrix.write("\t"+x);
                matrix.write('\n');
                double a = fit.intercept()[i];
                baseline.write(id+"\t"+(Double.isFinite(a) ? Double.toString(a) : "-Inf")+"\n");
                dispersions.write(id+"\t"+(Double.isNaN(dispersion[i]) ? "NA" : Double.toString(dispersion[i]))+"\n");
                int steps = fit.iterations()[i];
                String status = "ok";
                if (steps == 0) {
                    omitted++;
                    status = intercept == null ? "all_zero" : "masked";
                } else if (steps == 100) {
                    limited++;
                    status = "iteration_limit";
                }
                diagnostics.write(id+"\t"+steps+"\t"+status+"\t"+(replaced ? "DESeq2" : "Java")
                        +"\t"+(replaced ? Double.toString(change) : "NA")+"\n");
            }
            if (replayed && upstream.readLine() != null) throw new IOException("Extra rows from DESeq2 replay");
        }
        if (replayed) {
            Files.delete(replay);
            meta.put("max_replay_change",maxChange);
        }
        Files.writeString(dir.resolve("prior.tsv"),"beta_prior_var\n"+fit.betaPriorVar()+"\n");
        for (var pin : inputs.values()) {
            pin.check();
            if (!FollowupSupport.hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during rlog");
            pin.check();
        }
        meta.put("engine","Java rlog, DESeq2 1.52.0");
        meta.put("genes",data.genes().size());
        meta.put("samples",sf.length);
        meta.put("omitted_rows",omitted);
        meta.put("iteration_limit",limited);
        meta.put("sparse",fit.sparse());
        meta.put("fixed_intercepts",intercept != null);
        meta.put("prior_estimated",prior == null);
        meta.put("beta_prior_var",fit.betaPriorVar());
        warnings.add("WARNING. Use rlog.tsv for exploration. Keep raw counts and the original design for inference.");
        if (fit.sparse()) warnings.add("WARNING. One sample accounts for over 90% of normalized counts in more"
                + " than 10% of genes totaling over 100. Review sparsity and consider a variance stabilizing transformation.");
        if (limited > 0) warnings.add("WARNING. " + limited + " rows reached a fit limit. Last estimates retained."
                + " Inspect iteration_limit in fit.tsv before interpreting these rows.");
        if (replayed) warnings.add("WARNING. DESeq2 supplied the last estimates for limit rows. They remain"
                + " unconverged. Review last-iterate.tsv for Java estimates and fit.tsv for changes. Maximum change "+maxChange+".");
        if (limited > 0 && supplied) warnings.add("WARNING. Limit estimates can be sensitive to rounding."
                + " Compare with the original DESeq2 fit before using these rows.");
        if (intercept != null && omitted > 0) warnings.add("WARNING. " + omitted
                + " fixed -Inf intercepts give zero output even for new positive counts. Review masked rows in fit.tsv.");
        if (intercept != null && prior == null) warnings.add("WARNING. Prior re-estimated. Supply the training"
                + " --beta-prior-var as well as --intercepts to freeze both.");
    }

    private static double[] vector(Path file, List<String> genes, String key) throws IOException {
        boolean indexed = key != null;
        boolean baseline = "intercept".equals(key);
        double[] out = new double[genes.size()];
        try (var input = Files.newBufferedReader(file)) {
            if (indexed && !("gene\t"+key).equals(input.readLine())) throw new IOException("Expected gene and "+key);
            for (int i = 0; i < out.length; i++) {
                String line = input.readLine();
                if (line == null) throw new IOException("Missing row for "+genes.get(i));
                if (indexed) {
                    String[] fields = line.split("\t",-1);
                    if (fields.length != 2 || !fields[0].equals(genes.get(i)))
                        throw new IOException("Check gene order for "+key+" at "+genes.get(i));
                    line = fields[1];
                }
                if (baseline && line.equals("-Inf")) out[i] = Double.NEGATIVE_INFINITY;
                else if (!baseline && line.equals("NA")) out[i] = Double.NaN;
                else out[i] = number(line,baseline ? "intercept" : "dispersion");
            }
            if (input.readLine() != null) throw new IOException("Extra gene rows in "+file);
        }
        return out;
    }

    private static double[][] offsets(Path path, Deseq2NormalizationCli.Counts data) throws IOException {
        double[][] out = new double[data.genes().size()][data.samples().size()];
        try (var reader = Files.newBufferedReader(path)) {
            if (!("gene\t"+String.join("\t",data.samples())).equals(reader.readLine()))
                throw new IOException("Normalization factor columns must match the count header");
            for (int i = 0; i < out.length; i++) {
                String line = reader.readLine();
                String[] fields = line == null ? new String[0] : line.split("\t",-1);
                if (fields.length != out[i].length+1 || !fields[0].equals(data.genes().get(i)))
                    throw new IOException("Check normalization factor order at "+data.genes().get(i));
                for (int j = 0; j < out[i].length; j++) {
                    out[i][j] = number(fields[j+1],"normalization factor");
                    if (out[i][j] <= 0) throw new IOException("Supply positive normalization factors");
                }
            }
            if (reader.readLine() != null) throw new IOException("Extra normalization factor rows");
        }
        return out;
    }
}
