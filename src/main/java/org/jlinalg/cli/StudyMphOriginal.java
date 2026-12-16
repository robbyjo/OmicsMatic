/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Original univariate MPH on Linux, pinned to the two R038 releases. */
final class StudyMphOriginal {
    private StudyMphOriginal() {}
    private static final Map<String,String> DIGEST = Map.of(
        "0.53.2","66644e449f692a572fba16fd792fcf5bb63d83e11ec949e357a162e1d6ee996b",
        "0.54.0","d08e28a026baf6ccda9696a71a53230e656998c897bd073f798b7f51e570a06b");

    static void run(StudyGrms data, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String release = FollowupSupport.required(opts,"release");
        if (!DIGEST.containsKey(release)) throw new IOException("Choose MPH --release 0.53.2 or 0.54.0");
        var exe = input(opts,"binary");
        if (!DIGEST.get(release).equals(exe.sha256()) || !Files.isExecutable(exe.path()))
            throw new VariantScoreAnalysis.Unavailable("Install the official MPH "+release+
                    " x86-64 Linux executable. Check --binary and --release. See docs/trait-models.md");
        int vectors = positive(opts.getOrDefault("vectors","100"),"vectors");
        int seed = positive(opts.getOrDefault("seed","42"),"seed");
        int limit = positive(opts.getOrDefault("iterations","20"),"iterations");
        int threads = positive(opts.getOrDefault("threads","1"),"threads");
        int timeout = positive(opts.getOrDefault("timeout-seconds","3600"),"timeout-seconds");
        double start = number(opts.getOrDefault("start","0.5"),"start");
        double tol = number(opts.getOrDefault("tolerance","0.01"),"tolerance");
        if (!(tol>0 && start>0 && start<=1))
            throw new IOException("MPH requires positive tolerance and 0 < start <= 1. For zero-start MINQUE use study-stats he");
        var prefixes = new ArrayList<String>();
        for (var s : data.strata()) {
            String prefix = s.prefix().toString();
            if (prefix.matches("(?s).*[\\s,].*"))
                throw new IOException("MPH requires GRM paths without spaces or commas");
            prefixes.add(prefix);
        }
        Path list = dir.resolve("prefixes.txt"), csv = dir.resolve("input.csv"), log = dir.resolve("mph.log");
        List<String> args = new ArrayList<>(List.of(exe.path().toString(),"--reml","--grm_list","prefixes.txt",
                "--phenotype_file","input.csv","--trait_names","trait","--num_iterations",Integer.toString(limit),
                "--heritability",Double.toString(start),"--num_random_vectors",Integer.toString(vectors),
                "--seed",Integer.toString(seed),"--tolerance",Double.toString(tol),"--num_threads",Integer.toString(threads),
                "--output_file","mph"));
        List<String> adjust = new ArrayList<>();
        for (int j=1; j<data.design()[0].length; j++) adjust.add("c"+j);
        if (!adjust.isEmpty())
            args.addAll(List.of("--covariate_file","input.csv","--covariate_names",String.join(",",adjust)));
        manifest.put("mph_sha256",exe.sha256());
        manifest.put("release",release);
        manifest.put("arguments",new ArrayList<>(args.subList(1,args.size())));
        int exit;
        try {
            Files.write(list,prefixes);
            try (var w = Files.newBufferedWriter(csv)) {
                w.write("id,trait");
                for (String key : adjust) w.write(","+key);
                w.newLine();
                for (int i=0; i<data.ids().size(); i++) {
                    String id = data.ids().get(i);
                    if (!id.matches("[A-Za-z0-9_.:-]+"))
                        throw new IOException("Supply simple ASCII IDs for the MPH phenotype CSV");
                    w.write(id+","+data.y()[i]);
                    for (int j=1; j<data.design()[i].length; j++) w.write(","+data.design()[i][j]);
                    w.newLine();
                }
            }
            exit = process(args,log,dir,timeout);
        } finally {
            Files.deleteIfExists(csv);
            Files.deleteIfExists(list);
        }
        exe.check();
        String text = Files.readString(log);
        String lower = text.toLowerCase(Locale.ROOT);
        Path result = dir.resolve("mph.mq.vc.csv");
        if (exit!=0 || lower.contains("error:") || !text.contains("Version "+release+" (")
                || !text.contains("Completed REML/MINQUE.") || !Files.isRegularFile(result))
            throw new IOException("MPH did not produce a complete fit. Check input, runtime and options. "
                    +diagnostic(log));
        if (lower.contains("not converged"))
            throw new IOException("MPH did not converge. Check strata and increase --iterations. Use study-stats he for one step");
        for (String line : text.lines().toList())
            if (line.toLowerCase(Locale.ROOT).contains("warning")) warnings.add(line);
        warnings.add("MPH products contain individual-level residuals and local paths. Keep the output directory private.");
        summarize(data,prefixes,result,dir,warnings);
    }

    private static void summarize(StudyGrms data, List<String> prefixes, Path result, Path dir,
                                  List<String> warnings) throws IOException {
        // MPH repeats GRM labels in the covariance and enrichment blocks. Use positional fields.
        try (var reader = CSVFormat.DEFAULT.parse(Files.newBufferedReader(result));
             var out = VariantScoreAnalysis.output(dir,"results.tsv","component","variance","se_variance",
                     "fraction","se_fraction")) {
            var rows = reader.iterator();
            List<String> header = List.of("trait_x","trait_y","vc_name","m","var","seV","pve","seP");
            if (!rows.hasNext()) throw new IOException("Empty MPH variance table");
            var first = rows.next();
            if (first.size()<8 || !first.toList().subList(0,8).equals(header))
                throw new IOException("Unexpected MPH variance columns");
            int i = 0;
            for (; rows.hasNext(); i++) {
                var r = rows.next();
                if (i>prefixes.size() || r.size()!=first.size() || !r.get(0).equals("trait") ||
                        !r.get(1).equals("trait") || !r.get(2).equals(i==prefixes.size() ? "err" : prefixes.get(i)))
                    throw new IOException("MPH component order or trait mismatch");
                String name = i==prefixes.size() ? "err" : data.strata().get(i).name();
                double v = number(r.get(4),"var"), sv = number(r.get(5),"seV");
                double ratio = number(r.get(6),"pve"), sr = number(r.get(7),"seP");
                if (sv<0 || sr<0) throw new IOException("Invalid MPH standard errors");
                if (v<0) warnings.add("MPH estimated a negative component for "+name);
                out.printRecord(name,v,sv,ratio,sr);
            }
            if (i!=prefixes.size()+1) throw new IOException("Incomplete MPH variance table");
        }
    }
}
