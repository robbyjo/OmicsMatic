/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

/** Per-individual P109 comparison. Direction is supplied explicitly by the user. */
final class GrapeBenchmark {
    private GrapeBenchmark() {}
    private static final Pattern ID = Pattern.compile("(?:<|,)ID=([^,>]+)");
    private static final Pattern LENGTH = Pattern.compile("(?:<|,)length=([0-9]+)(?:,|>)");
    private record Header(String sample, Map<String,Long> lengths) {}

    private static Header inspect(Path vcf) throws IOException {
        var lengths = new HashMap<String,Long>();
        String sample = null;
        try (var in = FollowupSupport.textReader(vcf)) {
            for (String s; (s = in.readLine()) != null;) {
                if (sample == null && s.startsWith("##")) {
                    if (s.startsWith("##contig=<")) {
                        var id = ID.matcher(s);
                        var length = LENGTH.matcher(s);
                        if (!id.find() || !length.find() || Long.parseLong(length.group(1)) <= 0
                                || lengths.put(id.group(1),Long.valueOf(length.group(1))) != null)
                            throw new IOException("Supply unique VCF contigs with positive lengths");
                    }
                    continue;
                }
                String[] f = s.split("\t",-1);
                if (sample == null) {
                    if (f.length != 10 || f[9].isBlank() || f[9].equals(".")
                            || !s.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                        throw new IOException("Select exactly one individual per VCF before benchmarking");
                    sample = f[9];
                } else {
                    if (f.length != 10 || f[4].contains(",") || f[4].equals(".") || f[4].isBlank()
                            || f[3].isBlank() || !lengths.containsKey(f[0]) || !f[8].split(":",2)[0].equals("GT"))
                        throw new IOException("Check contigs, GT and biallelic records. Split multiallelic sites before comparison");
                    long pos = Long.parseLong(f[1]);
                    if (pos <= 0 || pos > lengths.get(f[0])) throw new IOException("VCF position outside contig");
                }
            }
        }
        if (sample == null || lengths.isEmpty()) throw new IOException("Missing VCF contigs or sample");
        return new Header(sample,lengths);
    }

    static String validate(Path base, Path comp, Path bed) throws IOException {
        if (Files.isSameFile(base,comp)) throw new IOException("Choose two distinct VCFs");
        Header a = inspect(base), b = inspect(comp);
        if (!a.sample().equals(b.sample())) throw new IOException("Use matching sample IDs for one individual");
        for (var e : a.lengths().entrySet())
            if (b.lengths().containsKey(e.getKey()) && !e.getValue().equals(b.lengths().get(e.getKey())))
                throw new IOException("Conflicting VCF contig lengths");
        var ends = new HashMap<String,Long>();
        try (var in = Files.newBufferedReader(bed)) {
            for (String s; (s = in.readLine()) != null;) {
                if (s.startsWith("#")) continue;
                String[] f = s.split("\t",-1);
                if (f.length < 3 || !a.lengths().containsKey(f[0]) || !b.lengths().containsKey(f[0]))
                    throw new IOException("Use a plain BED with contigs declared in both VCFs");
                long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                if (start < ends.getOrDefault(f[0],0L) || end <= start || end > a.lengths().get(f[0]))
                    throw new IOException("Check BED bounds, order and overlaps");
                ends.put(f[0],end);
            }
        }
        if (ends.isEmpty()) throw new IOException("Supply at least one confident region");
        return a.sample();
    }

    static List<String> command(String exe) {
        return List.of(exe,"bench","-b","base.vcf.gz","-c","comp.vcf.gz","--includebed","regions.bed",
                "--pick","multi","-r","1000","-C","1000","-O","0.0","-p","0.0","-P","0.3",
                "-s","50","-S","15","--sizemax","100000","-o","benchmark");
    }

    static boolean run(SvimAsmRuntime runtime, Map<String,String> options, Map<String,Object> manifest,
                       Path output, List<String> warnings) throws IOException, InterruptedException {
        Path base = Path.of(FollowupSupport.required(options,"base"));
        Path comp = Path.of(FollowupSupport.required(options,"comp"));
        Path bed = Path.of(FollowupSupport.required(options,"regions"));
        var a = runtime.link(base,base.toString().endsWith(".gz") ? "a.vcf.gz" : "a.vcf");
        var b = runtime.link(comp,comp.toString().endsWith(".gz") ? "b.vcf.gz" : "b.vcf");
        var regions = runtime.link(bed,"regions.bed");
        manifest.put("sample",validate(a,b,regions));
        manifest.put("original_multimatch_option_supported",false);
        warnings.add("WARNING. P109 lists --multimatch. Truvari 4.1.0 rejects it. This comparison uses --pick multi. " +
                "Confirm the baseline direction and confident intervals. Truvari 4.1.0 adds one to BED ends internally. Review boundary calls. No GIAB stratification was applied.");
        runtime.sort(a.getFileName().toString(),"base.vcf.gz","base");
        runtime.sort(b.getFileName().toString(),"comp.vcf.gz","comp");
        runtime.run(command(runtime.executable),"bench",false);
        Path results = runtime.work.resolve("benchmark");
        for (String name : List.of("tp-base","tp-comp","fn","fp")) {
            SvimAsmRuntime.requireOutput(results.resolve(name+".vcf.gz"));
            SvimAsmRuntime.requireOutput(results.resolve(name+".vcf.gz.tbi"));
        }
        SvimAsmRuntime.requireOutput(results.resolve("params.json"));
        SvimAsmRuntime.requireOutput(results.resolve("summary.json"));
        boolean valid = TruvariMetrics.summarize(results.resolve("summary.json"),output.resolve("metrics.tsv"));
        Files.move(results,output.resolve("benchmark"));
        return valid;
    }
}
