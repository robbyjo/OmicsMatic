/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Original iC10 classifier, plus a separate Java audit of published P042 labels. */
final class Ic10Cli {
    private Ic10Cli() {}

    static final String HELP = """
            ic10 --cn COPY.tsv [--expression EXP.tsv] --out NEW
            ic10 --expression EXP.tsv --out NEW
              Original iC10 in R. Requires iC10TrainingData 2.0.1, pamr 1.57 and impute.
              [--cn-format segments|gene] [--ref hg19|hg18|hg38]
              [--expression-format gene|probe] [--normalize none|scale]
              [--samples exact|intersection] [--seed 25435] [--version auto|2.0.2|2.0.3]
              [--rscript PATH] [--timeout SECONDS]
              Supply log2 copy number ratios. For segments the five tab-separated fields are
              ID chromosome_name loc.start loc.end seg.mean. For matrices use feature and sample IDs.
              Review samples.tsv, model.tsv, predictions.tsv and any WARNINGS.md.
            ic10 --published P042.xlsx --out NEW
              Java only. Audit Table 12 of the published supplement. No sample refit.
              SKIP3 missing input or runtime. FAIL2 invalid data or failed run.
              See docs/literature/ic10.md for setup, interpretation and study limits.
            """;
    private static final Set<String> OPTIONS = Set.of("cn","expression","published","out","cn-format",
            "expression-format","normalize","ref","samples","seed","version","rscript","timeout");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = options(args,OPTIONS);
            boolean published = o.containsKey("published");
            return VariantScoreAnalysis.execute("ic10",published ? "published" : "classify",o,out,err,
                    (dir,meta,warnings) -> {
                        if (published) {
                            if (!Set.of("published","out").containsAll(o.keySet()))
                                throw new IOException("Run --published separately from classification");
                            Pin file = input(o,"published");
                            meta.put("engine","native-java-P042-workbook");
                            Ic10Published.run(file.path(),dir,meta,warnings);
                            file.check();
                        } else classify(o,dir,meta,warnings);
                    });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ic10 --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String key, String... allowed) throws IOException {
        String value = opts.getOrDefault(key,allowed[0]);
        if (!List.of(allowed).contains(value)) throw new IOException("Choose --" + key + " " + String.join("|",allowed));
        return value;
    }

    private static void classify(Map<String,String> o, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        boolean cn = o.containsKey("cn"), exp = o.containsKey("expression");
        if (!cn && !exp) throw new IOException("Supply --cn and/or --expression");
        String format = choice(o,"cn-format","segments","gene");
        if (!cn && o.containsKey("cn-format") || (!cn || !format.equals("segments")) && o.containsKey("ref"))
            throw new IOException("Use --cn-format with --cn and --ref only with segments");
        if (!exp && (o.containsKey("expression-format") || o.containsKey("normalize")))
            throw new IOException("Specify --expression before expression options");
        if (!(cn && exp) && o.containsKey("samples"))
            throw new IOException("--samples applies only to paired inputs");
        String expression = choice(o,"expression-format","gene","probe");
        String reference = choice(o,"ref","hg19","hg18","hg38");
        String normalize = choice(o,"normalize","none","scale");
        String join = choice(o,"samples","exact","intersection");
        String version = choice(o,"version","auto","2.0.2","2.0.3");
        int seed = integer(o,"seed",25435,0,Integer.MAX_VALUE);
        int timeout = integer(o,"timeout",1800,1,Integer.MAX_VALUE);
        Map<String,Pin> files = new LinkedHashMap<>();
        Map<String,String> hashes = new LinkedHashMap<>();
        for (String name : List.of("cn","expression")) if (o.containsKey(name)) {
            var data = input(o,name);
            files.put(name,data);
            hashes.put(name,data.sha256());
        }
        meta.put("engine","original-iC10");
        meta.put("input_sha256",hashes);
        meta.put("seed",seed);
        meta.put("reference",cn && format.equals("segments") ? reference : "not applicable");
        Path worker = dir.resolve("classify.R"), log = dir.resolve("original.log");
        try (var stream = Ic10Cli.class.getResourceAsStream("/org/jlinalg/ic10/classify.R")) {
            if (stream == null) throw new IOException("Restore the JAR containing the iC10 worker");
            Files.copy(stream,worker);
        }
        var command = List.of(executable(o.getOrDefault("rscript","Rscript")),"--vanilla","classify.R",
                cn ? files.get("cn").path().toString() : "-",exp ? files.get("expression").path().toString() : "-",
                format,expression,reference,normalize,Integer.toString(seed),join,version);
        int exit = process(command,log,dir,timeout);
        for (var file : files.values()) file.check();
        if (exit != 0) {
            Path problem = dir.resolve("problem.txt");
            String message = Files.isRegularFile(problem) ? Files.readString(problem).strip() : diagnostic(log);
            if (exit == 3) throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException("iC10 failed. " + message + ". See docs/literature/ic10.md");
        }
        for (String name : List.of("versions.tsv","samples.tsv","model.tsv","centroids.tsv","fitted.tsv",
                "predictions.tsv")) {
            Path p = dir.resolve(name);
            if (!Files.isRegularFile(p) || Files.size(p) == 0) throw new IOException("Missing iC10 output " + name);
        }
        meta.put("samples",validate(dir.resolve("predictions.tsv")));
        Path issues = dir.resolve("issues.txt");
        if (Files.exists(issues)) for (String line : new LinkedHashSet<>(Files.readAllLines(issues)))
            if (!line.isBlank()) warnings.add("WARNING iC10. " + line.strip());
    }

    static int validate(Path file) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var table = open(file,"sample","intclust","p1","p2","p3","p4","p5","p6","p7","p8","p9","p10")) {
            for (var row : table) {
                if (!ids.add(field(row,"sample"))) throw new IOException("Duplicate iC10 prediction");
                int label = positive(field(row,"intclust"),"IntClust");
                double sum = 0, max = 0, selected = -1;
                for (int j=1;j<=10;j++) {
                    double p = number(field(row,"p" + j),"posterior probability");
                    if (p < 0 || p > 1) throw new IOException("Out-of-range iC10 probability");
                    sum += p;
                    max = Math.max(p,max);
                    if (label == j) selected = p;
                }
                if (Math.abs(sum-1) > 1e-10 || selected < max-1e-10)
                    throw new IOException("Inconsistent iC10 class or posterior distribution");
            }
        }
        if (ids.isEmpty()) throw new IOException("No iC10 sample predictions");
        return ids.size();
    }
}
