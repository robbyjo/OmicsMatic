/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

import static org.jlinalg.cli.FollowupSupport.*;

/** Haplotype-aware comparison with the two published RTG Tools releases. */
public final class RtgEvalCli {
    private RtgEvalCli() {}
    private static final String HELP = """
            rtg-eval --rtg-jar RTG.jar --baseline truth.vcf.gz --calls query.vcf.gz
              (--reference ref.fa | --template ref.sdf) --out NEW
              [--regions confidence.bed] [--score GQ|QUAL] [--threads 1..64]
              [--locus NAME --tool NAME --sample NAME]
            Use matching single-sample, sorted VCFs from the same assembly. Plain and gzip
            files are accepted. RTG evaluation regions (-e) allow matches across boundaries.
            For P247 use RTG 3.12.1, prepared VCFs, the locus BED and default GQ scoring.
            All three labels enable varcall.tsv at thresholds 0, 1 and 10 for completed curves.
            RTG 3.8.4 was listed for R047. Its specific command is unknown.
            Check WARNINGS.md and analysis-status.json. Compare baseline and call TP separately.
            SKIP3 means missing prerequisites. FAIL2 means invalid input or a failed comparison.
            """;
    private static final Map<String,String> RELEASES = Map.of(
            "fe560a3f2c939f2011e2b10d9dbece657aa45974cc78d3dcc25fd37233aa37b4","3.12.1",
            "d65156aa7958f167f22a0f67f5a01cba869943f31fb0f2118b101b05c984be73","3.8.4");
    private static final List<String> TAGS = List.of("locus","tool","sample");
    private static final String FIELD_NAMES =
            "Threshold True-pos-baseline True-pos-call False-pos False-neg Precision Sensitivity F-measure";

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args,Set.of("rtg-jar","baseline","calls","reference","template","regions",
                    "score","threads","locus","tool","sample","out"));
            if (opts.containsKey("template") && Files.isDirectory(Path.of(opts.get("template")))) {
                // Resolve the nearest existing parent before creating even a diagnostics directory.
                Path ancestor = Path.of(required(opts,"out")).toAbsolutePath().normalize();
                while (ancestor != null && Files.notExists(ancestor)) ancestor = ancestor.getParent();
                if (ancestor == null || ancestor.toRealPath().startsWith(Path.of(opts.get("template")).toRealPath())) {
                    err.println("FAIL2. Choose an output directory outside the reference SDF.");
                    return 2;
                }
            }
            int[] exit = {0};
            List<String> alerts = new ArrayList<>();
            externalTransaction(opts,"rtg-eval",(dir,meta) -> {
                try {
                    compare(opts,dir,meta,alerts);
                } catch (MissingPrerequisite missing) {
                    exit[0] = 3;
                    alerts.add("SKIP3. ANALYSIS SKIPPED. " + missing.getMessage());
                } catch (IllegalArgumentException issue) {
                    exit[0] = 2;
                    alerts.add("FAIL2. ANALYSIS FAILED. " + issue.getMessage());
                } catch (Exception problem) {
                    exit[0] = 2;
                    if (problem instanceof InterruptedException) Thread.currentThread().interrupt();
                    alerts.add("FAIL2. ANALYSIS FAILED. Check file format, disk space, permissions and rtg.log.");
                }
                if (exit[0] != 0) {
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    Files.deleteIfExists(dir.resolve("varcall.tsv"));
                    Path partial = dir.resolve("eval");
                    if (Files.exists(partial)) {
                        try (var output = Files.walk(partial)) {
                            for (Path p : output.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(p);
                        }
                    }
                }
                String state = exit[0] == 2 ? "failed" : exit[0] == 3 ? "skipped"
                        : Boolean.TRUE.equals(meta.get("no_result")) ? "no_result" : "completed";
                meta.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\""+state+"\",\"exit_code\":"+exit[0]+"}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# RTG comparison — "+state+"\n\n"
                        +String.join("\n\n",alerts)+"\n");
            });
            alerts.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json. Keep logs and sample results private.");
            return exit[0];
        } catch (Exception failure) {
            String message = failure.getMessage();
            if (failure instanceof IOException && message != null && message.startsWith("OUTPUT PUBLICATION FAILED."))
                err.println("FAIL2. " + message);
            else err.println("FAIL2. Check rtg-eval --help and choose a new writable output directory.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static final class MissingPrerequisite extends IOException {
        private static final long serialVersionUID = 1L;
        MissingPrerequisite(String message) { super(message); }
    }

    private static Path file(Map<String,String> o, String key) throws IOException {
        String value = o.getOrDefault(key,"");
        if (value.isBlank() || !Files.isRegularFile(Path.of(value)) || !Files.isReadable(Path.of(value)))
            throw new MissingPrerequisite(key.equals("rtg-jar")
                    ? "Supply --rtg-jar from RTG Tools 3.12.1 or 3.8.4 where installation is permitted."
                    : "Supply a readable --" + key + " file.");
        return Path.of(value).toRealPath();
    }

    private static void execute(Path tmp, Path jar, String... args) throws Exception {
        String binary = File.separatorChar == '\\' ? "java.exe" : "java";
        var cmd = new ArrayList<>(List.of(Path.of(System.getProperty("java.home"),"bin",binary).toString(),
                "-Xmx2g","-Dusage=false","-Dtalkback=false","-Djava.io.tmpdir="+tmp,
                "-Duser.language=en","-Duser.country=US","-jar",jar.toString()));
        cmd.addAll(Arrays.asList(args));
        var job = new ProcessBuilder(cmd).directory(tmp.toFile()).redirectErrorStream(true)
                .redirectOutput(ProcessBuilder.Redirect.appendTo(tmp.getParent().resolve("rtg.log").toFile()));
        for (String key : List.of("JAVA_TOOL_OPTIONS","JDK_JAVA_OPTIONS","_JAVA_OPTIONS","CLASSPATH"))
            job.environment().remove(key);
        Process child = job.start();
        try {
            child.getOutputStream().close();
            require(child.waitFor() == 0,"RTG "+args[0]+" failed. Check rtg.log, inputs and reference contig names.");
        } finally {
            if (child.isAlive()) child.destroyForcibly().waitFor();
        }
    }

    private static InputStream decompressed(Path path) throws IOException {
        BufferedInputStream in = new BufferedInputStream(Files.newInputStream(path));
        try {
            in.mark(2);
            boolean gzip = in.read() == 31 && in.read() == 139;
            in.reset();
            return gzip ? new GZIPInputStream(in,65536) : in;
        } catch (IOException e) {
            in.close();
            throw e;
        }
    }

    private static void unpack(Path input, Path dest) throws IOException {
        try (var in = decompressed(input)) { Files.copy(in,dest); }
    }

    private static String prepareVcf(Path tmp, Path jar, Path input, String name) throws Exception {
        Path staged = tmp.resolve(name);
        unpack(input,staged);
        String sample;
        try (BufferedReader reader = Files.newBufferedReader(staged)) {
            String line;
            do { line = reader.readLine(); } while (line != null && line.startsWith("##"));
            require(line != null && line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"),
                    "Supply a VCF with a sample column for " + name + ".");
            String[] columns = line.split("\t",-1);
            require(columns.length == 10 && !columns[9].isBlank(),"Use one sample per VCF.");
            sample = columns[9];
        }
        execute(tmp,jar,"bgzip",name);
        execute(tmp,jar,"index",name+".gz");
        return sample;
    }

    private static String templateHash(Path sdf, Path dir) throws IOException {
        require(!dir.toRealPath().startsWith(sdf),"Choose output outside the SDF reference directory.");
        var digest = new TreeMap<String,String>();
        try (var files = Files.walk(sdf)) {
            for (Path path : files.toList()) {
                require(!Files.isSymbolicLink(path),"Supply an SDF without linked entries.");
                if (Files.isRegularFile(path)) digest.put(sdf.relativize(path).toString(),hash(path));
            }
        }
        require(!digest.isEmpty(),"Empty SDF directory. Supply an RTG DNA template.");
        var marker = Files.createTempFile(dir,"sdf-",".sha256");
        try {
            var lines = new ArrayList<String>();
            digest.forEach((name,h) -> lines.add(h+"  "+name));
            Files.write(marker,lines,StandardCharsets.UTF_8);
            return hash(marker);
        } finally { Files.deleteIfExists(marker); }
    }

    private static void compare(Map<String,String> o, Path dir, Map<String,Object> meta, List<String> alerts)
            throws Exception {
        require(o.containsKey("reference") != o.containsKey("template"),
                "Supply either --reference FASTA or --template SDF.");
        String score = o.getOrDefault("score","GQ");
        require(Set.of("GQ","QUAL").contains(score),"Choose --score GQ or QUAL.");
        int threads = integer(o,"threads",1,1,64);
        boolean tagged = TAGS.stream().anyMatch(o::containsKey);
        if (tagged) {
            require(score.equals("GQ"),"The P247 thresholds require GQ scoring.");
            require(TAGS.stream().allMatch(t -> o.getOrDefault(t,"").matches("[A-Za-z0-9_+-]+")),
                    "Supply --locus, --tool and --sample together using letters, numbers, +, - or _.");
        }
        Path source = file(o,"rtg-jar");
        String signature = hash(source);
        String release = RELEASES.get(signature);
        require(release != null, "Unrecognized RTG.jar. Use the unmodified 3.12.1 or 3.8.4 no-JRE release.");
        meta.put("rtg_version",release);
        meta.put("vcf_score",score);
        meta.put("threads",threads);
        var paths = new LinkedHashMap<String,Path>();
        paths.put("rtg-jar",source);
        for (String key : List.of("baseline","calls","reference","regions"))
            if (o.containsKey(key) || key.equals("baseline") || key.equals("calls")) paths.put(key,file(o,key));
        var hashes = new LinkedHashMap<String,String>();
        for (var item : paths.entrySet()) hashes.put(item.getKey(),hash(item.getValue()));
        meta.put("input_sha256",hashes);
        Path tmp = Files.createTempDirectory(dir,"compare-");
        try {
            Path jar = Files.copy(source,tmp.resolve("RTG.jar"));
            require(hash(jar).equals(signature),"RTG.jar changed during setup. Restore the release.");
            Path sdf;
            if (o.containsKey("template")) {
                Path value = Path.of(required(o,"template"));
                if (!Files.isDirectory(value)) throw new MissingPrerequisite("Supply a readable RTG SDF template.");
                sdf = value.toRealPath();
                hashes.put("template",templateHash(sdf,dir));
            } else {
                unpack(paths.get("reference"),tmp.resolve("ref.fa"));
                execute(tmp,jar,"format","-o","ref.sdf","ref.fa");
                sdf = tmp.resolve("ref.sdf");
            }
            String base = prepareVcf(tmp,jar,paths.get("baseline"),"base.vcf");
            String calls = prepareVcf(tmp,jar,paths.get("calls"),"calls.vcf");
            if (!base.equals(calls)) alerts.add("SAMPLE NAMES DIFFER. Confirm that both files describe the same individual.");
            var args = new ArrayList<>(List.of("vcfeval","-b","base.vcf.gz","-c","calls.vcf.gz",
                    "-t",sdf.toString(),"-o","eval","-T",Integer.toString(threads)));
            if (paths.containsKey("regions")) {
                unpack(paths.get("regions"),tmp.resolve("locus.bed"));
                args.addAll(List.of("-e","locus.bed"));
            } else alerts.add("No evaluation BED supplied. Check that baseline and calls cover the same regions.");
            if (score.equals("QUAL")) args.addAll(List.of("-f","QUAL"));
            execute(tmp,jar,args.toArray(String[]::new));
            for (var item : paths.entrySet())
                require(hashes.get(item.getKey()).equals(hash(item.getValue())),
                        "Inputs changed during comparison. Retry with stable files.");
            if (o.containsKey("template")) require(hashes.get("template").equals(templateHash(sdf,dir)),
                    "Template changed during comparison. Use a stable SDF.");
            Path eval = tmp.resolve("eval"), summary = tmp.resolve("summary.tsv");
            for (String name : List.of("done","summary.txt","tp.vcf.gz","tp-baseline.vcf.gz","fp.vcf.gz",
                    "fn.vcf.gz","weighted_roc.tsv.gz","snp_roc.tsv.gz","non_snp_roc.tsv.gz"))
                require(Files.isRegularFile(eval.resolve(name)),"Incomplete RTG result. Check rtg.log and free space.");
            long n = summarize(eval.resolve("summary.txt"),summary);
            meta.put("no_result",n==0);
            if (n==0) alerts.add("NO_RESULT. No baseline variants for comparison. Check the evaluation BED and VCF filters.");
            if (Files.readString(summary).contains("NaN")) alerts.add("Undefined metrics. Inspect zero denominators in summary.tsv.");
            boolean warning;
            try (var lines = Files.lines(dir.resolve("rtg.log"))) {
                warning = lines.anyMatch(s -> s.matches("(?i).*(not thresholded|missing or invalid|does not contain|skipp|ignored|warning|unprocessed|could not select|could not maximize).*"));
            }
            if (warning) alerts.add("RTG WARNING. Read rtg.log for missing scores, skipped calls or threshold limitations.");
            if (tagged) {
                RtgEvalThresholds.write(eval,tmp.resolve("varcall.tsv"),o.get("locus"),o.get("tool"),o.get("sample"));
                alerts.add("P247 0/1/10 cutoffs use the last qualifying ROC row. Missing scores count as infinity.");
            }
            if (release.equals("3.8.4"))
                alerts.add("R047 lists RTG Tools 3.8.4. Its original subcommand remains unknown. P247 used 3.12.1.");
            alerts.add("Read summary.tsv and eval/summary.txt. Baseline and call TP counts can differ. "
                    + "None is unthresholded. Review reference assembly, confidence regions and sample identity.");
            // Publish the completed set in a single transaction. Nothing from a failed run is a result.
            for (String f : List.of("summary.tsv","varcall.tsv","eval")) {
                if (Files.exists(tmp.resolve(f))) Files.move(tmp.resolve(f),dir.resolve(f));
            }
        } finally {
            try (var files = Files.walk(tmp)) {
                for (Path p : files.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(p);
            }
        }
    }

    static long summarize(Path original, Path output) throws IOException {
        List<String> lines = Files.readAllLines(original).stream().map(String::strip).filter(s -> !s.isEmpty()).toList();
        final String header = "threshold\ttp_base\ttp_call\tfp\tfn\tprecision\trecall\tf1\n";
        if (lines.equals(List.of("0 total baseline variants, no summary statistics available"))) {
            Files.writeString(output,header,StandardOpenOption.CREATE_NEW);
            return 0;
        }
        if (lines.size() < 3 || lines.size() > 4 || !lines.get(0).replaceAll("\\s+"," ").equals(FIELD_NAMES)
                || !lines.get(1).matches("-+")) throw new IOException("Unexpected RTG summary format");
        StringBuilder table = new StringBuilder(header);
        boolean unthresholded = false;
        long count = 0;
        for (String line : lines.subList(2,lines.size())) {
            String[] row = line.split("\\s+");
            if (row.length != 8 || unthresholded) throw new IOException("Unexpected RTG row or order");
            unthresholded = row[0].equals("None");
            try {
                if (!unthresholded && !Double.isFinite(Double.parseDouble(row[0])))
                    throw new IOException("Invalid RTG threshold");
                for (int i=1;i<=4;i++) {
                    long value = Long.parseLong(row[i]);
                    if (value < 0) throw new IOException("Negative RTG count");
                    if (unthresholded) count = Math.addExact(count,value);
                }
                for (int i=5;i<8;i++) {
                    double v = Double.parseDouble(row[i]);
                    if (!(v>=0 && v<=1) && !row[i].equals("NaN")) throw new IOException("Invalid RTG metric");
                }
            } catch (NumberFormatException | ArithmeticException e) {
                throw new IOException("Invalid RTG number",e);
            }
            table.append(String.join("\t",row)).append('\n');
        }
        if (!unthresholded) throw new IOException("Missing unthresholded RTG counts");
        Files.writeString(output,table.toString(),StandardOpenOption.CREATE_NEW);
        return count;
    }
}
