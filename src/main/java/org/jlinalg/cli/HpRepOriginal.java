/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/** Runs the authors' unmodified chromosome-1 tuning and stage-3 pairwise comparison. */
final class HpRepOriginal {
    private static final String SCRIPT_SHA = "135c84b843791294269b48726e12baf9b04cfbf9e9c91924a9e668ebb29a8b3d";
    private static final String PIN = "e4182f2cd828cfba46c9587a3894f752fafbfa82";
    private static final Set<String> OPTIONS = Set.of("samples", "script", "rscript", "tune-first",
        "tune-second", "chromosomes", "resolution", "range", "seed", "out");
    private static final Set<Integer> RESOLUTIONS = Set.of(5000, 10000, 20000, 25000, 40000, 50000, 80000, 100000);
    private static final Pattern CHOSEN = Pattern.compile("(?m)^Optimized h is ([0-9]+)\\s*$");
    private static final String HELP = """
        hprep original --samples MANIFEST.tsv --script /path/to/HPRep.R --tune-first NAME --tune-second NAME
          --chromosomes N --resolution BP --range BP --seed N --out NEW [--rscript PATH]
        The tab-separated manifest has columns sample, normalized, anchors. Relative paths
        resolve against the manifest. For chromosome-1 smoothing selection, the authors recommend
        a non-replicate pair when available. Use the specified pair to reproduce a study.
        Requires authorized HPRep stage-3 source e4182f2, R, data.table and compressed input support.
        Produces scores.tsv (one row per sample pair/chromosome), tuning.tsv and original.log.
        """;

    private static final String NORM_SHA = "46a152ee504054b28f4e83640415e4a8c49d6ce4dc435b9bda7ef5d0185b7c6a";
    private static final Set<String> NORM_OPTIONS = Set.of("reg-dir","sample","prefix","script","chromosomes",
        "resolution","regression","filter","rscript","out");
    private static final String NORM_HELP = """
        hprep original-normalize --reg-dir DIR --sample ID --script /path/to/normalize_bins.R
          --chromosomes N --resolution BP --out NEW [--regression pospoisson|negbinom]
          [--prefix reg_raw] [--filter FILE] [--rscript PATH]
        For each autosome 1..N supply PREFIX.chrN.ID.and and PREFIX.chrN.ID.xor from source
        preprocessing. The original fits bias models separately per chromosome and stratum.
        Requires authorized HPRep normalization source e4182f2, R, VGAM, MASS and data.table.
        Outputs original normalized.txt and information-criteria.tsv. --filter uses chr and bin.
        """;

    private HpRepOriginal() {}

    static int normalize(String[] args, PrintStream out, PrintStream err) {
        return runJob(args, out, err, true);
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        return runJob(args, out, err, false);
    }

    private static int runJob(String[] args, PrintStream out, PrintStream err, boolean normalize) {
        if (args.length == 0 || Arrays.equals(args, new String[]{"--help"})) {
            out.print(normalize ? NORM_HELP : HELP);
            return 0;
        }
        try {
            Map<String,String> o = FollowupSupport.options(args, normalize ? NORM_OPTIONS : OPTIONS);
            List<String> required = normalize ? List.of("reg-dir","sample","script","chromosomes","resolution","out") : List.of("samples","script","tune-first","tune-second","chromosomes","resolution","range","seed","out");
            for (String name : required) FollowupSupport.required(o, name);
            int[] code = {2};
            FollowupSupport.externalTransaction(o, normalize ? "hprep-original-normalize" : "hprep-original", (dir, manifest) -> {
                try {
                    if (normalize) executeNormalization(dir, manifest, o);
                    else execute(dir, manifest, o);
                    code[0] = 0;
                    status(dir, manifest, err, 0, "");
                } catch (Prerequisite unavailable) {
                    code[0] = 3;
                    status(dir, manifest, err, 3, unavailable.getMessage());
                } catch (IOException | IllegalArgumentException failure) {
                    status(dir, manifest, err, 2, failure.getMessage());
                }
            });
            if (code[0] == 0) out.println(normalize ? "Original HPRep normalization completed. See normalized.txt and information-criteria.tsv."
                : "Original HPRep completed. See tuning.tsv and scores.tsv.");
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    private record Sample(String name, Path normalized, Path anchors) {}
    private static class Prerequisite extends IOException {
        private static final long serialVersionUID = 1L;
        Prerequisite(String message) { super(message); }
    }

    private static void execute(Path dir, Map<String,Object> manifest, Map<String,String> o) throws Exception {
        Path script = asset(Path.of(o.get("script")));
        if (!FollowupSupport.hash(script).equals(SCRIPT_SHA))
            throw new Prerequisite("Supply --script pointing to the unchanged bin/HPRep/HPRep.R at " + PIN + ".");
        int chr = FollowupSupport.integer(o,"chromosomes",0,1,Integer.MAX_VALUE);
        int resolution = FollowupSupport.integer(o,"resolution",0,1,Integer.MAX_VALUE);
        int range = FollowupSupport.integer(o,"range",0,1,Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(o,"seed",0,-Integer.MAX_VALUE,Integer.MAX_VALUE);
        if (!RESOLUTIONS.contains(resolution) || range % resolution != 0)
            throw new IllegalArgumentException("Choose an HPRep-supported resolution and a positive --range divisible by it.");
        Map<String,Sample> samples = readSamples(asset(Path.of(o.get("samples"))));
        String first = o.get("tune-first");
        String second = o.get("tune-second");
        if (first.equals(second) || !samples.containsKey(first) || !samples.containsKey(second))
            throw new IllegalArgumentException("Choose two distinct tuning sample IDs present in --samples.");
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            Path tmp = Files.createDirectory(work.resolve("tmp"));
            Path data = Files.createDirectory(work.resolve("samples"));
            Path source = Files.copy(script, work.resolve("HPRep.R"));
            if (!FollowupSupport.hash(source).equals(SCRIPT_SHA))
                throw new Prerequisite("The original script changed during staging. Restore the pinned file.");
            Map<String,String> aliases = new TreeMap<>();
            Map<String,String> tuningNames = new TreeMap<>();
            Map<String,Object> inputHashes = new TreeMap<>();
            int index = 0;
            for (Sample sample : samples.values()) {
                String alias = String.format(Locale.ROOT,"s%09d",++index);
                aliases.put(alias,sample.name());
                String normalized = alias + ".normalized.txt" + suffix(sample.normalized());
                stage(sample.normalized(), data.resolve(normalized));
                stage(sample.anchors(), data.resolve(alias + ".anchors.txt" + suffix(sample.anchors())));
                tuningNames.put(sample.name(),normalized);
                inputHashes.put(sample.name(),Map.of("normalized",FollowupSupport.hash(sample.normalized()),
                    "anchors",FollowupSupport.hash(sample.anchors())));
            }
            manifest.put("stage_2_sha256",inputHashes);
            manifest.put("original_commit",PIN);
            String r = FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
            String packages = "if (!requireNamespace('data.table', quietly=TRUE)) quit(status=3); "
                + "cat(R.version.string, as.character(packageVersion('data.table')), sep='\\n')";
            int ready = process(List.of(r,"--vanilla","-e",packages), work, tmp, dir.resolve("runtime.log"));
            if (ready != 0)
                throw new Prerequisite("Set --rscript to a working R installation with data.table. See runtime.log.");
            Path log = dir.resolve("original.log");
            List<String> command = List.of(r,"--vanilla",source.toString(),data.toString()+"/",
                tuningNames.get(first),tuningNames.get(second),Integer.toString(chr),Integer.toString(resolution),
                Integer.toString(range),"original",Integer.toString(seed));
            int original = process(command, work, tmp, log);
            manifest.put("original_exit_code", original);
            String trace = Files.readString(log);
            String lowerTrace = trace.toLowerCase(Locale.ROOT);
            if (trace.contains("R.utils") && (lowerTrace.contains("required") || lowerTrace.contains("install")))
                throw new Prerequisite("Install R.utils for this data.table build or supply decompressed normalized inputs. See original.log.");
            Path matrix = data.resolve("original.results.txt");
            if (original != 0 || !Files.isRegularFile(matrix)) {
                String last = trace.lines().filter(line -> !line.isBlank() && !line.equals("Execution halted"))
                    .reduce((a,b)->b).orElse("Original program produced no result table.");
                throw new IOException("HPRep exited " + original + " without a usable result. " + last + " Inspect original.log and the tuning inputs.");
            }
            Matcher selected = CHOSEN.matcher(trace);
            if (!selected.find()) throw new IOException("Original HPRep did not report a selected smoothing width. Inspect original.log.");
            String h = selected.group(1);
            Path scores = work.resolve("scores.tsv");
            boolean nonfinite = export(matrix, scores, aliases, chr);
            Files.move(scores,dir.resolve("scores.tsv"));
            Files.writeString(dir.resolve("tuning.tsv"),"tune_first\ttune_second\tseed\tresolution\trange\tchromosomes\tsmooth\n"
                + String.join("\t",first,second,Integer.toString(seed),Integer.toString(resolution),
                    Integer.toString(range),Integer.toString(chr),h) + "\n");
            if (nonfinite) {
                Files.writeString(dir.resolve("WARNINGS.md"),"# Original HPRep reported undefined values\n\nInspect scores.tsv and original.log for affected pairs and chromosomes.\n");
            }
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static void executeNormalization(Path dir, Map<String,Object> manifest, Map<String,String> o) throws Exception {
        Path script = asset(Path.of(o.get("script")));
        if (!FollowupSupport.hash(script).equals(NORM_SHA))
            throw new Prerequisite("Supply the unchanged bin/HPRep/normalize_bins.R at " + PIN + ".");
        Path raw = Path.of(o.get("reg-dir")).toAbsolutePath().normalize();
        if (!Files.isDirectory(raw)) throw new Prerequisite("Supply the local reg_raw directory using --reg-dir.");
        int n = FollowupSupport.integer(o,"chromosomes",0,1,Integer.MAX_VALUE);
        int resolution = FollowupSupport.integer(o,"resolution",0,1,Integer.MAX_VALUE);
        String kind = o.getOrDefault("regression","pospoisson");
        if (!Set.of("pospoisson","negbinom").contains(kind))
            throw new IllegalArgumentException("--regression must be pospoisson or negbinom.");
        String prefix = o.getOrDefault("prefix","reg_raw");
        String sample = o.get("sample");
        if (prefix.isBlank() || List.of(prefix,sample).stream().anyMatch(v -> v.contains("/") || v.contains("\\")))
            throw new IllegalArgumentException("Supply filename components for --prefix and --sample.");
        Path work = Files.createDirectory(dir.resolve("original-work"));
        try {
            Path tmp = Files.createDirectory(work.resolve("tmp"));
            Path data = Files.createDirectory(work.resolve("data"));
            Path source = Files.copy(script,work.resolve("normalize_bins.R"));
            if (!FollowupSupport.hash(source).equals(NORM_SHA)) throw new Prerequisite("Original normalize_bins.R changed during staging.");
            Map<String,String> hashes = new TreeMap<>();
            Set<String> columns = Set.of("bin1_mid","bin2_mid","dist","count","logl","loggc","logm","logShortCount");
            for (int i=1; i<=n; i++) {
                for (String stratum : List.of("and","xor")) {
                    String filename = prefix + ".chr" + i + "." + sample + "." + stratum;
                    Path input = asset(raw.resolve(filename));
                    requireColumns(input,columns);
                    stage(input,data.resolve("reg_raw.chr"+i+".sample."+stratum));
                    hashes.put(filename,FollowupSupport.hash(input));
                }
            }
            String filter = "None";
            if (o.containsKey("filter")) {
                Path input = asset(Path.of(o.get("filter")));
                requireColumns(input,Set.of("chr","bin"));
                Path staged = data.resolve("filter.tsv" + suffix(input));
                stage(input,staged);
                filter = staged.toString();
                hashes.put("filter",FollowupSupport.hash(input));
            }
            manifest.put("original_commit",PIN);
            manifest.put("raw_input_sha256",hashes);
            String r = FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
            String check = "p <- c('VGAM','MASS','data.table'); "
                + "for (n in p) { if (!requireNamespace(n,quietly=TRUE)) {cat('Missing:',n); quit(status=3)}; "
                + "cat(n,as.character(packageVersion(n)),'\\n') }; cat(R.version.string)";
            if (process(List.of(r,"--vanilla","-e",check),work,tmp,dir.resolve("runtime.log")) != 0)
                throw new Prerequisite("Install VGAM, MASS and data.table for --rscript. See runtime.log for the missing package.");
            Path log = dir.resolve("original.log");
            int result = process(List.of(r,"--vanilla",source.toString(),data.toString()+"/","reg_raw","sample",
                Integer.toString(resolution),Integer.toString(n),filter,kind,data.toString()+"/"),work,tmp,log);
            manifest.put("original_exit_code",result);
            Path norm=data.resolve("sample.normalized.txt"), criteria=data.resolve("sample.AIC_BIC.txt");
            if (result!=0 || !Files.isRegularFile(norm) || !Files.isRegularFile(criteria)) {
                String message = Files.readString(log).lines().filter(l -> l.startsWith("Error") || l.startsWith("  "))
                    .reduce((a,b) -> a+" "+b).orElse("Original normalizer produced no complete outputs.");
                throw new IOException(message+" Inspect original.log and confirm nonempty, estimable AND and XOR counts for every chromosome.");
            }
            header(norm,List.of("Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"));
            header(criteria,List.of("CHR","SET","AIC","BIC"));
            try (var rows = Files.lines(norm); var fits = Files.lines(criteria)) {
                if (rows.skip(1).findAny().isEmpty() || fits.skip(1).count() != 2L*n)
                    throw new IOException("Incomplete original fit. Inspect original.log and the stratified covariates.");
            }
            Files.move(norm,dir.resolve("normalized.txt"));
            Files.move(criteria,dir.resolve("information-criteria.tsv"));
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static void requireColumns(Path input, Set<String> expected) throws IOException {
        try (BufferedReader reader = FollowupSupport.textReader(input)) {
            String line = reader.readLine();
            if (line == null || !Arrays.asList(line.strip().split("\\s+")).containsAll(expected))
                throw new IOException("Missing original columns in " + input + ". Require " + expected);
        }
    }

    private static int process(List<String> command, Path work, Path tmp, Path log) throws Exception {
        ProcessBuilder pb = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().put("TMPDIR",tmp.toString());
        Process child;
        try { child = pb.start(); }
        catch (IOException e) { throw new Prerequisite("Supply a working --rscript path. " + e.getMessage()); }
        try { return child.waitFor(); }
        catch (InterruptedException e) {
            OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
            child.destroyForcibly();
            Thread.currentThread().interrupt();
            throw e;
        }
    }

    private static String suffix(Path path) {
        return path.getFileName().toString().endsWith(".gz") ? ".gz" : "";
    }

    private static void stage(Path source, Path target) throws IOException {
        try { Files.createLink(target, source); }
        catch (IOException | UnsupportedOperationException e) { Files.copy(source,target); }
    }

    private static Path asset(Path path) throws IOException {
        Path absolute = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(absolute) || !Files.isReadable(absolute))
            throw new Prerequisite("Provide the missing or unreadable local file: " + absolute);
        return absolute.toRealPath();
    }

    private static Map<String,Sample> readSamples(Path manifest) throws IOException {
        Map<String,Sample> samples = new TreeMap<>();
        try (BufferedReader input = FollowupSupport.textReader(manifest)) {
            if (!"sample\tnormalized\tanchors".equals(input.readLine()))
                throw new IOException("Use manifest header sample, normalized, anchors separated by tabs.");
            String line;
            while ((line = input.readLine()) != null) {
                String[] f = line.split("\t",-1);
                if (f.length != 3 || f[0].isBlank() || f[1].isBlank() || f[2].isBlank())
                    throw new IOException("Each manifest row requires sample, normalized and anchors.");
                Path normalized = asset(manifest.getParent().resolve(f[1]));
                Path anchors = asset(manifest.getParent().resolve(f[2]));
                header(normalized, List.of("Chr","Bin1","Bin2","Obs_count","Exp_count","Normalized_count"));
                header(anchors, List.of("chr","start","end"));
                if (samples.putIfAbsent(f[0], new Sample(f[0],normalized,anchors)) != null)
                    throw new IOException("Duplicate sample ID " + f[0]);
            }
        }
        if (samples.size() < 2) throw new IOException("Supply at least two samples in --samples.");
        return samples;
    }

    private static void header(Path path, List<String> required) throws IOException {
        try (BufferedReader r = FollowupSupport.textReader(path)) {
            String line = r.readLine();
            List<String> fields = line == null ? List.of() : Arrays.asList(line.strip().split("\\s+"));
            if (fields.size() < required.size() || !fields.subList(0,required.size()).equals(required))
                throw new IOException("Invalid stage-2 header in " + path + ". Expected " + String.join(", ",required));
        }
    }

    private static boolean export(Path matrix, Path dest, Map<String,String> aliases, int chromosomes) throws IOException {
        Set<String> pairs = new HashSet<>();
        boolean nonfinite = false;
        try (var rows = Files.newBufferedReader(matrix); var writer = Files.newBufferedWriter(dest)) {
            writer.write("sample_a\tsample_b\tchromosome\tscore\n");
            String line;
            while ((line = rows.readLine()) != null) {
                String[] f = line.split("\t",-1);
                if (f.length != (long) chromosomes+2 || !aliases.containsKey(f[0]) || !aliases.containsKey(f[1])
                        || f[0].compareTo(f[1]) >= 0 || !pairs.add(f[0]+"/"+f[1]))
                    throw new IOException("Unexpected pair or column count from original HPRep. Inspect original.log.");
                for (int i=0; i<chromosomes; i++) {
                    String val=f[i+2];
                    if (Set.of("NA","NaN","Inf","-Inf").contains(val)) nonfinite = true;
                    else if (!Double.isFinite(Double.parseDouble(val))) throw new IOException("Invalid original score: "+val);
                    writer.write(String.join("\t",aliases.get(f[0]),aliases.get(f[1]),"chr"+(i+1),val)+"\n");
                }
            }
        }
        if (pairs.size() != (long)aliases.size()*(aliases.size()-1)/2) throw new IOException("Incomplete original pair set.");
        return nonfinite;
    }

    private static void status(Path dir, Map<String,Object> manifest, PrintStream err, int code, String reason) throws IOException {
        String state = code==0 ? "completed" : code==3 ? "skipped" : "failed";
        manifest.put("analysis_status",state);
        Files.writeString(dir.resolve("status.tsv"),"operation\tstatus\texit_code\n"+manifest.get("operation")+"\t"+state+"\t"+code+"\n");
        Path notice = dir.resolve("WARNINGS.md");
        if (code != 0) Files.writeString(notice,"# Original HPRep analysis "+state+"\n\n"+(code==3?"SKIP3. ":"FAIL2. ")+reason+"\n");
        if (Files.isRegularFile(notice)) err.println(Files.readString(notice).strip());
    }
}
