/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Genuine, externally installed Bioconductor OncoScore. */
final class OncoScoreCli {
    static final String HELP = """
            oncoscore score-original --counts FILE[.gz] --out NEW [--log-base 2|e|5|10]
              [--minimum-citations N|NA --cutoff X|NA --filter-invalid true|false]
            Input columns: gene, CitationsGene, CitationsGeneInCancer (tab-separated).
            Returns the original R score matrix in scores.rds and a labeled scores.tsv.
            oncoscore query-original --genes FILE[.gz] --out NEW [--search-suffix TEXT]
            Supply one gene symbol per line. The original queries current PubMed for each gene twice.
            A custom suffix is appended to the gene literally. Use --search-suffix "[All Fields] AND ..."
            to change the numerator. The denominator stays gene[All Fields]. Returns counts.tsv and counts.rds.
            Original PubMed may reject high-count genes when the service truncates the PMID list.
            Use oncoscore query for count-only snapshots. Current counts reflect the current PubMed index.
            Both original operations accept --rscript FILE --r-library DIR --timeout-seconds N.
            Install Bioconductor OncoScore 1.30.0 as described in docs/literature/oncoscore/ORIGINAL.md.
            """;
    private static final Set<String> SCORE = Set.of("counts","log-base","minimum-citations","cutoff",
            "filter-invalid","rscript","r-library","timeout-seconds","out");
    private static final Set<String> QUERY = Set.of("genes","search-suffix","rscript","r-library","timeout-seconds","out");
    private OncoScoreCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP); out.print(OncoScoreNative.HELP); out.print(OncoScoreQueryCli.HELP); out.print(OncoScoreNovelty.HELP);
            return 0;
        }
        String op = args[0];
        if (op.equals("score") || op.equals("combine")) return OncoScoreNative.run(args,out,err);
        if (op.equals("query")) return OncoScoreQueryCli.run(args,out,err);
        if (op.equals("novelty")) return OncoScoreNovelty.run(args,out,err);
        if (!op.equals("score-original") && !op.equals("query-original")) {
            err.println("FAIL2. Unknown operation. See oncoscore --help."); return 2;
        }
        if (args.length == 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var o = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),op.equals("score-original") ? SCORE : QUERY);
            return VariantScoreAnalysis.execute("oncoscore",op,o,out,err,
                    (work,manifest,warnings) -> original(op,o,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See oncoscore --help."); return 2;
        }
    }

    private static void original(String op, Map<String,String> o, Path work, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        boolean score = op.equals("score-original");
        String key = score ? "counts" : "genes";
        Path input = Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new VariantScoreAnalysis.Unavailable("Restore a readable --" + key + " file at " + input);
        String inputHash = FollowupSupport.hash(input);
        List<String> params = new ArrayList<>();
        Set<String> labels;
        if (score) {
            var counts = OncoScoreCounts.read(input);
            if (counts.dated) throw new IOException("Select one timepoint for score-original or use oncoscore score on the dated table");
            labels = counts.groups.containsKey("") ? counts.groups.get("").keySet() : Set.of();
            if (labels.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Provide at least one gene count row");
            String base = o.getOrDefault("log-base","2");
            if (!Set.of("2","e","5","10").contains(base)) throw new IOException("Choose --log-base 2, e, 5 or 10");
            String minimum = o.getOrDefault("minimum-citations","0");
            String cutoff = o.getOrDefault("cutoff","21.09");
            finiteOrNA(minimum,"minimum-citations"); finiteOrNA(cutoff,"cutoff");
            params.addAll(List.of(base,minimum,cutoff,Boolean.toString(FollowupSupport.bool(o,"filter-invalid",true))));
        } else {
            labels = genes(input);
            String suffix = o.getOrDefault("search-suffix","");
            if (o.containsKey("search-suffix") && (suffix.isBlank() || suffix.chars().anyMatch(c -> c < 32 || c > 126 || "&#+%".indexOf(c) >= 0)))
                throw new IOException("Use a printable PubMed query suffix without URL delimiters (&, #, +, %) or control characters");
            params.add(suffix.isEmpty() ? "default" : "custom");
            if (!suffix.isEmpty()) params.add(suffix);
            warnings.add("Live PubMed counts reflect the query date. Keep counts.tsv with the recorded timestamps to reproduce these scores.");
        }
        Path library = o.containsKey("r-library") ? Path.of(o.get("r-library")).toAbsolutePath().normalize()
                : Path.of(System.getProperty("user.home"),".local","share","omicsmatic","oncoscore","1.30.0","R-library");
        if (o.containsKey("r-library") && !Files.isDirectory(library))
            throw new VariantScoreAnalysis.Unavailable("Restore the OncoScore R library at " + library);
        var script = work.resolve("oncoscore-worker.R");
        try (var in = OncoScoreCli.class.getResourceAsStream("/org/jlinalg/oncoscore/original.R")) {
            if (in == null) throw new IOException("Rebuild the package with the OncoScore R worker");
            Files.copy(in,script);
        }
        String rscript = FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
        int timeout = FollowupSupport.integer(o,"timeout-seconds",3600,1,604800);
        var cmd = new ArrayList<>(List.of(rscript,"--vanilla",script.toAbsolutePath().toString(),op,
                Files.isDirectory(library) ? library.toString() : "", input.toString()));
        cmd.addAll(params);
        manifest.put("provider","Bioconductor OncoScore 1.30.0");
        manifest.put(key+"_sha256",inputHash); manifest.put("worker_sha256",FollowupSupport.hash(script));
        manifest.put("input_gene_count",labels.size());
        Path log = work.getParent().resolve("upstream.log");
        Process process;
        try {
            process = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot launch Rscript. Install R and set --rscript to its executable");
        }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out. Inspect upstream.log and adjust --timeout-seconds");
        } finally {
            if (process.isAlive()) { process.descendants().forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); process.waitFor(); }
        }
        String last = "No diagnostic returned by R";
        try (var lines = Files.newBufferedReader(log)) {
            for (String line; (line = lines.readLine()) != null;) {
                if (!line.isBlank()) last = line.strip();
                if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
            }
        }
        if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
        if (process.exitValue() != 0) throw new IOException(last + ". Inspect upstream.log");
        String stem = score ? "scores" : "counts";
        for (String file : List.of(stem+".rds",stem+".tsv","runtime.tsv")) {
            if (!Files.isRegularFile(work.resolve(file)) || Files.size(work.resolve(file)) == 0)
                throw new IOException("Original R worker did not write " + file);
        }
        int n = checkResult(work.resolve(stem + ".tsv"),score,labels);
        if (score && n == 0) warnings.add("The original filter returned a valid empty score matrix. Check --minimum-citations and missing counts.");
        if (!FollowupSupport.hash(input).equals(inputHash)) throw new IOException("Input changed during execution. Retry with a stable copy");
        manifest.put("result_rows",n);
        Files.delete(script);
    }

    static Set<String> genes(Path file) throws IOException {
        var ids = new LinkedHashSet<String>();
        try (var in = FollowupSupport.textReader(file)) {
            for (String line; (line = in.readLine()) != null;) {
                if (!line.matches("[A-Za-z0-9][A-Za-z0-9._-]*"))
                    throw new IOException("Supply one unquoted gene symbol per line using letters, digits, dots, underscores or hyphens");
                ids.add(line);
            }
        }
        if (ids.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply at least one gene symbol");
        if (ids.size() > 100) throw new IOException("OncoScore permits 100 distinct genes per query. Split the input into batches");
        return ids;
    }

    private static void finiteOrNA(String value,String name) throws IOException {
        if (value.equals("NA")) return;
        try { if (Double.isFinite(Double.parseDouble(value))) return; }
        catch (NumberFormatException ignored) { }
        throw new IOException("Supply a finite number or NA for --" + name);
    }

    static int checkResult(Path file,boolean score,Set<String> labels) throws IOException {
        String header = OncoScoreCounts.COLUMNS + (score ? "\tPercCit\talpha\t1/alpha\tPercCit*1/alpha\tOncoScore\tClustering" : "");
        var observed = new LinkedHashSet<String>();
        try (var in = FollowupSupport.textReader(file)) {
            if (!header.equals(in.readLine())) throw new IOException("Unexpected column names in the returned OncoScore table");
            for (String line; (line = in.readLine()) != null;) {
                var f = line.split("\t",-1);
                if (f.length != (score ? 9 : 3) || !labels.contains(f[0]) || !observed.add(f[0]))
                    throw new IOException("Unexpected, repeated or malformed OncoScore result " + f[0]);
                for (int i = 1; i < f.length; i++) if (!f[i].equals("NA")) Double.parseDouble(f[i]);
            }
        }
        if (!score && !observed.equals(labels)) throw new IOException("Genuine query omitted one or more requested gene IDs");
        return observed.size();
    }
}
