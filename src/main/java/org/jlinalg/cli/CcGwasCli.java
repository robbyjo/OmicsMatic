/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Case–case GWAS from case–control summary statistics. */
final class CcGwasCli {
    private CcGwasCli() { }

    static final String WORKER = "/org/jlinalg/ccgwas/original.R";
    static final String COMMIT = "ce9764da946189623a0164f156ad119773bc32f5";
    private static final String HELP = """
            ccgwas analyze-original --a A.txt.gz --b B.txt.gz --parameters FILE.tsv --out NEW
                [--case-case DIRECT.txt.gz] [--save-all true|false] [--rscript PATH]
                [--r-library DIR] [--timeout-seconds N]
            Run the original 0.1.0 R package locally. Inputs use SNP, CHR, BP, EA, NEA, FRQ, OR,
            P, Neff and optional SE. The parameter TSV has header parameter<TAB>value and the
            original R argument names. See docs/literature/gwas-models/CCGWAS.md for a complete example.
            Outputs include result.results.gz, result.Fst.txt, result.Fst.pdf and result.log.
            --save-all true also keeps the diagnostic result.results.ALL.gz.
            Install the pinned private runtime with tools/literature/ccgwas_original_install.R.
            """;
    private static final Set<String> OPTIONS = Set.of("a","b","parameters","out","case-case","rscript",
            "r-library","save-all","timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            CcGwasNative.run(new String[]{"analyze","--help"},out,err);
            return CcGwasNative.run(new String[]{"contrast","--help"},out,err);
        }
        if (Set.of("analyze","contrast").contains(args[0])) return CcGwasNative.run(args,out,err);
        if (!args[0].equals("analyze-original")) {
            err.println("FAIL2. Unknown command. See ccgwas --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("ccgwas",args[0],options,out,err,
                    (work, manifest, warnings) -> original(options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See ccgwas analyze-original --help.");
            return 2;
        }
    }

    private static Path input(String key, Map<String,String> options) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) {
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --" + key + " file at " + path);
        }
        return path;
    }

    private static void original(Map<String,String> options, Path work, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        String save = options.getOrDefault("save-all","false");
        if (!Set.of("true","false").contains(save)) throw new IOException("--save-all expects true or false");
        int seconds = FollowupSupport.integer(options,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path worker = work.getParent().resolve("ccgwas-worker.R");
        Path log = work.getParent().resolve("upstream.log");
        String r = FollowupSupport.executable(options.getOrDefault("rscript","Rscript"));
        var command = new ArrayList<>(List.of(r,"--vanilla",worker.toAbsolutePath().toString()));
        for (String key : List.of("a","b","parameters","case-case")) {
            if (key.equals("case-case") && !options.containsKey(key)) {
                command.add("-");
            } else {
                Path path = input(key,options);
                manifest.put(key + "_sha256",FollowupSupport.hash(path));
                command.add(path.toString());
            }
        }
        command.add(options.containsKey("r-library")
                ? Path.of(FollowupSupport.required(options,"r-library")).toAbsolutePath().normalize().toString() : "-");
        command.add(save);
        try (var source = CcGwasCli.class.getResourceAsStream(WORKER)) {
            if (source == null) throw new IOException("Rebuild the package with its CC-GWAS worker");
            Files.copy(source,worker);
        }
        try {
            manifest.put("provider","CCGWAS 0.1.0");
            manifest.put("source_commit",COMMIT);
            manifest.put("worker_sha256",FollowupSupport.hash(worker));
            manifest.put("rscript",r);
            Process process;
            try {
                process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Supply --rscript and the private --r-library");
            }
            try {
                if (!process.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("CCGWAS timed out. Check the input size and --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    process.descendants().forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            String last = "";
            int count = 0;
            try (var reader = Files.newBufferedReader(log,StandardCharsets.UTF_8)) {
                for (String line; (line = reader.readLine()) != null;) {
                    if (!line.isBlank()) last = line.strip();
                    if (line.startsWith("WARNING. ") && ++count <= 20) warnings.add(line.substring(9));
                }
            }
            if (count > 20) warnings.add((count-20) + " additional R warnings are available in upstream.log");
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(last);
            if (process.exitValue() != 0) throw new IOException("Original CCGWAS exited " + process.exitValue() + ". " + last);
            var outputs = new ArrayList<>(List.of("result.log","result.Fst.pdf","result.Fst.txt","result.results.gz","runtime.tsv"));
            if (save.equals("true")) outputs.add("result.results.ALL.gz");
            for (String file : outputs) {
                if (!Files.isRegularFile(work.resolve(file)) || Files.size(work.resolve(file)) == 0) {
                    throw new IOException("CCGWAS did not produce the required " + file + ". Inspect upstream.log");
                }
            }
            try (var reader = new BufferedReader(new InputStreamReader(
                    new GZIPInputStream(Files.newInputStream(work.resolve("result.results.gz"))), StandardCharsets.UTF_8))) {
                String header = reader.readLine();
                if (header == null || !header.startsWith("SNP\tCHR\tBP\tEA\tNEA\t") || !header.endsWith("\tCCGWAS_signif")) {
                    throw new IOException("Unexpected CC-GWAS result header. Verify the installed original package");
                }
                if (reader.readLine() == null) warnings.add("No variants passed the original output filters. Inspect result.log for the SNP counts.");
            }
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
