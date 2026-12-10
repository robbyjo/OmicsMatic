/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Run the original BiocGenerics dispatch for selected annotation and vector operations. */
final class BiocGenericsCli {
    private BiocGenericsCli() {}
    static final String HELP = """
        biocgenerics sort-original (--values TABLE | --rds TRUSTED_VECTOR) --out NEW
            [--type character|integer|double] [--decreasing true|false] [--na-placement drop|first|last]
        biocgenerics organism-original --ensdb SQLITE --out NEW
        Both accept --rscript PATH, --r-library DIR, --version 0.32.0|any and --timeout-seconds N.
        A TSV has a value column, optional is_na (true/false) and optional name. Use --type with TSV.
        Trusted RDS input preserves factor levels and S4Vectors Rle class. Sort writes sorted.rds
        and sorted.tsv. Organism dispatches on an ensembldb EnsDb and writes organism.tsv.
        dispatch.tsv records the R package version and effective method inputs.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op=args[0];
        if (!Set.of("sort-original","organism-original").contains(op)) {
            err.println("FAIL2. Unknown biocgenerics operation '"+op+"'. Use biocgenerics --help.");
            return 2;
        }
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (tail.length==1 && Set.of("--help","-h","help").contains(tail[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            Set<String> keys=op.equals("sort-original")
                    ? Set.of("values","rds","type","decreasing","na-placement","out","rscript","r-library","version","timeout-seconds")
                    : Set.of("ensdb","out","rscript","r-library","version","timeout-seconds");
            var opts=FollowupSupport.options(tail,keys);
            return VariantScoreAnalysis.execute("biocgenerics",op,opts,out,err,
                    (work,manifest,warnings) -> execute(op,opts,work,manifest));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". Use biocgenerics --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> opts, Path work, Map<String,Object> manifest) throws Exception {
        boolean sort=op.equals("sort-original");
        if (sort && opts.containsKey("rds")==opts.containsKey("values"))
            throw new IOException("Choose one of --values or --rds");
        String kind=sort ? (opts.containsKey("rds") ? "rds" : "values") : "ensdb";
        if (kind.equals("rds") && opts.containsKey("type"))
            throw new IOException("The RDS vector supplies its own class. Remove --type");
        Path input=Path.of(FollowupSupport.required(opts,kind)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Missing --"+kind+" input "+input);
        String type=choice(opts,"type","character",Set.of("character","integer","double"));
        String decreasing=choice(opts,"decreasing","false",Set.of("true","false"));
        String placement=choice(opts,"na-placement","drop",Set.of("drop","first","last"));
        String version=opts.getOrDefault("version","0.32.0");
        if (!version.equals("any") && !version.matches("[0-9]+(?:\\.[0-9]+)+"))
            throw new IOException("Supply a BiocGenerics version such as 0.32.0, or any");
        String lib=opts.getOrDefault("r-library",System.getenv().getOrDefault("BIOCGENERICS_R_LIBRARY",""));
        if (!lib.isBlank()) {
            Path path=Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Missing R library "+path+". Select --r-library DIR");
            lib=path.toString();
        }
        String r=opts.getOrDefault("rscript",System.getenv().getOrDefault("BIOCGENERICS_RSCRIPT","Rscript"));
        if (r.contains("/") || r.contains("\\")) r=Path.of(r).toAbsolutePath().normalize().toString();
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",1800,1,604800);
        String hash=FollowupSupport.hash(input);
        Path stage=Files.createTempDirectory(work,".biocgenerics-");
        try {
            Path script=stage.resolve("original.R");
            try (var in=BiocGenericsCli.class.getResourceAsStream("/org/jlinalg/cli/biocgenerics/original.R")) {
                if (in==null) throw new IOException("Missing packaged BiocGenerics bridge. Restore the application JAR");
                Files.copy(in,script);
            }
            var command=List.of(r,"--vanilla",script.toString(),op,kind,input.toString(),type,decreasing,placement,lib,version,work.toAbsolutePath().toString());
            runR(command,stage,work.getParent().resolve("original.log"),timeout);
            var products=sort ? List.of("sorted.tsv","sorted.rds","dispatch.tsv") : List.of("organism.tsv","dispatch.tsv");
            for (String product : products) {
                Path output=work.resolve(product);
                if (!Files.isRegularFile(output) || Files.size(output)==0) throw new IOException("Original R did not produce "+product);
            }
            if (!hash.equals(FollowupSupport.hash(input))) throw new IOException("Input changed during dispatch. Retry with an immutable input");
            manifest.put("input_sha256",hash);
            manifest.put("requested_package_version",version);
            manifest.put("operation",op);
        } finally { FollowupSupport.removeTree(stage); }
    }

    private static String choice(Map<String,String> opts, String key, String defaultValue, Set<String> valid) throws IOException {
        String value=opts.getOrDefault(key,defaultValue);
        if (!valid.contains(value)) throw new IOException("Choose --"+key+" from "+valid);
        return value;
    }

    private static void runR(List<String> command, Path directory, Path log, int timeout) throws Exception {
        Process process;
        try {
            process=new ProcessBuilder(command).directory(directory.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Unable to start Rscript. Select --rscript PATH and a matching --r-library DIR");
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("R dispatch timed out. Check original.log and --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
        if (process.exitValue()==0) return;
        var recent=new ArrayDeque<String>();
        try (BufferedReader in=Files.newBufferedReader(log)) {
            for (String line; (line=in.readLine())!=null;) {
                if (recent.size()==3) recent.removeFirst();
                recent.addLast(line);
            }
        }
        String detail=String.join(" ",recent);
        if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". Select the matching Bioconductor library with --r-library");
        throw new IOException("Original R dispatch failed. "+detail+". Inspect original.log and the supplied object class");
    }
}
