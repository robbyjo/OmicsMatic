/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Run the original Bioconductor range methods with fixed package editions. */
final class IRangesOriginal {
    private IRangesOriginal() {}
    static final String WORKER="/org/jlinalg/iranges/original.R";
    private static final Set<String> COMMON=Set.of("out","rscript","r-library","runtime-version","timeout-seconds");
    private static final Map<String,Set<String>> SPECIFIC=Map.of(
            "resize",Set.of("input","width","fix","ignore-strand"),
            "overlaps",Set.of("query","subject","type","maxgap","minoverlap","ignore-strand"),
            "promoters",Set.of("input","upstream","downstream","seqlengths"));
    static final String HELP="""
            iranges resize-original --input RANGES.tsv --width N --out NEW [--fix start|end|center] [--ignore-strand true|false]
            iranges overlaps-original --query Q.tsv --subject S.tsv --out NEW [--type any|start|end|within|equal]
                [--maxgap N] [--minoverlap N] [--ignore-strand true|false]
            iranges promoters-original --input RANGES.tsv --upstream N --downstream N --out NEW [--seqlengths LENGTHS.tsv]
            Each original route supports --rscript FILE, --r-library DIR, --runtime-version 2.40.0|2.42.0
            and --timeout-seconds N. The default original IRanges version is 2.40.0.
            Input columns are id/start/end or id/seqnames/start/end/strand, tab-separated and 1-based inclusive.
            Use a new output directory. See WARNINGS.md for failures (exit 2) or unavailable prerequisites (exit 3).
            Install exact upstream packages with tools/literature/iranges/install_runtime.py.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        String op=args[0].replaceFirst("-original$","");
        if (!SPECIFIC.containsKey(op) || !args[0].endsWith("-original")) {
            err.println("FAIL2. Choose iranges resize-original, promoters-original or overlaps-original.");
            return 2;
        }
        try {
            var allowed=new HashSet<>(COMMON);
            allowed.addAll(SPECIFIC.get(op));
            Map<String,String> options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("IRanges",args[0],options,out,err,
                    (work,manifest,warnings)->upstream(op,options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See iranges "+args[0]+" --help.");
            return 2;
        }
    }

    private static void upstream(String op,Map<String,String> opt,Path work,Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        String version=opt.getOrDefault("runtime-version","2.40.0");
        if (!Set.of("2.40.0","2.42.0").contains(version))
            throw new IOException("Choose a qualified --runtime-version, 2.40.0 or 2.42.0");
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String rscript=FollowupSupport.executable(opt.getOrDefault("rscript","Rscript"));
        Path worker=work.getParent().resolve("iranges-worker.R");
        Path log=work.getParent().resolve("upstream.log");
        var command=new ArrayList<>(List.of(rscript,"--vanilla",worker.toAbsolutePath().toString(),
                "--operation",op,"--version",version,"--out",work.toAbsolutePath().toString()));
        if (opt.containsKey("r-library")) {
            Path lib=Path.of(opt.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library "+lib);
            command.addAll(List.of("--library",lib.toString()));
        }
        var files=new ArrayList<>(op.equals("overlaps")?List.of("query","subject"):List.of("input"));
        if (opt.containsKey("seqlengths")) files.add("seqlengths");
        for (String name:files) {
            Path path=Path.of(FollowupSupport.required(opt,name)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path) || !Files.isReadable(path))
                throw new VariantScoreAnalysis.Unavailable("Restore readable --"+name+" input "+path);
            manifest.put(name+"_sha256",FollowupSupport.hash(path));
            command.addAll(List.of("--"+name,path.toString()));
        }
        if (!op.equals("promoters")) {
            String ignore=opt.getOrDefault("ignore-strand","false");
            if (!Set.of("true","false").contains(ignore)) throw new IOException("Use --ignore-strand true or false");
            command.addAll(List.of("--ignore",ignore));
        }
        switch(op) {
            case "resize" -> command.addAll(List.of("--width",FollowupSupport.required(opt,"width"),
                        "--fix",opt.getOrDefault("fix","start")));
            case "promoters" -> command.addAll(List.of("--upstream",FollowupSupport.required(opt,"upstream"),
                        "--downstream",FollowupSupport.required(opt,"downstream")));
            case "overlaps" -> command.addAll(List.of("--maxgap",opt.getOrDefault("maxgap","-1"),
                        "--minoverlap",opt.getOrDefault("minoverlap","0"),"--type",opt.getOrDefault("type","any")));
            default -> throw new IllegalArgumentException("Unknown original range operation");
        }
        try (var src=IRangesOriginal.class.getResourceAsStream(WORKER)) {
            if (src==null) throw new IOException("Rebuild the CLI with the original IRanges worker");
            Files.copy(src,worker);
        }
        try {
            manifest.put("worker_sha256",FollowupSupport.hash(worker));
            manifest.put("required_iranges",version);
            manifest.put("rscript",rscript);
            Process child;
            try {
                child=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot run Rscript. Supply --rscript and the R library containing IRanges "+version);
            }
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS))
                    throw new IOException("Original computation timed out. Check the input size or raise --timeout-seconds");
            } finally {
                if (child.isAlive()) {child.destroyForcibly();child.waitFor();}
            }
            String last="";
            try (var stream=Files.newBufferedReader(log)) {
                for (String line;(line=stream.readLine())!=null;) {
                    if (line.startsWith("WARNING. ")) warnings.add(line.substring("WARNING. ".length()));
                    if (!line.isBlank()) last=line.strip();
                }
            }
            if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(last);
            if (child.exitValue()!=0) throw new IOException("Original R process exited "+child.exitValue()+". "+last+". See upstream.log");
            List<String> products=op.equals("overlaps") ? List.of("hits.tsv","counts.tsv","subset.tsv","runtime.tsv"):
                    List.of("ranges.tsv","runtime.tsv");
            for (String name:products) {
                Path file=work.resolve(name);
                if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Original computation did not write "+name);
                manifest.put(name+"_sha256",FollowupSupport.hash(file));
            }
        } finally {
            Files.deleteIfExists(worker);
        }
    }
}
