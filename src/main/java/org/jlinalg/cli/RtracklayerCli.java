/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

final class RtracklayerCli {
    private RtracklayerCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        int methodIndex = Arrays.asList(args).indexOf("--method");
        if (methodIndex>=0 && methodIndex+1<args.length && Set.of("gtf","gtf-ranges").contains(args[methodIndex+1]))
            return GtfImportCli.run(args,out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println(GtfImportCli.HELP);
            out.println("""
                    rtracklayer --method import --bigwig TRACK [--regions RANGES.tsv] --out NEW_DIR
                    rtracklayer --method liftover --chain FILE --regions RANGES.tsv --out NEW_DIR
                    rtracklayer --method atlas-snps --chain FILE --snps SNPS.tsv --out NEW_DIR
                    rtracklayer --method pausing --bigwig TRACK --genes GENES.tsv --out NEW_DIR
                      [--rscript /path/to/Rscript] [--r-library PATH] [--edition 1.62.0|1.72.0] [--timeout SECONDS]
                    Tables use one-based inclusive coordinates. See docs/rtracklayer.md for schemas and required packages.
                    """);
            return 0;
        }
        try {
            var o = options(args, Set.of("method","bigwig","regions","chain","snps","genes","out",
                    "rscript","r-library","edition","timeout"));
            String method = required(o,"method");
            List<String> inputs = switch (method) {
                case "import" -> o.containsKey("regions") ? List.of("bigwig","regions") : List.of("bigwig");
                case "liftover" -> List.of("chain","regions");
                case "atlas-snps" -> List.of("chain","snps");
                case "pausing" -> List.of("bigwig","genes");
                default -> throw new IOException("Choose import, liftover, atlas-snps or pausing");
            };
            for (String key : List.of("bigwig","regions","chain","snps","genes"))
                if (o.containsKey(key) && !inputs.contains(key)) throw new IOException("--"+key+" is inapplicable to "+method);
            String version = o.getOrDefault("edition","1.62.0");
            if (!Set.of("1.62.0","1.72.0").contains(version) || (method.equals("pausing") && !version.equals("1.62.0")))
                throw new IOException("Choose a qualified edition. The pausing workflow uses 1.62.0 and GenomicAlignments 1.38.2.");
            int timeout = integer(o,"timeout",7200,1,Integer.MAX_VALUE);
            int[] status = {0};
            externalTransaction(o,"rtracklayer-"+method,(dir,manifest) -> {
                Path pending = Files.createDirectory(dir.resolve("pending"));
                try {
                    Map<Path,String> before = new LinkedHashMap<>();
                    List<String> paths = new ArrayList<>();
                    for (String key : inputs) {
                        Path path = Path.of(required(o,key)).toRealPath();
                        if (!Files.isRegularFile(path)) throw new IOException("Expected a file for --"+key);
                        before.put(path,hash(path));
                        paths.add(path.toString());
                    }
                    String r = o.getOrDefault("rscript","Rscript");
                    Path binary = resolveR(r);
                    before.put(binary,hash(binary));
                    Path driver = dir.resolve("rtracklayer.R");
                    try (var stream = RtracklayerCli.class.getResourceAsStream("rtracklayer.R")) {
                        if (stream == null) throw new IOException("Packaged R driver is missing");
                        Files.copy(stream,driver);
                    }
                    String library = o.containsKey("r-library") ? Path.of(o.get("r-library")).toAbsolutePath().normalize().toString() : "";
                    var command = new ArrayList<>(List.of(binary.toString(),"--vanilla",driver.toString(),method,version,library));
                    command.addAll(paths);
                    manifest.put("command",command);
                    process(command,dir,timeout);
                    if (Files.exists(dir.resolve("skip.txt"))) throw new Unavailable(Files.readString(dir.resolve("skip.txt")).strip());
                    if (!Files.isRegularFile(dir.resolve("versions.tsv")) || !Files.isRegularFile(pending.resolve("summary.tsv")))
                        throw new IOException("The R package did not finish its output");
                    if (method.equals("pausing")) writePausing(pending);
                    RegenieRuntime.verify(before);
                    Map<String,String> hashes = new LinkedHashMap<>();
                    before.forEach((p,h) -> hashes.put(p.toString(),h));
                    manifest.put("source_sha256",hashes);
                    Files.move(pending,dir.resolve("results"));
                    boolean warned = Files.exists(dir.resolve("WARNINGS.md"));
                    manifest.put("analysis_status",warned ? "completed-with-warnings" : "completed");
                    if (warned) err.println("RTRACKLAYER WARNING. Read "+Path.of(o.get("out"),"WARNINGS.md"));
                } catch (Exception failure) {
                    status[0] = failure instanceof Unavailable ? 3 : 2;
                    String state = status[0] == 3 ? "skipped-dependency-unavailable" : "failed";
                    manifest.put("analysis_status",state);
                    String reason = "RTRACKLAYER "+state.toUpperCase(Locale.ROOT)+". "+failure.getMessage();
                    Files.writeString(dir.resolve("WARNINGS.md"),reason+"\nInspect external.log where available. Retry in a fresh output directory.\n");
                    err.println(reason+" See "+Path.of(o.get("out"),"WARNINGS.md"));
                } finally {
                    if (Files.exists(pending)) try (var files = Files.walk(pending)) {
                        for (Path f : files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);
                    }
                }
            });
            return status[0];
        } catch (Exception e) { err.println("RTRACKLAYER FAILED. "+e.getMessage()); return 2; }
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message+" Supply an eligible R installation as described in docs/rtracklayer.md."); }
    }

    private static Path resolveR(String name) throws IOException {
        List<Path> choices = new ArrayList<>();
        Path specific = Path.of(name);
        if (specific.isAbsolute() || specific.getParent()!=null || Files.exists(specific)) choices.add(specific);
        else for (String folder : System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
            if (folder.isEmpty()) continue;
            choices.add(Path.of(folder,name));
            if (File.separatorChar=='\\') choices.add(Path.of(folder,name+".exe"));
        }
        for (Path path : choices) if (Files.isRegularFile(path) && Files.isExecutable(path)) return path.toRealPath();
        throw new Unavailable("Rscript is unavailable.");
    }

    static void writePausing(Path dir) throws IOException {
        try (var data = Files.newBufferedReader(dir.resolve("counts.tsv"));
             var writer = Files.newBufferedWriter(dir.resolve("pausing.tsv"))) {
            String header = data.readLine();
            if (!"id\ttss_width\tbody_width\ttss_count\tbody_count".equals(header)) throw new IOException("Unexpected overlap-count header");
            writer.write(header+"\tpausing_index\n");
            for (String line; (line=data.readLine())!=null;) {
                String[] f = line.split("\t",-1);
                if (f.length!=5) throw new IOException("Unexpected overlap-count row");
                long tss = Long.parseLong(f[1]), body = Long.parseLong(f[2]);
                long nt = Long.parseLong(f[3]), nb = Long.parseLong(f[4]);
                if (tss<=0 || body<=0 || nt<0 || nb<0) throw new IOException("Invalid width or overlap count");
                double index = ((nt+1.0)/tss)/((nb+1.0)/body);
                writer.write(line+"\t"+index+"\n");
            }
        }
    }
}
