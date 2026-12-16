/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class ArchrCli {
    private ArchrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("reproducible-peaks"))
            return ArchrSummitCli.run(Arrays.copyOfRange(args,1,args.length),out,err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(ArchrSummitCli.HELP);
            out.println("""
                    archr --method filter --cells CELLS.tsv --profile PROFILE --out NEW_DIR
                    archr --method fragments --fragments FRAGMENTS.tsv.gz --sample SAMPLE --profile PROFILE --out NEW_DIR
                          [--rscript RSCRIPT] [--threads N] [--timeout SECONDS]
                    Study profiles: reproductive-paper, reproductive-notebook, intestinal.
                    filter also accepts doublets-only. Supply scored cells before doublet filtering.
                    See docs/archr.md for input columns and interpretation.
                    """);
            return 0;
        }
        try {
            var options = options(args,Set.of("method","cells","fragments","sample","profile","out","rscript","threads","timeout"));
            String method = required(options,"method");
            String name = required(options,"profile");
            var profile = ArchrFilter.Profile.parse(name);
            boolean fragments = method.equals("fragments");
            if (!fragments && !method.equals("filter")) throw new IOException("Choose filter or fragments");
            if (fragments && (profile == ArchrFilter.Profile.DOUBLETS || options.containsKey("cells")))
                throw new IOException("fragments requires a study profile and fragment file");
            if (!fragments && List.of("fragments","sample","rscript","threads","timeout").stream().anyMatch(options::containsKey))
                throw new IOException("Runtime and fragment options apply only to fragments");
            String sample = fragments ? required(options,"sample") : "";
            if (fragments && !sample.matches("[A-Za-z0-9][A-Za-z0-9._-]*"))
                throw new IOException("Use a sample name containing letters, digits, periods, hyphens or underscores");
            Path input = Path.of(required(options,fragments ? "fragments" : "cells")).toRealPath();
            int threads = integer(options,"threads",2,1,256), timeout = integer(options,"timeout",14400,1,Integer.MAX_VALUE);
            int[] status = {0};
            externalTransaction(options,"archr-"+method,(dir,manifest) -> {
                Path pending = Files.createDirectory(dir.resolve("pending"));
                Path scratch = Files.createDirectory(dir.resolve("scratch"));
                try {
                    Map<Path,String> before = new LinkedHashMap<>();
                    before.put(input,hash(input));
                    Path cells = input;
                    if (fragments) {
                        Path binary = rscript(options.getOrDefault("rscript","Rscript"));
                        before.put(binary,hash(binary));
                        Path driver = dir.resolve("archr.R");
                        try (var in = ArchrCli.class.getResourceAsStream("archr.R")) {
                            if (in == null) throw new IOException("Packaged ArchR driver is missing");
                            Files.copy(in,driver);
                        }
                        Path privateInput = scratch.resolve("input.fragments.tsv.gz");
                        Files.copy(input,privateInput);
                        Path index = Path.of(input+".tbi");
                        if (Files.isRegularFile(index)) {
                            before.put(index,hash(index));
                            Files.copy(index,Path.of(privateInput+".tbi"));
                        }
                        var command = List.of(binary.toString(),"--vanilla",driver.toString(),privateInput.toString(),
                                sample,name,Integer.toString(threads),pending.toString());
                        manifest.put("command",command);
                        try {
                            process(command,scratch,timeout);
                        } finally {
                            Path log = scratch.resolve("external.log");
                            if (Files.exists(log)) Files.move(log,dir.resolve("external.log"));
                            Path logs = scratch.resolve("ArchRLogs");
                            if (Files.isDirectory(logs)) Files.move(logs,dir.resolve("ArchRLogs"));
                        }
                        if (Files.exists(pending.resolve("skip.txt")))
                            throw new Unavailable(Files.readString(pending.resolve("skip.txt")).strip());
                        if (!Files.isRegularFile(pending.resolve("scored.arrow")) || Files.size(pending.resolve("scored.arrow"))==0)
                            throw new IOException("ArchR did not create a scored Arrow file");
                        cells = pending.resolve("cells.tsv");
                    }
                    var result = ArchrFilter.run(cells,profile,pending);
                    if (fragments && !Files.readAllLines(pending.resolve("upstream-retained.txt")).equals(result.retained()))
                        throw new IOException("ArchR and Java retained different cells or cell order");
                    RegenieRuntime.verify(before);
                    manifest.put("input_sha256",before.get(input));
                    if (fragments) manifest.put("runtime_sha256",before.values().stream().skip(1).findFirst().orElseThrow());
                    manifest.put("retained",result.retained().size());
                    List<String> warnings = new ArrayList<>();
                    if (result.missingMetrics()>0 || result.negativeEnrichment()>0)
                        warnings.add("After QC, "+result.missingMetrics()+" cells had missing doublet metrics and "+result.negativeEnrichment()+
                                " had negative enrichment. Inspect the scores and upstream logs before interpreting retained cells as singlets.");
                    if (result.retained().isEmpty()) warnings.add("No cells passed. Check the selected study profile and input population.");
                    if (!warnings.isEmpty()) {
                        Files.write(dir.resolve("WARNINGS.md"),warnings);
                        err.println("ARCHR WARNING. "+String.join(" ",warnings));
                    }
                    Files.move(pending,dir.resolve("results"));
                    manifest.put("analysis_status",warnings.isEmpty() ? "completed" : "completed-with-warnings");
                } catch (Exception failure) {
                    status[0] = failure instanceof Unavailable ? 3 : 2;
                    manifest.put("analysis_status",status[0]==3 ? "skipped-dependency-unavailable" : "failed");
                    String message = "ARCHR "+(status[0]==3 ? "SKIPPED" : "FAILED")+". "+failure.getMessage()+
                            " Check WARNINGS.md and any ArchR logs, then retry in a new output directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n");
                    err.println(message);
                } finally {
                    removeTemporary(pending);
                    removeTemporary(scratch);
                }
            });
            return status[0];
        } catch (Exception error) { err.println("ARCHR FAILED. "+error.getMessage()); return 2; }
    }
    private static class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String reason) {super(reason+" Supply --rscript from the environment in docs/archr.md.");}
    }
    private static Path rscript(String name) throws IOException {
        Path path = Path.of(name);
        if (path.isAbsolute() || path.getParent()!=null) {
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path.toRealPath();
        } else {
            for (String folder : System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
                if (folder.isBlank()) continue;
                for (String candidate : File.separatorChar=='\\' ? List.of(name,name+".exe") : List.of(name)) {
                    Path entry = Path.of(folder,candidate);
                    if (Files.isRegularFile(entry) && Files.isExecutable(entry)) return entry.toRealPath();
                }
            }
        }
        throw new Unavailable("Rscript not found: "+name);
    }
    private static void removeTemporary(Path dir) throws IOException {
        if (Files.exists(dir)) try (var entries=Files.walk(dir)) {
            for (Path p : entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
        }
    }
}
