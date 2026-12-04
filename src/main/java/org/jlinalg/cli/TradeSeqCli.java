/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;
import org.jlinalg.cli.TradeSeqSelection.Profile;

final class TradeSeqCli {
    static final String HELP = """
            tradeseq --profile trajectory|emergence|mullerian-axis|wolffian-axis|fallopian-axis|epididymal-axis|commot-receiver
                     --matrix counts.mtx --features genes.txt --barcodes cells.txt
                     --pseudotime time.tsv --weights weights.tsv --out NEW_DIR
                     [--rscript PATH] [--r-library DIR] [--seed 7] [--timeout-minutes 480]
            tradeseq --profile PROFILE --statistics associations.tsv --out NEW_DIR
            Named trajectory tables start with cell and have one column per lineage.
            Supply the gene-filtered count matrix used for the fit, with raw counts in genes by cells order.
            The receiver profile requires historical tradeSeq 1.0.1. Other profiles use 1.16.0.
            The Java statistics operation applies the profile's selection to existing association results.
            """;
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var o=options(args,Set.of("profile","matrix","features","barcodes","pseudotime","weights","out","statistics",
                                      "rscript","r-library","seed","timeout-minutes"));
            Profile profile=Profile.parse(required(o,"profile"));
            boolean existing=o.containsKey("statistics");
            if (existing && !Set.of("statistics","profile","out").containsAll(o.keySet()))
                throw new IOException("--statistics accepts only --profile and --out");
            int[] status={0};
            externalTransaction(o,"tradeseq",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                var messages=new ArrayList<String>();
                var inputs=new LinkedHashMap<Path,String>();
                try {
                    Path result=Files.createDirectory(work.resolve("results"));
                    List<String> cmd=new ArrayList<>();
                    int timeout=integer(o,"timeout-minutes",480,1,10080);
                    Path stats;
                    if (existing) stats=track(required(o,"statistics"),inputs);
                    else {
                        Path script=work.resolve("workflow.R");
                        try (var in=TradeSeqCli.class.getResourceAsStream("tradeseq.R")) {
                            if (in==null) throw new IOException("Missing packaged tradeSeq driver");
                            Files.copy(in,script);
                        }
                        String lib=o.containsKey("r-library")?Path.of(o.get("r-library")).toAbsolutePath().toString():"";
                        if (!lib.isEmpty() && !Files.isDirectory(Path.of(lib))) throw new Missing("R package directory is absent.");
                        Collections.addAll(cmd,executable(o.getOrDefault("rscript","Rscript")),"--vanilla",script.toString(),"fit",
                                profile.label(),result.toString(),work.toString(),lib,
                                Integer.toString(integer(o,"seed",7,0,Integer.MAX_VALUE)));
                        for (String name:List.of("matrix","features","barcodes","pseudotime","weights"))
                            cmd.add(track(required(o,name),inputs).toString());
                        cmd.add(Integer.toString(profile.knots));
                        launch(cmd,dir,timeout);
                        stats=result.resolve(profile==Profile.COMMOT_RECEIVER?"receiver-statistics.tsv":"associations.tsv");
                    }
                    int hits=TradeSeqSelection.select(stats,result.resolve("selected.tsv"),profile);
                    manifest.put("selected_rows",hits);
                    if (hits==0) messages.add("No genes met the selection criteria. Inspect the association table before downstream analysis.");
                    if (!existing && profile!=Profile.TRAJECTORY && profile!=Profile.EMERGENCE) {
                        cmd.set(3,"smooth");
                        launch(cmd,dir,timeout);
                    }
                    if (!existing && profile==Profile.COMMOT_RECEIVER && hits<=2)
                        messages.add("The original COMMOT workflow omits smoothing with at most two selected genes. Inspect receiver-statistics.tsv.");
                    if (!existing) try (var lines=Files.lines(dir.resolve("R.log"))) {
                        if (lines.anyMatch(x->x.toLowerCase(Locale.ROOT).contains("warning")))
                            messages.add("Review the original R warnings in R.log and gene-level diagnostics before interpreting results.");
                    }
                    RegenieRuntime.verify(inputs);
                    var hashes=new LinkedHashMap<String,String>(); inputs.forEach((k,v)->hashes.put(k.toString(),v));
                    manifest.put("input_sha256",hashes);
                    manifest.put("analysis_status",messages.isEmpty()?"completed":"completed-with-warning");
                    Files.move(result,dir.resolve("results"));
                } catch (Exception e) {
                    status[0]=e instanceof Missing?3:2;
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    messages.add((status[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage());
                } finally {
                    try (var files=Files.walk(work)) {
                        for (var f:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);
                    }
                    if (!messages.isEmpty()) {
                        String message="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",messages)+"\n";
                        Files.writeString(dir.resolve("WARNINGS.md"),message);err.print(message);
                    }
                }
            });
            if (status[0]==0) out.println("tradeSeq results written to "+o.get("out"));
            return status[0];
        } catch (Exception e) { err.println("ERROR. "+e.getMessage()+"\nSee tradeseq --help.");return 2; }
    }

    private static Path track(String file,Map<Path,String> inputs) throws IOException {
        Path p=Path.of(file).toRealPath();
        if (!Files.isRegularFile(p)) throw new IOException("Missing input file "+file);
        inputs.put(p,hash(p));
        return p;
    }
    private static void launch(List<String> command,Path dir,int minutes) throws Exception {
        Process process;
        try { process=new ProcessBuilder(command).redirectErrorStream(true)
                    .redirectOutput(ProcessBuilder.Redirect.appendTo(dir.resolve("R.log").toFile())).start(); }
        catch (IOException e) { throw new Missing("Install the matching R environment and supply its --rscript and --r-library paths."); }
        try {
            if (!process.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("R exceeded --timeout-minutes. Inspect R.log and adjust the limit.");
            if (process.exitValue()==3) throw new Missing("Install the original package edition for this profile. See R.log and docs/tradeseq.md.");
            if (process.exitValue()!=0) throw new IOException("Original tradeSeq failed. Inspect R.log and the gene, cell and lineage identifiers.");
        } finally {
            if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor(); }
        }
    }
    private TradeSeqCli() {}
}
