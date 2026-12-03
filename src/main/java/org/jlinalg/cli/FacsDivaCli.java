/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class FacsDivaCli {
    private FacsDivaCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    facsdiva --method counts --experiment EXPORT.xml --out NEW_DIR
                    facsdiva --method scatter --experiment EXPORT.xml --specimen NAME --tube NAME
                        --fcs TUBE.fcs --population GATE_PATH --scatter-order recorded|swap-height-width --out NEW_DIR
                    facsdiva --method replay --experiment EXPORT.xml --specimen NAME --tube NAME
                        --fcs TUBE.fcs --scatter-order recorded|swap-height-width --out NEW_DIR
                        [--rscript RSCRIPT] [--timeout SECONDS]
                    Counts reads the saved tube populations. Replay uses CytoML 2.22.0 and writes
                    event memberships and both saved and recomputed counts. See docs/facsdiva.md.
                    """);
            return 0;
        }
        try {
            var o=options(args,Set.of("method","experiment","specimen","tube","fcs","population","scatter-order","rscript","timeout","out"));
            String method=required(o,"method");
            boolean replay=method.equals("replay");
            boolean scatterMode=method.equals("scatter");
            if (!replay && !scatterMode && !method.equals("counts")) throw new IOException("Choose counts, scatter or replay");
            if (o.containsKey("population")!=scatterMode || (!replay && (o.containsKey("rscript") || o.containsKey("timeout"))))
                throw new IOException("Specify a population for scatter. Runtime options apply to replay.");
            if (method.equals("counts") && List.of("specimen","tube","fcs","scatter-order").stream().anyMatch(o::containsKey))
                throw new IOException("Tube selection and runtime options apply only to replay");
            Path xml=Path.of(required(o,"experiment")).toRealPath();
            int[] status={0};
            externalTransaction(o,"facsdiva",(dir,manifest)->{
                Path pending=Files.createDirectory(dir.resolve("pending"));
                Path scratch=Files.createDirectory(dir.resolve("scratch"));
                try {
                    var pins=new LinkedHashMap<Path,String>();
                    pins.put(xml,hash(xml));
                    var experiment=new DivaExperiment(xml);
                    manifest.put("experiment_name",experiment.name);
                    manifest.put("export_version",experiment.version);
                    var warnings=new ArrayList<String>();
                    if (replay || scatterMode) {
                        var tube=experiment.select(required(o,"specimen"),required(o,"tube"));
                        String scatter=required(o,"scatter-order");
                        if (!Set.of("recorded","swap-height-width").contains(scatter)) throw new IOException("Choose recorded or swap-height-width");
                        Path fcs=Path.of(required(o,"fcs")).toRealPath();
                        if (!tube.filename().matches("[A-Za-z0-9][A-Za-z0-9._ -]*\\.[fF][cC][sS]") ||
                                !fcs.getFileName().toString().equals(tube.filename()))
                            throw new IOException("Supply the FCS file named in this tube's data_filename: "+tube.filename());
                        if (tube.gates().keySet().stream().anyMatch(g->g.contains("/")))
                            throw new IOException("A slash in a gate name is ambiguous in CytoML paths");
                        pins.put(fcs,hash(fcs));
                        Map<String,Long> counts;
                        if (scatterMode) {
                            counts=DivaScatter.run(tube,fcs,required(o,"population"),scatter,pending.resolve("membership.tsv"),warnings);
                        } else {
                            Path binary=rscript(o.get("rscript"));
                            pins.put(binary,hash(binary));
                            Path driver=dir.resolve("facsdiva.R");
                            try (var in=FacsDivaCli.class.getResourceAsStream("facsdiva.R")) {
                                if (in==null) throw new IOException("Missing packaged FACSDiva replay script");
                                Files.copy(in,driver);
                            }
                            Files.copy(fcs,scratch.resolve(tube.filename()));
                            var cmd=List.of(binary.toString(),"--vanilla",driver.toString(),xml.toString(),tube.specimen(),
                                    tube.name(),scatter,pending.toString(),tube.filename());
                            try { process(cmd,scratch,integer(o,"timeout",3600,1,604800)); }
                            finally {
                                Path log=scratch.resolve("external.log");
                                if (Files.exists(log)) Files.move(log,dir.resolve("external.log"));
                            }
                            if (Files.exists(pending.resolve("skip.txt"))) throw new Unavailable(Files.readString(pending.resolve("skip.txt")).strip());
                            counts=readRecomputed(pending,tube);
                        }
                        writeReport(pending,List.of(tube),counts,warnings);
                        manifest.put("scatter_order",scatter);
                    } else writeReport(pending,experiment.tubes,null,warnings);
                    RegenieRuntime.verify(pins);
                    var hashes=new LinkedHashMap<String,String>();
                    pins.forEach((p,h)->hashes.put(p.toString(),h));
                    manifest.put("input_sha256",hashes);
                    if (!warnings.isEmpty()) {
                        Files.write(dir.resolve("WARNINGS.md"),warnings);
                        err.println("FACSDIVA WARNING. "+String.join(" ",warnings));
                    }
                    Files.move(pending,dir.resolve("results"));
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                } catch(Exception ex) {
                    status[0]=ex instanceof Unavailable ? 3 : 2;
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    String msg="FACSDIVA "+(status[0]==3?"SKIPPED. ":"FAILED. ")+ex.getMessage()+
                            " Read WARNINGS.md and external.log if present. Retry in a new directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),msg+"\n"); err.println(msg);
                } finally { remove(pending); remove(scratch); }
            });
            return status[0];
        } catch(Exception ex) { err.println("FACSDIVA FAILED. "+ex.getMessage()); return 2; }
    }

    private static Map<String,Long> readRecomputed(Path pending,DivaExperiment.Tube t) throws IOException {
        var counts=new LinkedHashMap<String,Long>();
        try (var in=Files.newBufferedReader(pending.resolve("recomputed.tsv"))) {
            if (!"population\tcount".equals(in.readLine())) throw new IOException("Missing replay count header");
            for (String line;(line=in.readLine())!=null;) {
                String[] v=line.split("\t",-1);
                if (v.length!=2 || !t.gates().containsKey(v[0])) throw new IOException("Unexpected gate in replay: "+line);
                long n=Long.parseLong(v[1]);
                if (n<0 || counts.putIfAbsent(v[0],n)!=null) throw new IOException("Invalid or duplicate replay count");
            }
        }
        if (!counts.keySet().equals(t.gates().keySet()) || counts.get("All Events")!=t.gates().get("All Events").count())
            throw new IOException("Replayed gate set or total event population disagrees with the selected tube");
        if (!Files.isRegularFile(pending.resolve("membership.tsv"))) throw new IOException("No event membership file");
        return counts;
    }

    private static void writeReport(Path dir,List<DivaExperiment.Tube> tubes,Map<String,Long> recomputed,List<String> warnings) throws IOException {
        int different=0, empty=0;
        try (var report=Files.newBufferedWriter(dir.resolve("populations.tsv"))) {
            report.write("specimen\ttube\tdata_filename\tpopulation\tparent\tclassifier\tenabled\tsaved_count\tsaved_percent_parent\tsaved_percent_total");
            if (recomputed!=null) report.write("\trecomputed_count\tdifference\trecomputed_percent_parent\trecomputed_percent_total");
            report.write('\n');
            for (var t:tubes) {
                long total=t.gates().get("All Events").count();
                if (total==0) empty++;
                for (var g:t.gates().values()) {
                    if (recomputed!=null && !recomputed.containsKey(g.path())) continue;
                    String parent=g.parent().isEmpty()?g.path():g.parent();
                    var fields=new ArrayList<>(List.of(t.specimen(),t.name(),t.filename(),g.path(),g.parent(),g.type(),
                            Boolean.toString(g.enabled()),Long.toString(g.count()),DivaExperiment.percent(g.count(),t.gates().get(parent).count()),
                            DivaExperiment.percent(g.count(),total)));
                    if (recomputed!=null) {
                        long n=recomputed.get(g.path()),diff=n-g.count();
                        if (n>recomputed.get(parent)) throw new IOException("Recomputed child count exceeds its parent");
                        if (diff!=0) different++;
                        fields.addAll(List.of(Long.toString(n),Long.toString(diff),DivaExperiment.percent(n,recomputed.get(parent)),DivaExperiment.percent(n,total)));
                    }
                    row(report,fields.toArray(String[]::new));
                }
            }
        }
        if (empty>0) warnings.add(empty+" tubes have zero saved total events. Percentages with zero denominators are NA. Check the original recording.");
        if (different>0) warnings.add(different+" populations differ from the saved FACSDiva counts. Inspect both counts, gate scales, compensation and scatter ordering before interpreting results.");
    }

    private static Path rscript(String chosen) throws IOException {
        if (chosen==null) {
            Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","cytoml","2.22.0","bin","Rscript");
            if (Files.isExecutable(installed)) return installed.toRealPath();
            chosen="Rscript";
        }
        Path p=Path.of(chosen);
        if (p.isAbsolute() || p.getParent()!=null) {
            if (Files.isRegularFile(p) && Files.isExecutable(p)) return p.toRealPath();
        } else for (String folder:System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
            if (folder.isBlank()) continue;
            for (String n:File.separatorChar=='\\'?List.of(chosen,chosen+".exe"):List.of(chosen)) {
                Path f=Path.of(folder,n);
                if (Files.isRegularFile(f) && Files.isExecutable(f)) return f.toRealPath();
            }
        }
        throw new Unavailable("Supply --rscript from the CytoML 2.22.0 environment or use counts on the experiment XML.");
    }
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }
    private static void remove(Path folder) throws IOException {
        if (Files.exists(folder)) try(var entries=Files.walk(folder)) {
            for(Path p:entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
        }
    }
}
