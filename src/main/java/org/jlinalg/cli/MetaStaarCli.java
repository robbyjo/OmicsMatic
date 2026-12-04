/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class MetaStaarCli {
    static final String HELP = """
            metastaar --method worker --gds genotypes.gds --samples samples.tsv --study NAME --trait NAME
                      --family gaussian|binomial --build NAME --chr N --start BP --end BP --out NEW_DIR
                      [--covariates age,sex] [--kinship GRM.mtx --kinship-ids samples.txt]
                      [--cov-maf 0.05] [--segment-size 500000] [--digits 3] [--missing error|major] [--qc pass|all]
            metastaar --method meta --cohorts cohort-results.tsv --sets variant-sets.tsv --out NEW_DIR
                      [--rare-maf 0.01] [--min-variants 2]
            Both methods accept --rscript PATH, --r-library DIR and --timeout-minutes 480.
            The cohort list has one column named results containing worker result directory paths.
            The sets table begins with set, chr, pos, ref, alt, followed by optional PHRED annotation columns.
            Always review WARNINGS.md, especially for binary traits with few cases. See docs/metastaar.md.
            """;

    private static final Set<String> COMMON = Set.of("method","out","rscript","r-library","timeout-minutes");
    private static final Set<String> WORKER = Set.of("gds","samples","study","trait","family","build","chr","start","end",
            "covariates","kinship","kinship-ids","cov-maf","segment-size","digits","missing","qc");
    private static final Set<String> META = Set.of("cohorts","sets","rare-maf","min-variants");
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var all=new HashSet<>(COMMON); all.addAll(WORKER); all.addAll(META);
            var options=options(args,all);
            String method=required(options,"method");
            var allowed=new HashSet<>(COMMON);
            switch (method) {
                case "worker" -> allowed.addAll(WORKER);
                case "meta" -> allowed.addAll(META);
                default -> throw new IOException("Unknown MetaSTAAR method "+method);
            }
            if (!allowed.containsAll(options.keySet())) throw new IOException("Incompatible MetaSTAAR options");
            int[] status={0};
            externalTransaction(options,"metastaar",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                Path results=Files.createDirectory(work.resolve("results"));
                Path notices=work.resolve("warnings.txt");
                var hashes=new LinkedHashMap<Path,String>();
                List<String> messages=new ArrayList<>();
                try {
                    var opts=new LinkedHashMap<>(options);
                    opts.put("workspace",work.toString());
                    opts.put("out",results.toString());
                    if (method.equals("worker")) {
                        for (String k:List.of("study","trait","build","family","chr","start","end")) required(opts,k);
                        for (String k:List.of("gds","samples")) opts.put(k,track(Path.of(required(opts,k)),hashes).toString());
                        if (opts.containsKey("kinship") != opts.containsKey("kinship-ids"))
                            throw new IOException("Supply both --kinship and --kinship-ids for a related-sample model");
                        for (String k:List.of("kinship","kinship-ids")) if(opts.containsKey(k))
                            opts.put(k,track(Path.of(opts.get(k)),hashes).toString());
                    } else {
                        opts.put("sets",track(Path.of(required(opts,"sets")),hashes).toString());
                        Path cohorts=track(Path.of(required(opts,"cohorts")),hashes);
                        Path resolved=work.resolve("cohorts.tsv");
                        resolveCohorts(cohorts,resolved,hashes);
                        opts.put("cohorts",resolved.toString());
                    }
                    if (opts.containsKey("r-library")) {
                        Path lib=Path.of(opts.get("r-library")).toAbsolutePath();
                        if (!Files.isDirectory(lib)) throw new Missing("Install the MetaSTAAR R packages and set --r-library to the private library");
                        opts.put("r-library",lib.toString());
                    }
                    Path driver=work.resolve("metastaar.R");
                    try (var source=MetaStaarCli.class.getResourceAsStream("metastaar.R")) {
                        if (source==null) throw new IOException("Missing packaged MetaSTAAR R driver");
                        Files.copy(source,driver);
                    }
                    List<String> cmd=new ArrayList<>(List.of(executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",driver.toString()));
                    opts.forEach((key,value)->{if (!key.equals("rscript") && !key.equals("timeout-minutes")) {cmd.add(key);cmd.add(value);}});
                    Path failure=work.resolve("error.txt");
                    launch(cmd,dir.resolve("R.log"),integer(options,"timeout-minutes",480,1,10080),failure);
                    if (method.equals("worker")) {
                        try (var stream=Files.list(results)) {
                            List<String> lines=new ArrayList<>();
                            for (Path f:stream.sorted().toList()) lines.add(hash(f)+"  "+f.getFileName());
                            Files.write(results.resolve("worker-files.sha256"),lines);
                        }
                    }
                    RegenieRuntime.verify(hashes);
                    var provenance=new LinkedHashMap<String,String>();
                    hashes.forEach((k,v)->provenance.put(k.toString(),v));
                    manifest.put("input_sha256",provenance);
                    manifest.put("analysis_status",Files.exists(notices)?"completed-with-warning":"completed");
                    Files.move(results,dir.resolve("results"));
                } catch (Exception e) {
                    status[0]=e instanceof Missing?3:2;
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    messages.add((status[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage());
                } finally {
                    if (Files.exists(notices)) messages.addAll(Files.readAllLines(notices));
                    try (var stream=Files.walk(work)) {
                        for (Path p:stream.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                    if (!messages.isEmpty()) {
                        String text="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",messages)+"\n";
                        Files.writeString(dir.resolve("WARNINGS.md"),text);err.print(text);
                    }
                }
            });
            if (status[0]==0) out.println("MetaSTAAR results written to "+options.get("out"));
            return status[0];
        } catch (Exception e) { err.println("ERROR. "+e.getMessage()+"\nSee metastaar --help.");return 2; }
    }

    private static Path track(Path f,Map<Path,String> hashes) throws IOException {
        Path p=f.toRealPath();
        if(!Files.isRegularFile(p)) throw new IOException("Expected input file "+p);
        if(!hashes.containsKey(p)) hashes.put(p,hash(p));
        return p;
    }

    private static void resolveCohorts(Path sheet,Path resolved,Map<Path,String> hashes) throws IOException {
        List<String> lines=Files.readAllLines(sheet);
        if(lines.size()<3 || !lines.get(0).equals("results")) throw new IOException("The cohort sheet needs header results and at least two independent cohorts");
        Set<Path> dirs=new LinkedHashSet<>();
        for(String line:lines.subList(1,lines.size())) {
            if(line.isBlank() || line.contains("\t")) throw new IOException("Invalid path in cohort sheet");
            Path dir=sheet.getParent().resolve(line).toRealPath();
            if(!dirs.add(dir)) throw new IOException("Repeated worker directory "+dir);
            Path index=track(dir.resolve("worker-files.sha256"),hashes);
            Set<String> names=new HashSet<>();
            for(String entry:Files.readAllLines(index)) {
                String[] pair=entry.split("  ",2);
                if(pair.length!=2 || !pair[0].matches("[0-9a-f]{64}") || !pair[1].matches("[A-Za-z0-9_.-]+") || !names.add(pair[1]))
                    throw new IOException("Invalid worker checksum in "+index);
                Path input=track(dir.resolve(pair[1]),hashes);
                if(!input.getParent().equals(dir) || !hashes.get(input).equals(pair[0])) throw new IOException("Worker file changed: "+input);
            }
            try(var stream=Files.list(dir)) {
                Set<String> actual=new HashSet<>(stream.map(f->f.getFileName().toString()).toList());
                actual.remove("worker-files.sha256");
                if(!names.contains("worker.tsv") || !actual.equals(names)) throw new IOException("Worker directory and checksum inventory differ: "+dir);
            }
        }
        Files.write(resolved,dirs.stream().map(Path::toString).toList());
    }

    private static void launch(List<String> cmd,Path log,int minutes,Path failure) throws Exception {
        Process p;
        try { p=new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException e) { throw new Missing("Install R and MetaSTAAR 0.9.6.3. Supply --rscript and --r-library."); }
        try {
            if(!p.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("MetaSTAAR exceeded --timeout-minutes. Inspect R.log.");
            String detail=Files.exists(failure)?Files.readString(failure).strip():"Inspect R.log.";
            if(p.exitValue()==3) throw new Missing(detail);
            if(p.exitValue()!=0) throw new IOException(detail);
        } finally {
            if(p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor(); }
        }
    }
    private MetaStaarCli() {}
}
