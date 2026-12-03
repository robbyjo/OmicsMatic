/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class IlastikCli {
    private static final Set<String> MASK = Set.of("given-mask","target-mask","given-value","target-value");
    private static final Set<String> MODEL = Set.of("home","project","image","dataset","export","training-map","threads","ram-mb","timeout");
    private static final String SETUP = "Install the pinned Linux x86_64 distribution with tools/literature/ilastik/install.py --allow-install, or supply its existing --home. Skip prediction if installation is unavailable.";
    private IlastikCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    ilastik --method predict|retrain --home HOME --project MODEL.ilp --image IMAGE --out NEW_DIR
                      --dataset PATH for HDF5 input. --export probabilities|probabilities-u16|labels (default probabilities).
                      --training-map TSV optionally maps stored training lanes to restored images.
                      --threads 2 --ram-mb 2048 --timeout 3600. Use trusted Pixel Classification projects.
                      Retrain fits stored annotations using original ilastik and saves a new classifier.
                    ilastik --method colocalization --given-mask A.tif --target-mask B.tif --out NEW_DIR
                      --given-value 1 --target-value 1. Supply registered single-band integer PNG/TIFF masks.
                      Returns shared positive pixels divided by positive pixels in the conditioning mask A.
                    """);
            return 0;
        }
        try {
            var allowed = new HashSet<>(Set.of("method","out")); allowed.addAll(MODEL); allowed.addAll(MASK);
            var options = options(args,allowed);
            String method = required(options,"method");
            if (!Set.of("predict","retrain","colocalization").contains(method)) throw new IllegalArgumentException("Unknown ilastik method");
            var applicable = new HashSet<>(Set.of("method","out"));
            applicable.addAll(method.equals("colocalization") ? MASK : MODEL);
            if (!applicable.containsAll(options.keySet())) throw new IllegalArgumentException("Inapplicable option for "+method);
            int[] code = {0};
            externalTransaction(options,"ilastik-"+method,(dir,manifest)->{
                String status = "completed";
                try {
                    if (method.equals("colocalization")) {
                        if (!IlastikColocalization.run(options,dir,manifest)) status = "completed-with-warnings";
                    } else {
                        code[0] = predict(options,dir,manifest);
                        if (code[0]!=0) throw new IOException(code[0]==3 ? SETUP : "Inspect runtime.log for the project, training lane or image error. Correct the input and rerun in a new directory.");
                    }
                } catch (Exception e) {
                    if (code[0]!=3) code[0]=2;
                    status = code[0]==3 ? "skipped-dependency-unavailable" : "failed";
                    Files.writeString(dir.resolve("WARNINGS.md"),"# ILASTIK "+status.toUpperCase(java.util.Locale.ROOT)+"\n\n"+e.getMessage()+"\n");
                }
                if (status.equals("completed") && Files.exists(dir.resolve("WARNINGS.md"))) status="completed-with-warnings";
                manifest.put("analysis_status",status);
            });
            Path dest = Path.of(required(options,"out")).toAbsolutePath().normalize();
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.println("ILASTIK. Read "+dest.resolve("WARNINGS.md"));
            if (code[0]==0) out.println("Results in "+dest);
            return code[0];
        } catch (Exception e) {
            err.println("ILASTIK FAILED. "+e.getMessage());
            return 2;
        }
    }

    private static int predict(Map<String,String> o, Path dir, Map<String,Object> manifest) throws Exception {
        Path home = Path.of(required(o,"home")).toAbsolutePath().normalize();
        Path python = home.resolve("bin/python"), launcher=home.resolve("run_ilastik.sh");
        if (!Files.isExecutable(python) || !Files.isExecutable(launcher)) return 3;
        String export = o.getOrDefault("export","probabilities");
        if (!Set.of("probabilities","probabilities-u16","labels").contains(export)) throw new IOException("Select probabilities, probabilities-u16 or labels for --export");
        int threads = integer(o,"threads",2,1,256), ram = integer(o,"ram-mb",2048,128,1_048_576);
        int timeout = integer(o,"timeout",3600,1,604800);
        var hashes = new LinkedHashMap<Path,String>();
        var command = new ArrayList<>(List.of(python.toString(),"-I","-B","driver.py","--home",home.toString(),"--method",o.get("method"),"--export",export));
        for (String key : List.of("project","image","training-map")) {
            if (key.equals("training-map") && !o.containsKey(key)) continue;
            Path file = Path.of(required(o,key)).toRealPath();
            hashes.put(file,hash(file)); command.addAll(List.of("--"+key,file.toString()));
        }
        if (o.containsKey("dataset")) command.addAll(List.of("--dataset",required(o,"dataset")));
        manifest.put("input_files_sha256",hashes.entrySet().stream().collect(java.util.stream.Collectors.toMap(e->e.getKey().toString(),Map.Entry::getValue)));
        manifest.put("launcher_sha256",hash(launcher));
        Path work=Files.createDirectory(dir.resolve("work"));
        try {
            try (var in=IlastikCli.class.getResourceAsStream("/org/jlinalg/omics/ilastik_driver.py")) {
                if (in==null) throw new IOException("Packaged ilastik driver is missing");
                Files.copy(in,work.resolve("driver.py"));
            }
            var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("runtime.log").toFile());
            builder.environment().put("LAZYFLOW_THREADS",Integer.toString(threads));
            builder.environment().put("LAZYFLOW_TOTAL_RAM_MB",Integer.toString(ram));
            builder.environment().put("XDG_CONFIG_HOME",work.resolve("config").toString());
            builder.environment().put("XDG_CACHE_HOME",work.resolve("cache").toString());
            builder.environment().put("TMPDIR",work.toString());
            Process p;
            try { p=builder.start(); } catch (IOException e) { Files.writeString(dir.resolve("runtime.log"),e.toString()); return 3; }
            try {
                if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("ilastik exceeded the timeout. Check runtime.log and the requested resources.");
            } finally {
                if (p.isAlive()) {
                    OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                    p.destroyForcibly(); p.waitFor();
                }
            }
            if (p.exitValue()!=0) {
                if (p.exitValue()==3) return 3;
                Path failure=work.resolve("failure.txt");
                if (Files.isRegularFile(failure)) throw new IOException(Files.readString(failure).strip()+" See runtime.log and retry with a new output directory.");
                return 2;
            }
            RegenieRuntime.verify(hashes);
            try (var lines=Files.lines(dir.resolve("runtime.log"))) {
                var warnings=lines.filter(line->line.startsWith("WARNING") || line.contains("Warning:"))
                        .map(line->line.replaceFirst("^WARNING [0-9-]+ [0-9:,.]+ ", ""))
                        .distinct().limit(12).toList();
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),
                        "# Upstream ilastik warnings\n\nCheck image, axis and classifier messages before interpreting this output. Tracking-solver messages concern separate workflows. Full messages are in runtime.log.\n\n"+
                        String.join("\n\n",warnings)+"\n");
            }
            Files.move(work.resolve("candidate"),dir.resolve("results"));
            return 0;
        } finally {
            try (var paths=Files.walk(work)) {
                for (Path path : paths.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(path);
            }
        }
    }
}
