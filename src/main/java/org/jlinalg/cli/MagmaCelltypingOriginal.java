/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.TimeUnit;

final class MagmaCelltypingOriginal {
    private MagmaCelltypingOriginal() {}
    static List<String> modes(String choice) throws IOException {
        return switch(choice) {
            case "linear" -> List.of("Linear");
            case "top-decile" -> List.of("Top 10%");
            case "both" -> List.of("Linear","Top 10%");
            default -> throw new IOException("--mode must be linear, top-decile or both");
        };
    }
    static void run(Map<String,String> opts, Path stage, Map<String,Object> details, List<String> warnings) throws Exception {
        String mode=opts.getOrDefault("mode","linear");
        List<String> requested=modes(mode);
        int level=FollowupSupport.integer(opts,"level",1,1,Integer.MAX_VALUE);
        int up=FollowupSupport.integer(opts,"upstream-kb",35,0,Integer.MAX_VALUE);
        int down=FollowupSupport.integer(opts,"downstream-kb",10,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        boolean prepared=FollowupSupport.bool(opts,"prepared-ctd",false);
        String species=opts.getOrDefault("ctd-species","human");
        if(!List.of("human","mouse").contains(species)) throw new IOException("--ctd-species must be human or mouse");
        if(prepared && species.equals("mouse")) throw new IOException("--prepared-ctd true requires human-mapped matrices; choose --ctd-species human or prepare the raw mouse reference");
        var inputs=new LinkedHashMap<String,Path>();
        for (String key:List.of("genes-raw","genes-out","ctd"))
            inputs.put(key,regular(Path.of(FollowupSupport.required(opts,key))));
        if(!System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("linux"))
            throw new NoSuchFileException("Select a Linux host with MAGMA.Celltyping 2.0.15 and an unmodified MAGMA 1.10 installation");
        Path installation=Path.of(opts.getOrDefault("runtime-dir",Path.of(System.getProperty("user.home"),
                ".local","opt","omicsmatic","magma-celltyping","2.0.15").toString())).toAbsolutePath().normalize();
        Path magma=regular(Path.of(opts.getOrDefault("magma",installation.resolve("bin/magma").toString())));
        if(!Files.isExecutable(magma)) throw new NoSuchFileException("MAGMA lacks execute permission at "+magma);
        var hashes=new LinkedHashMap<String,String>();
        for(var entry:inputs.entrySet()) hashes.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        details.put("input_sha256",hashes);
        details.put("magma_executable_sha256",FollowupSupport.hash(magma));
        details.put("expected_package","MAGMA.Celltyping 2.0.15");
        details.put("annotation_level",level);
        details.put("input_species",species);
        details.put("modes",requested);
        Path driver=stage.resolve("run.R");
        try(var embedded=MagmaCelltypingOriginal.class.getResourceAsStream("/org/jlinalg/magmacelltyping/run.R")) {
            if(embedded==null) throw new IOException("Packaged MAGMA.Celltyping R entrypoint is missing");
            Files.copy(embedded,driver);
        }
        details.put("r_entrypoint_sha256",FollowupSupport.hash(driver));
        String prefix="gwas."+up+"UP."+down+"DOWN";
        Path parent=Files.createDirectories(stage.resolve("original/MAGMA_Files").resolve(prefix));
        Path raw=parent.resolve(prefix+".genes.raw"), genes=parent.resolve(prefix+".genes.out");
        try {
            Files.createSymbolicLink(raw,inputs.get("genes-raw"));
            Files.createSymbolicLink(genes,inputs.get("genes-out"));
            var command=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",
                    "run.R",inputs.get("ctd").toString(),Integer.toString(level),mode,Boolean.toString(prepared),
                    Integer.toString(up),Integer.toString(down),magma.toString(),species));
            ProcessBuilder builder=new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true)
                    .redirectOutput(stage.resolve("runtime.log").toFile());
            var env=builder.environment();
            if(opts.containsKey("r-library") || Files.isDirectory(installation.resolve("Rlib"))) {
                Path lib=Path.of(opts.getOrDefault("r-library",installation.resolve("Rlib").toString())).toAbsolutePath().normalize();
                if(!Files.isDirectory(lib)) throw new NoSuchFileException("R package library "+lib);
                env.put("R_LIBS_USER",lib.toString());
            }
            env.put("TMPDIR","/tmp");
            details.put("command",command);
            int exit=execute(builder,timeout);
            details.put("r_exit",exit);
            Path missing=stage.resolve("missing-prerequisite.txt");
            if(exit==3 && Files.isRegularFile(missing)) throw new NoSuchFileException(Files.readString(missing).strip());
            if(exit!=0) throw new IOException("Original R workflow exited "+exit+"; inspect runtime.log");
            Path notes=stage.resolve("upstream-warnings.txt");
            if(Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
            details.put("rows_per_mode",inspect(stage.resolve("results.tsv"),requested,level,warnings));
        } finally {
            Files.deleteIfExists(raw); Files.deleteIfExists(genes);
            Files.deleteIfExists(driver);
        }
    }

    private static Path regular(Path p) throws IOException {
        if(!Files.exists(p)) throw new NoSuchFileException(p.toString());
        if(!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Expected a nonempty regular file: "+p);
        return p.toRealPath();
    }
    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process child;
        try {child=builder.start();} catch(IOException missing) {
            throw new NoSuchFileException("Unable to run Rscript. Install R or select --rscript ("+missing.getMessage()+")");
        }
        try {
            if(!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original analysis exceeded --timeout-seconds="+timeout);
            return child.exitValue();
        } finally {
            if(child.isAlive()) {
                var descendants=OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for(var p:descendants) if(p.isAlive()) p.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    static Map<String,Integer> inspect(Path file,List<String> modes,int level,List<String> warnings) throws IOException {
        if(!Files.isRegularFile(file)) throw new IOException("Original R workflow produced no association table");
        Map<String,Integer> rows=new LinkedHashMap<>(), finite=new LinkedHashMap<>();
        for(String m:modes){rows.put(m,0);finite.put(m,0);}
        var seen=new HashSet<List<String>>();
        try(BufferedReader in=Files.newBufferedReader(file)) {
            String first=in.readLine();
            if(first==null) throw new IOException("Empty original association table");
            var header=List.of(first.split("\t",-1));
            if(!header.containsAll(List.of("Celltype","TYPE","OBS_GENES","SE","P","BETA","BETA_STD","EnrichmentMode","input_level")))
                throw new IOException("Missing original association column in "+first);
            String line;
            while((line=in.readLine())!=null) {
                String[] v=line.split("\t",-1);
                if(v.length!=header.size()) throw new IOException("Incomplete original association row");
                String mode=v[header.indexOf("EnrichmentMode")], cell=v[header.indexOf("Celltype")], p=v[header.indexOf("P")];
                if(!rows.containsKey(mode) || !Integer.toString(level).equals(v[header.indexOf("input_level")]) ||
                        !v[header.indexOf("TYPE")].equals(mode.equals("Linear")?"COVAR":"SET") || cell.isBlank() || !seen.add(List.of(mode,cell)))
                    throw new IOException("Unexpected or repeated original association for "+mode+" / "+cell);
                rows.merge(mode,1,Integer::sum);
                if(p.equals("NA") || p.equals("NaN")) continue;
                double value;
                try {value=Double.parseDouble(p);}catch(NumberFormatException e){throw new IOException("Invalid original P value "+p,e);}
                if(!Double.isFinite(value) || value<0 || value>1) throw new IOException("Invalid original P value "+p);
                finite.merge(mode,1,Integer::sum);
            }
        }
        for(String mode:modes) {
            if(finite.get(mode)==0) throw new IOException("No reportable original associations for "+mode);
            int dropped=rows.get(mode)-finite.get(mode);
            if(dropped>0) warnings.add("Original "+mode+" analysis returned "+dropped+" missing P values. Inspect the retained effects, gene overlap and raw MAGMA output.");
        }
        return rows;
    }
}
