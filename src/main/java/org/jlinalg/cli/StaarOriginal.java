/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class StaarOriginal {
    private StaarOriginal() {}
    static final Set<String> OPTIONS=Set.of("genotypes","samples","sets","annotations","kinship","profile","family",
            "trait","covariates","rare-maf","min-variants","release","r-library","rscript","timeout-seconds","out");
    static final List<String> PRODUCTS=List.of("set-tests.tsv","components.tsv","eligible-variants.tsv");
    private static final Set<String> INPUTS=Set.of("genotypes","samples","sets","annotations","kinship");

    static void run(Map<String,String> opts,Path dir,Map<String,Object> details,List<String> notes) throws Exception {
        for (String key:List.of("genotypes","samples","sets")) FollowupSupport.required(opts,key);
        String profile=opts.getOrDefault("profile","standard");
        if (!Set.of("standard","p154").contains(profile)) throw new IOException("--profile must be standard or p154");
        if (!Set.of("gaussian","binomial","auto").contains(opts.getOrDefault("family","auto")))
            throw new IOException("--family must be auto, gaussian or binomial");
        if (profile.equals("p154") && opts.containsKey("kinship"))
            throw new IOException("P154 used an unrelated GLM. Select --profile standard for a kinship model");
        if (opts.containsKey("rare-maf")) {
            double cutoff=FollowupSupport.number(opts,"rare-maf",0.01);
            if (cutoff<=0 || cutoff>0.5) throw new IOException("--rare-maf must be in (0,0.5]");
        }
        FollowupSupport.integer(opts,"min-variants",2,2,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla","run.R"));
        var hashes=new LinkedHashMap<String,String>();
        for (var entry:opts.entrySet()) {
            String key=entry.getKey(),value=entry.getValue();
            if (Set.of("out","r-library","rscript","timeout-seconds").contains(key)) continue;
            if (INPUTS.contains(key)) {
                Path path=Path.of(value).toAbsolutePath().normalize();
                if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
                if (!Files.isRegularFile(path) || Files.size(path)==0) throw new IOException("Expected a nonempty --"+key+" table");
                value=path.toString();
                hashes.put(key,FollowupSupport.hash(path));
            }
            cmd.add(key);
            cmd.add(value);
        }
        details.put("input_sha256",hashes);
        Path lib=null;
        if (opts.containsKey("r-library")) {
            lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new NoSuchFileException("R library "+lib);
        } else if (System.getenv("R_LIBS_USER")==null) {
            Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","staar",
                    opts.getOrDefault("release","0.9.6"),"library");
            if (Files.isDirectory(local.resolve("STAAR"))) lib=local;
        }
        Path script=dir.resolve("run.R");
        try (var in=StaarOriginal.class.getResourceAsStream("/org/jlinalg/staar/run.R")) {
            if (in==null) throw new IOException("Missing packaged STAAR R entrypoint");
            Files.copy(in,script);
        }
        try {
            details.put("entrypoint_sha256",FollowupSupport.hash(script));
            var builder=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("runtime.log").toFile());
            if (lib!=null) builder.environment().put("R_LIBS_USER",lib.toString());
            int code=execute(builder,timeout);
            details.put("r_exit",code);
            Path warnings=dir.resolve("upstream-warnings.txt");
            if (Files.isRegularFile(warnings)) {
                var frequencies=new LinkedHashMap<String,Integer>();
                for (String warning:Files.readAllLines(warnings)) frequencies.merge(warning,1,Integer::sum);
                frequencies.forEach((warning,count)->notes.add(count==1?warning:warning+" ("+count+" occurrences; see upstream-warnings.txt)."));
            }
            if (code!=0) {
                Path error=dir.resolve("source-error.txt");
                String message=Files.isRegularFile(error)?Files.readString(error).strip():"Inspect runtime.log";
                if (code==3) throw new NoSuchFileException(message);
                throw new IOException("Original STAAR exited "+code+". "+message);
            }
            check(dir,opts,details);
        } finally {Files.deleteIfExists(script);}
    }

    private static int execute(ProcessBuilder builder,int timeout) throws Exception {
        Process p;
        try {p=builder.start();}
        catch (IOException missing) {throw new NoSuchFileException("Cannot launch --rscript ("+missing.getMessage()+")");}
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("STAAR exceeded --timeout-seconds="+timeout);
            return p.exitValue();
        } finally {
            if (p.isAlive()) {
                var children=OwnedProcesses.descendants(p).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
                for (var child:children) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    static void check(Path dir,Map<String,String> opts,Map<String,Object> details) throws IOException {
        for (String name:List.of("original/null.rds","original/sets.rds","runtime-versions.txt","model.txt","set-tests.tsv","components.tsv","eligible-variants.tsv"))
            if (!Files.isRegularFile(dir.resolve(name)) || Files.size(dir.resolve(name))==0)
                throw new IOException("Original STAAR did not produce "+name);
        var tested=new java.util.HashSet<String>();
        var sets=new java.util.HashSet<String>();
        try (var reader=Files.newBufferedReader(dir.resolve("set-tests.tsv"))) {
            if (!"gene\tmask\tpval\tEAC\tACAT_O\tnum_variant\tcMAC\tstatus\treason".equals(reader.readLine()))
                throw new IOException("Unexpected STAAR set table header");
            String line;
            while ((line=reader.readLine())!=null) {
                String[] r=line.split("\\t",-1);
                if (r.length!=9 || r[0].isBlank() || r[1].isBlank() || !sets.add(r[0]+"\t"+r[1]))
                    throw new IOException("Invalid or duplicate gene/mask in STAAR output");
                if (r[7].equals("tested")) {
                    probability(r[2]); probability(r[4]);
                    if (Integer.parseInt(r[5])<2) throw new IOException("Unexpected rare-variant count");
                    tested.add(r[0]+"\t"+r[1]);
                } else if (!Set.of("failed","skipped").contains(r[7]) || !r[2].equals("NA") || r[8].isBlank())
                    throw new IOException("Unrecognized or inconsistent STAAR result status");
            }
        }
        if (tested.isEmpty()) throw new IOException("No reportable STAAR-O probabilities");
        var blocks=new java.util.HashMap<String,java.util.Set<String>>();
        try (var reader=Files.newBufferedReader(dir.resolve("components.tsv"))) {
            if (!"gene\tmask\ttest\tbeta_weight\tannotation\trole\tsource_label\tpvalue".equals(reader.readLine()))
                throw new IOException("Unexpected original STAAR component header");
            String line;
            while ((line=reader.readLine())!=null) {
                String[] r=line.split("\\t",-1);
                if (r.length!=8 || !tested.contains(r[0]+"\t"+r[1]) || !Set.of("SKAT","Burden","ACAT-V").contains(r[2]) ||
                        !Set.of("1,1","1,25").contains(r[3]) || !Set.of("baseline","annotation","combined").contains(r[5]))
                    throw new IOException("Unexpected source component");
                probability(r[7]);
                String block=r[2]+"\t"+r[3]+"\t"+r[5]+"\t"+r[4];
                if (!blocks.computeIfAbsent(r[0]+"\t"+r[1],k->new java.util.HashSet<>()).add(block))
                    throw new IOException("Duplicate source component");
            }
        }
        for (String set:tested) for (String method:List.of("SKAT","Burden","ACAT-V")) for (String weight:List.of("1,1","1,25"))
            for (String role:List.of("baseline","combined"))
                if (!blocks.getOrDefault(set,Set.of()).contains(method+"\t"+weight+"\t"+role+"\t"))
                    throw new IOException("Missing "+method+" "+weight+" "+role+" result for "+set);
        details.put("requested_sets",sets.size());details.put("tested_sets",tested.size());
        details.put("profile",opts.getOrDefault("profile","standard"));
    }
    private static void probability(String s) throws IOException {
        double p=Double.parseDouble(s);
        if (!Double.isFinite(p) || p<0 || p>1) throw new IOException("Invalid original STAAR probability "+s);
    }
}
