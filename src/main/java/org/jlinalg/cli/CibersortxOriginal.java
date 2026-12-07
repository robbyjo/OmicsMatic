/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

/** Opt-in interface to an already licensed, local Stanford Fractions image. */
final class CibersortxOriginal {
    private CibersortxOriginal() {}
    static final String IMAGE = "cibersortx/fractions@sha256:9dc06b0a3f58d12a81cc962c9d2147b2b5edb6743f44dc2ac6d3f59fe7418edc";
    static final String CONFIG = "sha256:82a17fe6bf93b6a2ae98faefedf04cde66ebc4cdc2e6539a26ac77df353c768a";
    static final String HELP = """
        Fractions and signature creation in a separately licensed Stanford CIBERSORTx installation
        fractions-original --signature TSV --mixture TSV [--mode none|B] [--source-geps TSV]
            [--permutations N] [--quantile-normalization true|false] --out NEW
        signature-original --reference GENES_BY_CELLS_WITH_PHENOTYPE_HEADERS.tsv
            [--min-genes 300 --max-genes 500 --q-value 0.01 --max-condition 999
             --replicates 5 --sampling 0.5 --fraction 0.75 --filter true|false] --out NEW
        Both take [--engine docker|apptainer|singularity --runtime EXEC --timeout-seconds N].
        Each user must supply their own Stanford CIBERSORTx license and licensed local Fractions image.
        Set your personal CIBERSORTX_EMAIL and CIBERSORTX_TOKEN privately in the environment.
        Docker requires the installed official Fractions image digest. Apptainer or Singularity
        requires --sif FILE --sif-sha256 TRUSTED_DIGEST for your licensed local conversion.
        """;
    static Set<String> inputs(String op) {
        return op.equals("signature-original") ? Set.of("reference","sif") : Set.of("signature","mixture","source-geps","sif");
    }
    static Set<String> options(String op) {
        var keys = new HashSet<>(inputs(op));
        keys.addAll(Set.of("engine","runtime","sif-sha256","timeout-seconds"));
        keys.addAll(op.equals("signature-original") ? Set.of("min-genes","max-genes","q-value","max-condition","replicates","sampling","fraction","filter")
            : Set.of("mode","permutations","quantile-normalization"));
        return keys;
    }

    private static double proportion(Map<String,String> o,String key,double fallback) {
        double value=FollowupSupport.number(o,key,fallback);
        if (value<=0 || value>1) throw new IllegalArgumentException("--"+key+" must be in (0,1]");
        return value;
    }
    static List<String> arguments(boolean signature,Map<String,String> o) {
        if (signature) {
            FollowupSupport.required(o,"reference");
            int min=FollowupSupport.integer(o,"min-genes",300,1,Integer.MAX_VALUE);
            return List.of("--single_cell","TRUE","--refsample","reference.txt","--G.min",""+min,
                "--G.max",""+FollowupSupport.integer(o,"max-genes",500,min,Integer.MAX_VALUE),
                "--q.value",""+proportion(o,"q-value",0.01),"--k.max",""+FollowupSupport.integer(o,"max-condition",999,1,Integer.MAX_VALUE),
                "--replicates",""+FollowupSupport.integer(o,"replicates",5,1,Integer.MAX_VALUE),
                "--sampling",""+proportion(o,"sampling",0.5),"--fraction",""+proportion(o,"fraction",0.75),
                "--filter",FollowupSupport.bool(o,"filter",false)?"TRUE":"FALSE");
        }
        FollowupSupport.required(o,"signature");
        FollowupSupport.required(o,"mixture");
        String mode=o.getOrDefault("mode","none");
        if (!Set.of("none","B").contains(mode)) throw new IllegalArgumentException("--mode must be none or B");
        boolean batch=mode.equals("B");
        if (!batch && o.containsKey("source-geps")) throw new IllegalArgumentException("--source-geps requires --mode B");
        var args = new ArrayList<>(List.of("--sigmatrix","/src/data/signature.txt","--mixture","/src/data/mixture.txt",
            "--perm",""+FollowupSupport.integer(o,"permutations",0,0,Integer.MAX_VALUE),
            "--QN",FollowupSupport.bool(o,"quantile-normalization",false)?"TRUE":"FALSE","--absolute","FALSE","--label","OmicsMatic"));
        if (batch) args.addAll(List.of("--rmbatchBmode","TRUE","--sourceGEPs",o.containsKey("source-geps")?"/src/data/sourceGEPs.txt":"/src/data/signature.txt"));
        return args;
    }

    private static final String RELAY = """
        IFS= read -r account
        IFS= read -r token
        exec /src/CIBERSORTxFractions --username "$account" --token "$token" "$@"
        """;
    static ProcessBuilder builder(List<String> cmd) {
        var pb = new ProcessBuilder(cmd);
        pb.environment().keySet().removeIf(k -> k.toUpperCase(Locale.ROOT).contains("CIBERSORTX"));
        pb.redirectError(ProcessBuilder.Redirect.DISCARD);
        return pb;
    }
    private static String secret(String key) throws IOException {
        String value = System.getenv(key);
        if (value==null || value.isBlank()) throw new NoSuchFileException("Stanford runtime credentials unavailable. Each user must supply their own CIBERSORTx license. Configure your personal CIBERSORTX_EMAIL and CIBERSORTX_TOKEN through your private credential manager");
        if (value.indexOf('\r')>=0 || value.indexOf('\n')>=0) throw new IOException("The licensed credential fields must be single-line values");
        return value;
    }
    private static Process start(ProcessBuilder builder) throws IOException {
        try { return builder.start(); }
        catch (IOException failure) { throw new NoSuchFileException("Selected container runtime unavailable. Supply its installed executable with --runtime"); }
    }
    private static void stop(Process p) throws InterruptedException {
        var children=OwnedProcesses.descendants(p).toList();
        children.forEach(ProcessHandle::destroyForcibly);
        p.destroyForcibly();
        p.waitFor(5,TimeUnit.SECONDS);
    }
    private static void checkImage(String engine) throws IOException,InterruptedException {
        Process p=start(builder(List.of(engine,"image","inspect","--format","{{.Id}}",IMAGE)));
        try {
            if (!p.waitFor(20,TimeUnit.SECONDS) || p.exitValue()!=0) throw new NoSuchFileException("Licensed Stanford Fractions image is unavailable to the selected Docker daemon. Provision the authorized "+IMAGE+" locally");
            String id=new String(p.getInputStream().readNBytes(128),StandardCharsets.UTF_8).strip();
            if (!id.equals(CONFIG)) throw new IOException("Installed Fractions image config digest differs from the published manifest");
        } finally { if(p.isAlive()) stop(p); }
    }
    private static void bind(List<String> cmd,Path host,String target,boolean docker) throws IOException {
        String path=host.toAbsolutePath().toString();
        if (path.contains(",")) throw new IOException("Choose a temporary directory without commas for container mounts");
        if (!docker && path.contains(":")) throw new IOException("Apptainer/Singularity requires a POSIX host mount path without colons. Use the installed Linux runtime or select Docker for Windows drive-letter paths");
        cmd.add(docker?"--mount":"--bind");
        cmd.add(docker?"type=bind,src="+path+",dst="+target:path+":"+target);
    }
    static List<String> command(boolean docker,String executable,String name,Path data,Path output,String image,List<String> args) throws IOException {
        var cmd = new ArrayList<String>();
        cmd.add(executable);
        if (docker) {
            cmd.addAll(List.of("run","--rm","--name",name,"--pull=never","--log-driver=none","-i","--entrypoint","/bin/sh"));
        } else cmd.addAll(List.of("exec","--cleanenv","--contain"));
        bind(cmd,data,"/src/data",docker);
        bind(cmd,output,"/src/outdir",docker);
        cmd.add(image);
        if (!docker) cmd.add("/bin/sh");
        cmd.addAll(List.of("-ceu",RELAY,"omicsmatic"));
        cmd.addAll(args);
        return cmd;
    }
    private static void copyInput(Path src,Path dest) throws IOException {
        try (InputStream raw=Files.newInputStream(src);
             InputStream in=src.toString().endsWith(".gz")?new GZIPInputStream(raw):raw) {
            Files.copy(in,dest);
        }
    }
    private static void execute(List<String> cmd,String email,String token,int timeout,boolean docker,String name) throws IOException,InterruptedException {
        Process p=start(builder(cmd).redirectOutput(ProcessBuilder.Redirect.DISCARD));
        try {
            try (var stdin=p.outputWriter(StandardCharsets.UTF_8)) {
                stdin.write(email); stdin.write('\n'); stdin.write(token); stdin.write('\n');
            }
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Licensed runtime exceeded --timeout-seconds="+timeout);
            if (p.exitValue()!=0) throw new IOException("Licensed runtime exited "+p.exitValue()+". Check Stanford license/token validity, image access and matrix format; raw vendor console output is suppressed to protect credentials");
        } finally {
            if (p.isAlive()) {
                stop(p);
                if (docker) {
                    Process cleanup=start(builder(List.of(cmd.get(0),"rm","-f",name)).redirectOutput(ProcessBuilder.Redirect.DISCARD));
                    if (!cleanup.waitFor(15,TimeUnit.SECONDS)) stop(cleanup);
                }
            }
        }
    }

    private static List<String> header(Path file) throws IOException {
        try (var input=Files.newBufferedReader(file)) {
            String h=input.readLine();
            if (h==null) throw new IOException("Expected a tab-delimited matrix header");
            return List.of(h.split("\\t",-1));
        }
    }
    private static List<String> validateResult(Path path,Path input,boolean signature) throws IOException {
        if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Missing original "+path.getFileName()+". Confirm the selected mode, reference and Stanford runtime diagnostics");
        List<String> source=header(input), h=header(path);
        if (h.size()<2) throw new IOException("Licensed result is missing matrix columns");
        Set<String> diagnostics=Set.of("P-value","Correlation","RMSE");
        if (!signature && !h.get(0).equals("Mixture")) throw new IOException("Expected the original sample-indexed Mixture fractions table");
        var classIndices=new ArrayList<Integer>();
        for (int i=1;i<h.size();i++) if(signature || !diagnostics.contains(h.get(i))) classIndices.add(i);
        if (classIndices.isEmpty() || new HashSet<>(h).size()!=h.size()) throw new IOException("Invalid original result matrix header");
        var expected=new HashSet<>(source.subList(1,source.size()));
        if (signature && !new HashSet<>(h.subList(1,h.size())).equals(expected)) throw new IOException("Signature matrix phenotypes differ from the supplied reference");
        var ids=new HashSet<String>();
        int rows=0;
        try (var in=Files.newBufferedReader(path)) {
            in.readLine();
            for(String line;(line=in.readLine())!=null;) {
                String[] f=line.split("\\t",-1);
                if(f.length!=h.size() || f[0].isBlank() || !ids.add(f[0])) throw new IOException("Invalid original result row or duplicate identifier");
                for(int i:classIndices) {
                    double v=Double.parseDouble(f[i]);
                    if(!Double.isFinite(v) || v<0 || !signature && v>1.0000001) throw new IOException("Invalid original relative fraction or signature expression value");
                }
                rows++;
            }
        }
        if(rows==0 || !signature && !ids.equals(expected)) throw new IOException("Original result omits or adds mixture samples");
        return List.of(""+rows,""+classIndices.size());
    }

    static Map<String,Object> run(String op,Map<String,String> o,Path products) throws Exception {
        boolean signature=op.equals("signature-original");
        List<String> args=arguments(signature,o);
        String kind=o.getOrDefault("engine","docker");
        if (!Set.of("docker","apptainer","singularity").contains(kind)) throw new IllegalArgumentException("Unsupported --engine");
        boolean docker=kind.equals("docker");
        String executable=FollowupSupport.executable(o.getOrDefault("runtime",kind));
        int seconds=FollowupSupport.integer(o,"timeout-seconds",21600,1,Integer.MAX_VALUE);
        String image=IMAGE, identity=CONFIG;
        if (docker && (o.containsKey("sif") || o.containsKey("sif-sha256"))) throw new IllegalArgumentException("Select a SIF engine to use --sif and --sif-sha256");
        if (!docker) {
            image=Path.of(FollowupSupport.required(o,"sif")).toAbsolutePath().toString();
            identity=FollowupSupport.hash(Path.of(image));
            if (!identity.equalsIgnoreCase(FollowupSupport.required(o,"sif-sha256"))) throw new IOException("Licensed SIF differs from its supplied trusted SHA-256");
        }
        String email=secret("CIBERSORTX_EMAIL"),token=secret("CIBERSORTX_TOKEN");
        if (docker) checkImage(executable);
        Path scratch=Files.createTempDirectory("omicsmatic-cibersortx-");
        try {
            Path data=Files.createDirectory(scratch.resolve("data")), output=Files.createDirectory(scratch.resolve("output"));
            if (signature) copyInput(Path.of(o.get("reference")),data.resolve("reference.txt"));
            else {
                copyInput(Path.of(o.get("mixture")),data.resolve("mixture.txt"));
                copyInput(Path.of(o.get("signature")),data.resolve("signature.txt"));
                if(o.containsKey("source-geps")) copyInput(Path.of(o.get("source-geps")),data.resolve("sourceGEPs.txt"));
            }
            String name="omicsmatic-csx-"+UUID.randomUUID();
            execute(command(docker,executable,name,data,output,image,args),email,token,seconds,docker,name);
            boolean batch=o.getOrDefault("mode","none").equals("B");
            String basename=signature?"CIBERSORTx_reference_inferred_phenoclasses.CIBERSORTx_reference_inferred_refsample.bm.K"+o.getOrDefault("max-condition","999")+".txt"
                :"CIBERSORTx_OmicsMatic_"+(batch?"Adjusted":"Results")+".txt";
            Path result=output.resolve(basename);
            List<String> dims=validateResult(result,data.resolve(signature?"reference.txt":"mixture.txt"),signature);
            Files.copy(result,products.resolve(signature?"signature.tsv":"fractions.tsv"));
            return Map.of("operation",op,"runtime",kind,"image_identity",identity,"upstream_output",basename,
                "rows",Integer.parseInt(dims.get(0)),"cell_types",Integer.parseInt(dims.get(1)),
                "upstream_arguments_excluding_authentication",args,"warnings",List.of());
        } finally { FollowupSupport.removeTree(scratch); }
    }
}
