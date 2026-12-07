/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

final class Beast2Cli {
    private Beast2Cli() {}
    static final String HELP = """
        Run an existing core BEAST 2 phylogenetic MCMC analysis on a local study XML
        beast2 run-original --xml STUDY.xml[.gz] --release 2.6.0|2.6.7
          [--seed 1 --threads 1 --beast-jar FILE --java FILE --timeout-seconds N] --out NEW
        Only trusted self-contained XML is supported. The XML sets the chain length, models,
        burn-in and sampling intervals. At least one file logger (trace or trees) is required.
        The original Java-only likelihood runs in a private working directory. Original filenames
        are preserved under logs/. run.state is the final original checkpoint.
        Supply the official BEAST release JAR with --beast-jar or BEAST2_JAR.
        See docs/literature/beast2/ADAPTER.md for restoration and output checks.
        """;
    private static final Map<String,String> DIGESTS=Map.of(
        "2.6.0","a72e4a78ace3286aba552ca519fa182d14f631b9243b8d63f5ae8363957f492c",
        "2.6.7","bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac");
    private static final Set<String> OPTIONS=Set.of("xml","release","seed","threads","beast-jar","java","timeout-seconds","out");

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(args.length==0 || args.length==1 && Set.of("help","-h","--help").contains(args[0])) { stdout.print(HELP); return 0; }
        try {
            if(!args[0].equals("run-original")) throw new IllegalArgumentException("Unknown beast2 command "+args[0]);
            Map<String,String> opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"beast2-run-original",(stage,manifest)->{
                var warnings=new ArrayList<String>();
                Path scratch=Files.createTempDirectory(stage,"mcmc-").toAbsolutePath();
                try {
                    Map<String,Object> analysis=execute(opts,stage,scratch,warnings);
                    manifest.put("analysis",analysis);
                    Files.move(scratch.resolve("logs"),stage.resolve("logs"));
                    Files.move(scratch.resolve("run.state"),stage.resolve("run.state"));
                } catch(NoSuchFileException missing) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+missing.getMessage()+". Restore the indicated file or consult ADAPTER.md and retry in a new directory.");
                } catch(Exception error) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+error.getMessage()+". Check the MCMC XML and runtime.log when available; retry in a new directory.");
                } finally {
                    FollowupSupport.removeTree(scratch);
                    if(exit[0]!=0) {
                        FollowupSupport.removeTree(stage.resolve("logs"));
                        Files.deleteIfExists(stage.resolve("run.state"));
                    }
                }
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# BEAST 2 "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path destination=Path.of(opts.get("out"));
            if(Files.isRegularFile(destination.resolve("WARNINGS.md"))) stderr.print(Files.readString(destination.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote BEAST 2 MCMC results to "+destination);
            return exit[0];
        } catch(Exception error) {
            stderr.println("FAIL2. "+error.getMessage()+". See beast2 --help.");
            return 2;
        }
    }

    private static Path regular(String value,String role) throws IOException {
        Path p=Path.of(value).toAbsolutePath().normalize();
        if(!Files.exists(p)) throw new NoSuchFileException(role+" "+p);
        if(!Files.isRegularFile(p)) throw new IOException(role+" must be a regular file: "+p);
        return p;
    }
    private static Path javaRuntime(Map<String,String> opts) throws IOException {
        String exe=System.getProperty("os.name").startsWith("Windows")?"java.exe":"java";
        Path java=regular(opts.getOrDefault("java",Path.of(System.getProperty("java.home"),"bin",exe).toString()),"Java runtime");
        if(!Files.isExecutable(java)) throw new NoSuchFileException("Selected Java runtime is not executable: "+java);
        return java;
    }
    private static Path copyXml(Path source,Path dir) throws IOException {
        String name=source.getFileName().toString();
        boolean gz=name.toLowerCase(Locale.ROOT).endsWith(".gz");
        if(gz) name=name.substring(0,name.length()-3);
        if(!name.toLowerCase(Locale.ROOT).endsWith(".xml")) throw new IOException("Supply an XML model with a .xml or .xml.gz extension");
        Path local=dir.resolve(name);
        try(var raw=Files.newInputStream(source);var stream=gz?new GZIPInputStream(raw):raw) { Files.copy(stream,local); }
        return local;
    }
    private static Map<String,Object> execute(Map<String,String> o,Path stage,Path scratch,List<String> warnings) throws Exception {
        String release=FollowupSupport.required(o,"release");
        if(!DIGESTS.containsKey(release)) throw new IOException("Supported BEAST 2 releases are 2.6.0 and 2.6.7");
        long seed=Long.parseLong(o.getOrDefault("seed","1"));
        if(seed<=0) throw new IOException("--seed must be a positive integer");
        int threads=FollowupSupport.integer(o,"threads",1,-1,Integer.MAX_VALUE);
        if(threads==0) throw new IOException("--threads must be positive or -1 for available cores");
        int timeout=o.containsKey("timeout-seconds")?FollowupSupport.integer(o,"timeout-seconds",1,1,Integer.MAX_VALUE):0;
        Path source=regular(FollowupSupport.required(o,"xml"),"Study XML");
        String inputHash=FollowupSupport.hash(source);
        Path xml=copyXml(source,Files.createDirectory(scratch.resolve("input")));
        var model=Beast2Model.inspect(xml,seed,release);
        Path defaultJar=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","treeannotator",release,"beast.jar");
        String configured=System.getenv("BEAST2_JAR");
        Path jar=regular(o.getOrDefault("beast-jar",configured==null?defaultJar.toString():configured),"Official BEAST "+release+" application JAR");
        String jarHash=FollowupSupport.hash(jar);
        if(!DIGESTS.get(release).equals(jarHash)) throw new NoSuchFileException("Supply the official "+release+" beast.jar with SHA-256 "+DIGESTS.get(release));
        Path java=javaRuntime(o);
        Path logs=Files.createDirectory(scratch.resolve("logs")), home=Files.createDirectory(scratch.resolve("home"));
        for(var logger:model.logs()) Files.createDirectories(logs.resolve(logger.path()).getParent());
        Path state=scratch.resolve("run.state"), log=stage.resolve("runtime.log");
        List<String> command=List.of(java.toString(),"-Djava.awt.headless=true","-Duser.language=en","-Duser.home="+home,
            "-Dbeast.user.package.dir="+home,"-Dbeast.system.package.dir="+home,"-Dbeast.install.dir="+home,
            "-cp",jar.toString(),"beast.app.beastapp.BeastMain","-java","-seed",Long.toString(seed),"-threads",Integer.toString(threads),
            "-prefix",logs+File.separator,"-statefile",state.toString(),xml.toString());
        var builder=new ProcessBuilder(command).directory(logs.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for(String key:List.of("BEAST_PACKAGE_PATH","BEAST_ADDON_PATH","JAVA_TOOL_OPTIONS","JDK_JAVA_OPTIONS","_JAVA_OPTIONS"))
            builder.environment().remove(key);
        Process process=builder.start();
        try {
            process.getOutputStream().close();
            if(timeout>0 && !process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("BEAST exceeded --timeout-seconds="+timeout);
            process.waitFor();
        } finally {
            if(process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
        boolean complete=false,missingClass=false;
        try(var reader=Files.newBufferedReader(log)) {
            for(String line;(line=reader.readLine())!=null;) {
                if(line.contains("Total calculation time:")) complete=true;
                if(line.contains("This XML requires the following package that is not installed")
                        || line.contains("Class ") && line.contains(" could not be found")
                        || line.contains("ClassNotFoundException") || line.contains("NoClassDefFoundError")) missingClass=true;
            }
        }
        if(!complete || process.exitValue()!=0) {
            if(missingClass) throw new NoSuchFileException("A class required by the XML is unavailable in BEAST core "+release+". Verify the model class spelling and package requirements in runtime.log");
            throw new IOException("BEAST did not complete the requested XML (process exit "+process.exitValue()+"); see runtime.log");
        }
        Beast2Outputs.checkpoint(state,model.chainLength());
        var reports=new ArrayList<Map<String,Object>>();
        var expected=new HashSet<Path>();
        for(var logger:model.logs()) {
            Path file=logs.resolve(logger.path());
            expected.add(file);
            Map<String,Object> report=Beast2Outputs.inspect(file,logger,model.chainLength());
            reports.add(report);
            if(report.get("nonfinite_auxiliary_values") instanceof Long n && n>0) warnings.add(logger.path()+" contains "+n+" nonfinite auxiliary trace values.");
        }
        try(var files=Files.walk(logs)) {
            for(Path p:files.toList()) if(Files.isSymbolicLink(p) || !Files.isDirectory(p) && !expected.contains(p))
                throw new IOException("Unexpected output from XML model: "+logs.relativize(p));
        }
        if(!inputHash.equals(FollowupSupport.hash(source)) || !jarHash.equals(FollowupSupport.hash(jar))) throw new IOException("Study XML or official BEAST JAR changed during analysis");
        var info=new LinkedHashMap<String,Object>();
        info.put("release",release); info.put("beast_jar_sha256",jarHash); info.put("source_xml_sha256",inputHash);
        info.put("model_xml_sha256",FollowupSupport.hash(xml)); info.put("main_class","beast.app.beastapp.BeastMain");
        info.put("java_only",true); info.put("seed",seed); info.put("threads",threads); info.put("chain_length",model.chainLength());
        info.put("validated_final_state",model.chainLength()); info.put("logs",reports);
        return info;
    }
}
