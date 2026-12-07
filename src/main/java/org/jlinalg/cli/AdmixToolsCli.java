/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class AdmixToolsCli {
    private AdmixToolsCli() {}
    static final String HELP="""
        Run the original ADMIXTOOLS C programs for human population-history analysis
        admixtools qpdstat-original --geno FILE --snp FILE --ind FILE --populations QUARTETS --release VERSION --out NEW
        admixtools qp3pop-original --geno FILE --snp FILE --ind FILE --populations TRIPLES --release VERSION --out NEW
        admixtools qpadm-original|qpwave-original --geno FILE --snp FILE --ind FILE --left FILE --right FILE --release VERSION --out NEW
        admixtools qpgraph-original --geno FILE --snp FILE --ind FILE --graph FILE --release VERSION --out NEW
        Versions: 2017-06-12 (P071 program snapshot), 5.1, 7.0.1.
        Runtime: [--runtime-dir DIR | --executable FILE] [--binary-sha256 HEX] [--timeout-seconds N]
        General: [--blgsize MORGANS --chrom N --gfromp true|false --badsnps FILE]
        qpDstat: [--f4mode true|false --printsd true|false --printssize true|false --inbreed true|false --jackweight true|false]
        qp3Pop: [--inbreed true|false --outgroupmode true|false --jackweight true|false --seed N]
        qpAdm: [--allsnps true|false --details true|false --hires true|false --diagplus X --seed N]
        qpWave: [--allsnps true|false --maxrank N]
        qpGraph: [--outpop POP --lsqmode true|false --diag X --zthresh X --hires true|false --details true|false --seed N --allsnps true|false --inbreed true|false]
        Supply original locus map, individual population assignments, population lists and graph syntax.
        Outputs include report.txt (original stdout), parameters.par, results.tsv and any method-specific products.
        See docs/literature/admixtools/ADAPTER.md for program/version differences and runtime restoration.
        """;

    private static Path readable(Path p,String role) throws IOException {
        if(!Files.exists(p)) throw new NoSuchFileException("Missing "+role+" at "+p);
        if(!Files.isRegularFile(p)||!Files.isReadable(p)||Files.size(p)==0) throw new IOException("Expected nonempty readable "+role+" file at "+p);
        return p.toAbsolutePath().normalize();
    }
    static String stageInput(Path input,Path work,String key) throws IOException {
        String fn=input.getFileName().toString().toLowerCase(Locale.ROOT);
        String suffix=fn.endsWith(".bed")?".bed":fn.endsWith(".bim")?".bim":fn.endsWith(".fam")?".fam":
                fn.endsWith(".ped")?".ped":fn.endsWith(".map")?".map":"."+key;
        String name=key+suffix;
        if(key.equals("geno") && (fn.endsWith(".gz")||fn.endsWith(".bz2")||fn.endsWith(".xz")))
            throw new IOException("Decompress the genotype file first. These original programs expect directly readable genotype files");
        Path alias=work.resolve(name);
        try {Files.createLink(alias,input.toRealPath());}
        catch(IOException | UnsupportedOperationException unavailable) {Files.copy(input,alias);}
        return name;
    }

    static List<List<String>> groups(Path p,int columns) throws IOException {
        var groups=new ArrayList<List<String>>();
        try(var in=Files.newBufferedReader(p)) {
            int line=0;
            for(String raw;(raw=in.readLine())!=null;) {
                line++;
                String data=raw.split("#",2)[0].trim();
                if(data.isEmpty())continue;
                var ids=List.of(data.split("\\s+"));
                if(ids.size()!=columns) throw new IOException(p.getFileName()+" line "+line+" needs "+columns+" ordered population identifiers");
                groups.add(ids);
            }
        }
        if(groups.isEmpty()) throw new IOException("Empty population list "+p.getFileName());
        return groups;
    }

    private static int process(List<String> command,Path work,Path stdout,Path stderr,int timeout) throws Exception {
        var pb=new ProcessBuilder(command).directory(work.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
        pb.environment().put("LC_ALL","C");
        pb.environment().put("TMPDIR",work.toString());
        Process p;
        try {p=pb.start();} catch(IOException e) {throw new NoSuchFileException("Cannot launch the ADMIXTOOLS executable on this platform: "+e.getMessage());}
        try {
            p.getOutputStream().close();
            if(timeout>0 && !p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("ADMIXTOOLS exceeded the requested wall-clock limit");
            return p.waitFor();
        } finally {
            if(p.isAlive()) {OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
        }
    }

    private static void runProgram(AdmixToolsMethod method,Map<String,String> o,Path stage,Path work,
                                   Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=FollowupSupport.required(o,"release");
        int idx=method.release(version);
        var params=method.parameters(o,idx,warnings);
        int timeout=o.containsKey("timeout-seconds")?FollowupSupport.integer(o,"timeout-seconds",1,1,Integer.MAX_VALUE):0;
        if(o.containsKey("executable") && o.containsKey("runtime-dir")) throw new IOException("Choose --runtime-dir or --executable");
        String bin=method.program+(System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows")?".exe":"");
        Path prefix=Path.of(o.getOrDefault("runtime-dir",System.getenv().getOrDefault("ADMIXTOOLS_BIN",
                Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","admixtools",version,"bin").toString())));
        if(!Files.isRegularFile(prefix.resolve(bin)) && Files.isDirectory(prefix.resolve("bin"))) prefix=prefix.resolve("bin");
        Path exe=readable(Path.of(o.getOrDefault("executable",prefix.resolve(bin).toString())),method.program+" executable");
        if(!Files.isExecutable(exe)) throw new NoSuchFileException("Executable permission required for "+exe);
        String sha=FollowupSupport.hash(exe);
        if(o.containsKey("binary-sha256")) {
            String expected=o.get("binary-sha256");
            if(!expected.matches("(?i)[0-9a-f]{64}")) throw new IOException("--binary-sha256 must contain a full SHA-256 digest");
            if(!sha.equalsIgnoreCase(expected)) throw new NoSuchFileException("Installed binary differs from --binary-sha256. Restore the specified original build");
        }
        Path probe=work.resolve("version.txt"),probeErr=work.resolve("version.err");
        process(List.of(exe.toString(),"-v"),work,probe,probeErr,timeout>0?Math.min(30,timeout):30);
        String banner="## "+method.program+" version: "+method.versions.get(idx);
        if(Files.readAllLines(probe,StandardCharsets.ISO_8859_1).stream().noneMatch(s->s.strip().equals(banner)))
            throw new NoSuchFileException("The installed executable did not report "+banner+". Check its release, platform and shared libraries");
        boolean locked=sha.equals(method.hashes.get(idx));
        if(!locked) warnings.add("The component version matches the original release. This executable has a different binary digest from the qualified Linux build. Verify its build provenance.");
        var inputs=new LinkedHashMap<String,Path>();
        var hashes=new LinkedHashMap<String,String>();
        var files=new LinkedHashMap<String,String>();
        files.put("geno","genotypename");files.put("snp","snpname");files.put("ind","indivname");
        if(method.isRankTest()) {files.put("left","popleft");files.put("right","popright");}
        else if(method==AdmixToolsMethod.GRAPH) files.put("graph","graphname");
        else files.put("populations","popfilename");
        if(o.containsKey("badsnps")) files.put("badsnps","badsnpname");
        for(var f:files.entrySet()) {
            String key=f.getKey();
            Path path=readable(Path.of(FollowupSupport.required(o,key)),key);
            inputs.put(key,path);hashes.put(key,FollowupSupport.hash(path));
            params.put(f.getValue(),stageInput(path,work,key));
        }
        List<List<String>> order=List.of();
        if(method.isRankTest()) {
            order=groups(work.resolve(params.get("popleft")),1);
            var right=groups(work.resolve(params.get("popright")),1);
            var unique=new HashSet<>(order);
            if(order.size()<2 || right.size()<2 || unique.size()!=order.size() || new HashSet<>(right).size()!=right.size() ||
                    right.stream().anyMatch(unique::contains)) throw new IOException("Supply distinct, disjoint, ordered left and right population lists with at least two entries each");
        } else if(method==AdmixToolsMethod.GRAPH) {
            params.put("graphoutname","graph.txt");params.put("graphdotname","graph.dot");
        } else order=groups(work.resolve(params.get("popfilename")),method==AdmixToolsMethod.DSTAT?4:3);
        Path par=work.resolve("parameters.par");
        var text=new StringBuilder();
        params.forEach((k,v)->text.append(k).append(": ").append(v).append('\n'));
        Files.writeString(par,text);Files.copy(par,stage.resolve("parameters.par"));
        var facts=new LinkedHashMap<String,Object>();
        facts.put("release",version);facts.put("reference_source_commit",AdmixToolsMethod.COMMITS.get(idx));
        facts.put("program",method.program);facts.put("component_version",method.versions.get(idx));facts.put("executable_sha256",sha);
        facts.put("matches_qualified_linux_binary",locked);facts.put("input_sha256",hashes);facts.put("parameters",params);
        manifest.put("analysis",facts);
        Path stdout=stage.resolve("runtime.log"),stderr=stage.resolve("runtime.stderr");
        int exit=process(List.of(exe.toString(),"-p","parameters.par"),work,stdout,stderr,timeout);
        if(exit!=0) throw new IOException("Original "+method.program+" exited "+exit+". Check runtime.log and runtime.stderr for the upstream diagnostic");
        Map<List<String>,Long> auditedCounts=Map.of();
        if(method==AdmixToolsMethod.DSTAT && "NO".equals(params.get("printssize"))) {
            var zeros=AdmixToolsSnpAudit.ambiguous(stdout,"YES".equals(params.get("printsd")));
            if(!zeros.isEmpty()) {
                Files.write(work.resolve("zero-quartets.txt"),zeros.keySet().stream().map(q->String.join(" ",q)).toList());
                var auditParams=new LinkedHashMap<>(params);
                auditParams.put("popfilename","zero-quartets.txt");auditParams.put("printssize","YES");
                var auditFile=work.resolve("count-audit.par");
                Files.write(auditFile,auditParams.entrySet().stream().map(e->e.getKey()+": "+e.getValue()).toList());
                Path result=stage.resolve("count-audit.log");
                int auditExit=process(List.of(exe.toString(),"-p",auditFile.getFileName().toString()),work,result,stage.resolve("count-audit.stderr"),timeout);
                if(auditExit!=0) throw new IOException("Original qpDstat SNP-count verification exited "+auditExit+". Inspect count-audit.log and count-audit.stderr");
                auditedCounts=AdmixToolsSnpAudit.readCounts(result,zeros);
                facts.put("count_audited_quartets",auditedCounts.size());
            }
        }
        facts.putAll(AdmixToolsReport.verify(method,stdout,work,params,order,warnings,auditedCounts));
        for(var in:inputs.entrySet()) if(!FollowupSupport.hash(in.getValue()).equals(hashes.get(in.getKey()))) throw new IOException("Input changed during analysis: "+in.getKey());
        if(!FollowupSupport.hash(exe).equals(sha)) throw new IOException("Executable changed during analysis");
        for(String file:List.of("results.tsv","coefficients.tsv","graph.txt","graph.dot"))
            if(Files.isRegularFile(work.resolve(file),LinkOption.NOFOLLOW_LINKS))Files.move(work.resolve(file),stage.resolve(file));
        Files.move(stdout,stage.resolve("report.txt"));
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || args.length==1 && Set.of("-h","--help","help").contains(args[0])) {out.print(HELP);return 0;}
        try {
            var method=AdmixToolsMethod.of(args[0]);
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),method.options());
            int[] code={0};
            FollowupSupport.externalTransaction(options,"admixtools-"+args[0],(stage,manifest)->{
                var warnings=new ArrayList<String>();Path work=Files.createTempDirectory(stage,"admixtools-").toAbsolutePath();
                try {runProgram(method,options,stage,work,manifest,warnings);}
                catch(NoSuchFileException missing){code[0]=3;warnings.add("SKIP3. "+missing.getMessage()+". See docs/literature/admixtools/ADAPTER.md for runtime and input restoration.");}
                catch(Exception e){code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Correct the input or settings and retry in a new output directory.");}
                finally {FollowupSupport.removeTree(work);}
                if(code[0]!=0) for(String name:List.of("report.txt","results.tsv","coefficients.tsv","graph.txt","graph.dot")) Files.deleteIfExists(stage.resolve(name));
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# ADMIXTOOLS "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(options.get("out"));
            if(Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if(code[0]==0)out.println("Wrote original ADMIXTOOLS results to "+dest);
            return code[0];
        } catch(Exception e){err.println("FAIL2. "+e.getMessage()+". See admixtools --help.");return 2;}
    }
}
