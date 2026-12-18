/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.hash;

/** P017 uses ETE for alignment. Its dummy tree must never be exported as a result. */
final class EteBuild {
    private EteBuild() {}
    private static final String WORKFLOW="clustalo_default-none-none-none";
    private static final Map<String,String> TOOLS=Map.of(
            "clustalo","775abc00b23adce77f01ef0999718afda6f6430238d0c5f5a45fc118537f4923",
            "statal","c542712a7dc9d902e8c8962094bf400fae91cd44ca83e7368dc078ce00163d2a",
            "libargtable2.so.0","4126b0456269b91fbc2f4a5d1f75660775770d1330faf41fcee14f22677d927d");

    static Map<String,Long> run(Map<String,String> options,Map<String,Path> inputs,Path stage,
            List<String> warnings,Map<String,Object> manifest) throws IOException,InterruptedException {
        String mode=options.get("tree");
        int timeout=Integer.parseInt(options.getOrDefault("timeout-seconds","3600"));
        if (timeout<1 || timeout>86400) throw new IllegalArgumentException("Use 1 to 86400 seconds per tool");
        var protein=EteAlignment.read(inputs.get("protein"),false,false);
        if (protein.size()<2) throw new IOException("Supply at least two protein sequences");
        var dna=inputs.containsKey("cds") ? EteAlignment.read(inputs.get("cds"),true,false) : null;
        if (dna!=null && !dna.keySet().equals(protein.keySet()))
            throw new IOException("CDS IDs must match protein IDs exactly");
        Path runtime=Path.of(options.get("runtime")).toAbsolutePath().normalize();
        var ete=runtime.resolve("env/bin/ete3");
        if (!Files.isRegularFile(ete) || !Files.isExecutable(ete))
            throw new NoSuchFileException("Missing ETE 3.1.2 executable under --runtime");
        // ETE internally uses unquoted shell commands. Never pass user input paths to ETE.
        if (!runtime.toString().matches("/[a-zA-Z0-9_./-]+"))
            throw new IOException("Use a Linux --runtime path without spaces or shell metacharacters");
        Path bin=runtime.resolve("bin");
        for (var tool:TOOLS.entrySet()) {
            Path file=bin.resolve(tool.getKey());
            if (!Files.isRegularFile(file) || !Files.isReadable(file)
                    || (!tool.getKey().startsWith("lib") && !Files.isExecutable(file)))
                throw new NoSuchFileException("Supply "+file.getFileName()+" from ete3/install.py");
            if (!hash(file).equals(tool.getValue()))
                throw new IOException("Wrong "+file.getFileName()+" checksum. Reinstall using ete3/install.py");
        }
        warnings.add("WARNING. ETE's dummy Newick is discarded. P017 describes different FastTree inputs "
                +"in the paper (codons) and repository (proteins). Selected tree mode: "+mode+".");
        manifest.put("ete_tool_sha256",TOOLS);
        manifest.put("ete_launcher_sha256",hash(ete));
        manifest.put("workflow",WORKFLOW);
        manifest.put("python_hash_seed",0);
        Path work=Files.createTempDirectory(Path.of("/tmp"),"omics-ete3-");
        try {
            Path log=work.resolve("version.log");
            execute(List.of(ete.toString(),"version"),work,bin,log,Math.min(60,timeout),true);
            if (!Files.readString(log).strip().startsWith("3.1.2 "))
                throw new IOException("Expected ETE 3.1.2");
            manifest.put("ete_version","3.1.2");
            EteAlignment.write(work.resolve("protein.fa"),protein);
            var cmd=new ArrayList<>(List.of(ete.toString(),"build","-a","protein.fa"));
            if (dna!=null) {
                EteAlignment.write(work.resolve("dna.fa"),dna);
                cmd.addAll(List.of("-n","dna.fa"));
            }
            cmd.addAll(List.of("-o","build","--tools-dir",bin.toString(),"--nt-switch-threshold","0.0",
                    "--noimg","--clearall","--nochecks","-w",WORKFLOW,"--no-seq-rename",
                    "--cpu","1","--launch-time","1","-t","1"));
            manifest.put("ete_command",cmd);
            execute(cmd,work,bin,stage.resolve("ete.log"),timeout,false);
            var totals=check(protein,dna,work.resolve("build").resolve(WORKFLOW),stage,warnings);
            if (!mode.equals("none")) {
                Path input=stage.resolve(mode+".fa");
                infer(options,mode,input,stage,warnings,manifest,timeout);
                totals.put("tree_tips",(long)protein.size());
            }
            return totals;
        } finally {
            FollowupSupport.removeTree(work);
        }
    }

    private static Map<String,Long> check(Map<String,String> original,Map<String,String> dna,
            Path folder,Path stage,List<String> warnings) throws IOException {
        Path aa=folder.resolve("protein.fa.final_tree.fa");
        Path used=folder.resolve("protein.fa.final_tree.used_alg.fa");
        if (!Files.isRegularFile(aa) || !Files.isRegularFile(used))
            throw new IOException("ETE returned no complete alignments. Check the toolchain and input family");
        var aligned=EteAlignment.read(aa,false,true);
        if (!original.keySet().equals(aligned.keySet())) throw new IOException("ETE changed protein IDs");
        for (var entry:aligned.entrySet())
            if (!original.get(entry.getKey()).equals(entry.getValue().replace("-","")))
                throw new IOException("ETE changed residues in "+entry.getKey());
        EteAlignment.write(stage.resolve("protein.fa"),aligned);
        var metrics=new LinkedHashMap<String,Long>();
        if (dna==null) {
            if (!EteAlignment.read(used,false,true).equals(aligned))
                throw new IOException("ETE aligned proteins disagree with its final alignment");
            warnings.add("No CDS supplied. No codon alignment or downstream selection analysis.");
            metrics.put("sequences",(long)aligned.size());
            metrics.put("aa_columns",(long)aligned.values().iterator().next().length());
            metrics.put("output_rows",(long)aligned.size());
        } else {
            Path codons=stage.resolve("codon.fa");
            metrics.putAll(EteAlignment.project(aligned,dna,codons,warnings));
            if (!EteAlignment.read(used,true,true).equals(EteAlignment.read(codons,true,true)))
                throw new IOException("ETE and Java disagree on the aligned codons");
            metrics.put("verified_codon_rows",(long)aligned.size());
        }
        return metrics;
    }

    private static void execute(List<String> command,Path cwd,Path bin,Path log,int seconds,boolean checking)
            throws IOException,InterruptedException {
        ProcessBuilder pb=new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true)
                .redirectOutput(log.toFile());
        var env=pb.environment();
        env.remove("PYTHONPATH");
        env.remove("PYTHONHOME");
        env.put("LD_LIBRARY_PATH",bin.toString());
        env.put("PYTHONHASHSEED","0");
        env.put("PYTHONNOUSERSITE","1");
        env.put("PYTHONDONTWRITEBYTECODE","1");
        for (String key:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"))
            env.put(key,"1");
        Process p;
        try {
            p=pb.start();
        } catch (IOException e) {
            throw new NoSuchFileException("Cannot launch ETE. Check the runtime location and its interpreter");
        }
        try {
            if (!p.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("ETE exceeded "+seconds+" seconds");
            if (p.exitValue()!=0) {
                String last="";
                try (var lines=Files.lines(log)) {
                    last=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("");
                }
                last=last.substring(0,Math.min(last.length(),300));
                if (checking) throw new NoSuchFileException("ETE failed its startup check. "+last);
                throw new IOException("ETE exited with code "+p.exitValue()+". "+last);
            }
        } finally {
            if (p.isAlive()) {
                var children=p.descendants().toList();
                p.destroyForcibly();
                for (ProcessHandle child:children) if (child.isAlive()) child.destroyForcibly();
                p.waitFor(10,TimeUnit.SECONDS);
            }
        }
    }

    private static void infer(Map<String,String> options,String mode,Path input,Path stage,
            List<String> warnings,Map<String,Object> manifest,int timeout) throws IOException {
        Path dest=stage.resolve("fasttree");
        var stderr=new ByteArrayOutputStream();
        int rc;
        try (var out=new PrintStream(OutputStream.nullOutputStream());
             var err=new PrintStream(stderr,true,StandardCharsets.UTF_8)) {
            rc=FastTreeCli.run(new String[]{"infer","--alignment",input.toString(),"--type",
                    mode.equals("protein")?"protein":"nucleotide","--executable",options.get("fasttree"),
                    "--version","2.1.11","--timeout-seconds",Integer.toString(timeout),
                    "--out",dest.toString()},out,err);
        }
        String notice=stderr.toString(StandardCharsets.UTF_8).strip();
        if (rc==3) throw new NoSuchFileException("Install FastTree 2.1.11 or choose --tree none. "+notice);
        if (rc!=0) throw new IOException("FastTree inference failed. "+notice);
        if (!notice.isEmpty()) warnings.add(notice);
        Path tree=dest.resolve("results/tree.nwk");
        FastTreeData.tree(tree,FastTreeData.alignment(input,mode.equals("codon")));
        manifest.put("fasttree_input",input.getFileName().toString());
        manifest.put("fasttree_input_sha256",hash(input));
    }
}
