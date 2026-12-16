/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPOutputStream;

final class TreeMixCli {
    static final String HELP = """
            treemix fit-original --counts FILE[.gz] --out NEW [--executable TREEMIX_1.13]
              [--migrations 0] [--block-size 1] [--root POP[,POP...]] [--seed N]
              [--bootstrap false] [--global false] [--sample-correction true] [--scale false]
              [--weight-se false] [--timeout-seconds N]
            Input is the TreeMix population header and ordered rows of allele count pairs a,b.
            Each invocation runs one original fit or one bootstrap replicate. Use distinct explicit seeds
            and output directories for independent replicates. Products include fit.treeout.gz and fit.llik.
            Set OMICSMATIC_TREEMIX to the original executable or install treemix on PATH.
            """;
    private static final Set<String> OPTIONS=Set.of("counts","out","executable","migrations","block-size","root",
            "seed","bootstrap","global","sample-correction","scale","weight-se","timeout-seconds");

    private TreeMixCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP); out.print(TreeMixCovariance.HELP); out.print(TreeMixPlotCli.HELP); return 0;
        }
        if (args[0].equals("covariance")) return TreeMixCovariance.run(args,out,err);
        String[] options=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("plot")) return TreeMixPlotCli.run(options,out,err);
        if (!args[0].equals("fit-original")) { err.println("FAIL2. Unknown treemix operation. See treemix --help."); return 2; }
        if (options.length==0 || Arrays.asList(options).contains("--help")) { out.print(HELP); return 0; }
        try {
            var o=FollowupSupport.options(options,OPTIONS);
            return VariantScoreAnalysis.execute("treemix",args[0],o,out,err,(w,m,a)->fit(o,w,m,a));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()); return 2; }
    }

    private static String executable(Map<String,String> o) {
        Path installed=Path.of(System.getProperty("user.home"),".local","share","omicsmatic","treemix","1.13","bin","treemix");
        String def=Files.isRegularFile(installed)?installed.toString():"treemix";
        return FollowupSupport.executable(o.getOrDefault("executable",System.getenv().getOrDefault("OMICSMATIC_TREEMIX",def)));
    }

    private static int runProcess(List<String> args,Path dir,Path log,int timeout) throws IOException,InterruptedException {
        Process p;
        try {
            p=new ProcessBuilder(args).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start TreeMix. Supply --executable with a working 1.13 binary and its runtime libraries. "+e.getMessage());
        }
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("TreeMix exceeded its timeout. Inspect "+log.getFileName()+" and increase --timeout-seconds for this model");
            return p.exitValue();
        } finally { if (p.isAlive()) p.destroyForcibly(); }
    }

    static boolean versionMatches(int exit,List<String> lines) {
        // TreeMix.cpp prints help then returns 1. Some launchers normalize that help exit to zero.
        return (exit==0 || exit==1) && lines.stream().map(String::strip).anyMatch("TreeMix v. 1.13"::equals)
                && lines.stream().map(String::strip).anyMatch("$Revision: 231 $"::equals);
    }

    static List<String> flags(Map<String,String> o,List<String> populations) throws IOException {
        var flags=new ArrayList<String>();
        flags.addAll(List.of("-k",Integer.toString(FollowupSupport.integer(o,"block-size",1,1,Integer.MAX_VALUE)),
                "-m",Integer.toString(FollowupSupport.integer(o,"migrations",0,0,Integer.MAX_VALUE))));
        if (o.containsKey("root")) {
            var names=Arrays.asList(o.get("root").split(",",-1));
            if (!populations.containsAll(names) || new HashSet<>(names).size()!=names.size() || names.size()==populations.size())
                throw new IOException("Specify distinct --root populations present in the input, leaving at least one ingroup");
            flags.addAll(List.of("-root",o.get("root")));
        }
        if (o.containsKey("seed")) flags.addAll(List.of("-seed",Integer.toString(FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE))));
        if (FollowupSupport.bool(o,"bootstrap",false)) flags.add("-bootstrap");
        if (FollowupSupport.bool(o,"global",false)) flags.add("-global");
        if (!FollowupSupport.bool(o,"sample-correction",true)) flags.add("-noss");
        if (FollowupSupport.bool(o,"scale",false)) flags.add("-scale");
        if (FollowupSupport.bool(o,"weight-se",false)) flags.add("-se");
        return flags;
    }

    private static void fit(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path input=Path.of(FollowupSupport.required(o,"counts")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore TreeMix allele counts "+input);
        var summary=TreeMixCovariance.validateCounts(input);
        var flags=flags(o,summary.populations());
        int block=FollowupSupport.integer(o,"block-size",1,1,Integer.MAX_VALUE);
        if (summary.populations().size()<3 || summary.sites()/block<2)
            throw new VariantScoreAnalysis.Unavailable("Supply three or more populations and at least two complete SNP blocks for the original covariance and standard errors; reduce --block-size or supply more loci");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",7200,1,Integer.MAX_VALUE);
        String exe=executable(o);
        Path version=work.getParent().resolve("original-version.txt");
        int probe=runProcess(List.of(exe,"-h"),work,version,30);
        if (!versionMatches(probe,Files.readAllLines(version)))
            throw new VariantScoreAnalysis.Unavailable("Install TreeMix 1.13 and verify its shared libraries with treemix -h; inspect original-version.txt");
        Path gzip=work.resolve("input.gz");
        // The original reads a gzipped stream. Stage plain text losslessly and use a short relative filename.
        if (input.getFileName().toString().endsWith(".gz")) Files.copy(input,gzip);
        else try (var stream=new GZIPOutputStream(Files.newOutputStream(gzip))) { Files.copy(input,stream); }
        Path log=work.getParent().resolve("original.log");
        var cmd=new ArrayList<>(List.of(exe,"-i","input.gz","-o","fit")); cmd.addAll(flags);
        manifest.put("original_arguments",cmd); manifest.put("populations",summary.populations());
        manifest.put("sites",summary.sites()); manifest.put("complete_blocks",summary.sites()/block);
        int exit;
        try { exit=runProcess(cmd,work,log,timeout); } finally { Files.deleteIfExists(gzip); }
        manifest.put("original_exit",exit);
        if (exit!=0) throw new IOException("Original TreeMix exited "+exit+". Inspect original.log and confirm rooting, informative count data and block size");
        try (var lines=Files.lines(log)) {
            lines.filter(s->s.toLowerCase(java.util.Locale.ROOT).contains("warning")).distinct().limit(10)
                    .forEach(s->warnings.add("Original TreeMix: "+s.strip()));
        }
        if (!o.containsKey("seed")) warnings.add("Original TreeMix selected a time-based seed. Supply --seed to reproduce a fit.");
        if (summary.sites()%block!=0) warnings.add("The last incomplete block contains "+summary.sites()%block+" loci. Original covariance uses complete blocks.");
        var result=TreeMixProducts.validate(work,summary.populations(),!flags.contains("-noss"));
        int requested=FollowupSupport.integer(o,"migrations",0,0,Integer.MAX_VALUE);
        if (result.migrations()!=requested)
            warnings.add("TreeMix requested "+requested+" migration edges and returned "+result.migrations()+". Compare fit.llik and original.log.");
        manifest.put("fitted_migrations",result.migrations()); manifest.put("final_log_likelihood",result.likelihood());
    }
}
