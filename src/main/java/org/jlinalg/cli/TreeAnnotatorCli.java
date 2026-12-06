/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;

final class TreeAnnotatorCli {
    private TreeAnnotatorCli() {}
    static final String HELP = """
            Posterior-tree summaries from existing NEXUS or Newick files
            treeannotator summarize --trees TREES[.gz] [--burnin-percent 0..99] [--heights keep|mean|median|ca] --out NEW
            treeannotator summarize-original --trees TREES[.gz] [--release 2.6.0|2.6.7] [--beast-jar FILE] [--java FILE]
              [--burnin-percent 0..99] [--heights keep|mean|median|ca] [--posterior-limit NUMBER] [--target-tree FILE[.gz]]
              [--force-discrete true|false] [--low-memory true|false] [--hpd2d FRACTION | --no-hpd2d true]
              [--no-sampled-ancestors true|false] [--timeout-seconds N] --out NEW
            The original uses the release's own Java TreeAnnotator. Default release 2.6.7; CLI burn-in 0%, CA heights,
            maximum clade credibility and posterior cutoff 0. Supply the matching official beast.jar or set
            TREEANNOTATOR_BEAST_JAR. See docs/literature/treeannotator/ORIGINAL.md for official restore instructions.
            """;
    private static final Map<String,String> RELEASES=Map.of(
            "2.6.0","a72e4a78ace3286aba552ca519fa182d14f631b9243b8d63f5ae8363957f492c",
            "2.6.7","bd0973b2024a3f3ac4fb3f896900a732f1755b78b1212724360e0cac825f37ac");
    private static final Pattern COUNT=Pattern.compile("Processing (\\d+) trees from file");
    private static final Pattern DISCARDED=Pattern.compile("after ignoring first [0-9]+% = ([0-9]+) trees");
    private static final Set<String> COMMON=Set.of("trees","out","burnin-percent","heights");
    private static final Set<String> ORIGINAL=Set.of("release","beast-jar","java","posterior-limit",
            "target-tree","force-discrete","low-memory","hpd2d","no-hpd2d","no-sampled-ancestors","timeout-seconds");

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(args.length==0 || (args.length==1 && Set.of("-h","--help","help").contains(args[0]))) {
            stdout.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            boolean original=op.equals("summarize-original");
            if(!original && !op.equals("summarize")) throw new IllegalArgumentException("Unknown TreeAnnotator command "+op);
            Set<String> allowed=new HashSet<>(COMMON);
            if(original) allowed.addAll(ORIGINAL);
            Map<String,String> opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] exit={0};
            FollowupSupport.externalTransaction(opts,"treeannotator-"+op,(stage,manifest)->{
                List<String> warnings=new ArrayList<>();
                Path products=Files.createDirectory(stage.resolve("products"));
                try {
                    Path trees=regular(FollowupSupport.required(opts,"trees"),"posterior tree input");
                    Map<Path,String> before=new LinkedHashMap<>();
                    before.put(trees,FollowupSupport.hash(trees));
                    FollowupSupport.integer(opts,"burnin-percent",0,0,99);
                    String heights=opts.getOrDefault("heights","ca");
                    if(!Set.of("ca","mean","median","keep").contains(heights))
                        throw new IllegalArgumentException("--heights must be ca, mean, median or keep");
                    Map<String,Object> analysis=original?original(trees,opts,stage,products,before,warnings):
                            TreeAnnotatorNative.run(trees,opts,products);
                    for(var entry:before.entrySet()) if(!FollowupSupport.hash(entry.getKey()).equals(entry.getValue()))
                        throw new IOException("Input changed during analysis: "+entry.getKey());
                    Map<String,String> hashes=new LinkedHashMap<>();
                    before.forEach((p,h)->hashes.put(p.toString(),h));
                    manifest.put("scientific_inputs_and_runtime_sha256",hashes);
                    manifest.put("analysis",analysis);
                    if(analysis.get("warnings") instanceof Collection<?> notes) notes.forEach(n->warnings.add(n.toString()));
                    try(var paths=Files.list(products)) {
                        for(Path p:paths.toList()) Files.move(p,stage.resolve(p.getFileName()));
                    }
                } catch(NoSuchFileException unavailable) {
                    exit[0]=3;
                    warnings.add("SKIP3. "+unavailable.getMessage()+". Restore the specified input or the release-matched official runtime and select a new output directory.");
                } catch(Exception failure) {
                    exit[0]=2;
                    warnings.add("FAIL2. "+failure.getMessage()+". Check the tree set, target, and runtime.log when present and retry in a new directory.");
                } finally {
                    FollowupSupport.removeTree(products);
                }
                String status=exit[0]==3?"skipped":exit[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
                if(!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# TreeAnnotator "+status+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            Path out=Path.of(opts.get("out"));
            if(Files.isRegularFile(out.resolve("WARNINGS.md"))) stderr.print(Files.readString(out.resolve("WARNINGS.md")));
            if(exit[0]==0) stdout.println("Wrote TreeAnnotator "+op+" to "+out);
            return exit[0];
        } catch(Exception e) {
            stderr.println("FAIL2. "+e.getMessage()+". See treeannotator --help.");
            return 2;
        }
    }

    private static Path regular(String value,String role) throws IOException {
        Path path=Path.of(value).toAbsolutePath().normalize();
        if(!Files.exists(path)) throw new NoSuchFileException(role+" "+path);
        if(!Files.isRegularFile(path)) throw new IOException(role+" is not a regular file: "+path);
        return path;
    }

    private static Path originalInput(Path file,Path expanded) throws IOException {
        if(!file.getFileName().toString().endsWith(".gz")) return file;
        try(var input=new GZIPInputStream(Files.newInputStream(file))) {
            Files.copy(input,expanded);
        }
        return expanded;
    }

    private static Map<String,Object> original(Path trees,Map<String,String> opts,Path stage,Path products,
                                               Map<Path,String> before,List<String> warnings) throws Exception {
        String release=opts.getOrDefault("release","2.6.7");
        if(!RELEASES.containsKey(release)) throw new IllegalArgumentException("Supported original releases are 2.6.0 and 2.6.7");
        String height=opts.getOrDefault("heights","ca");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        List<String> arguments=new ArrayList<>();
        if(opts.containsKey("burnin-percent")) arguments.addAll(List.of("-burnin",opts.get("burnin-percent")));
        if(opts.containsKey("heights")) arguments.addAll(List.of("-heights",height));
        if(opts.containsKey("posterior-limit"))
            arguments.addAll(List.of("-limit",Double.toString(FollowupSupport.number(opts,"posterior-limit",0))));
        for(var setting:Map.of("force-discrete","-forceDiscrete","low-memory","-lowMem","no-hpd2d","-nohpd2D",
                "no-sampled-ancestors","-noSA").entrySet())
            if(FollowupSupport.bool(opts,setting.getKey(),false)) arguments.add(setting.getValue());
        if(opts.containsKey("hpd2d")) {
            double hpd=FollowupSupport.number(opts,"hpd2d",0.8);
            if(hpd<=0 || hpd>=1 || arguments.contains("-nohpd2D"))
                throw new IllegalArgumentException("--hpd2d requires a fraction strictly between 0 and 1, with bivariate HPDs enabled");
            arguments.addAll(List.of("-hpd2D",Double.toString(hpd)));
        }
        String configured=System.getenv("TREEANNOTATOR_BEAST_JAR");
        Path defaultJar=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","treeannotator",release,"beast.jar");
        Path jar=regular(opts.getOrDefault("beast-jar",configured==null?defaultJar.toString():configured),"BEAST "+release+" beast.jar");
        String jarHash=FollowupSupport.hash(jar);
        if(!RELEASES.get(release).equals(jarHash)) throw new NoSuchFileException("The supplied beast.jar does not match official release "+release+" SHA-256 "+RELEASES.get(release));
        before.put(jar,jarHash);
        String defaultJava=Path.of(System.getProperty("java.home"),"bin",System.getProperty("os.name").startsWith("Windows")?"java.exe":"java").toString();
        Path java=regular(opts.getOrDefault("java",defaultJava),"Java executable");
        if(!Files.isExecutable(java)) throw new NoSuchFileException("Java runtime is not executable: "+java);
        Path scratch=Files.createTempDirectory(stage,"original-").toAbsolutePath();
        Path log=stage.resolve("runtime.log");
        try {
            if(opts.containsKey("target-tree")) {
                Path target=regular(opts.get("target-tree"),"user target tree");
                before.put(target,FollowupSupport.hash(target));
                arguments.addAll(List.of("-target",originalInput(target,scratch.resolve("target.tree")).toString()));
            }
            Path result=products.resolve("annotated.tree").toAbsolutePath();
            arguments.addAll(List.of(originalInput(trees,scratch.resolve("input.trees")).toString(),result.toString()));
            List<String> cmd=new ArrayList<>(List.of(java.toString(),"-Djava.awt.headless=true","-Duser.language=en",
                    "-cp",jar.toString(),"beast.app.treeannotator.TreeAnnotator"));
            cmd.addAll(arguments);
            ProcessBuilder builder=new ProcessBuilder(cmd).directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process child=builder.start();
            try {
                if(!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original process exceeded --timeout-seconds "+timeout);
            } finally {
                if(child.isAlive()) {
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            if(child.exitValue()!=0) throw new IOException("Original TreeAnnotator exited "+child.exitValue()+"; see runtime.log");
            long retained=0;
            long discarded=0;
            boolean correctVersion=false;
            boolean computedCommonAncestorHeights=false;
            try(var lines=Files.newBufferedReader(log)) {
                String line;
                while((line=lines.readLine())!=null) {
                    if(line.contains("TreeAnnotator v"+release+",")) correctVersion=true;
                    Matcher m=COUNT.matcher(line);
                    if(m.find()) retained=Long.parseLong(m.group(1));
                    Matcher burn=DISCARDED.matcher(line);
                    if(burn.find()) discarded=Long.parseLong(burn.group(1));
                    if(line.contains("Setting node heights...")) computedCommonAncestorHeights=true;
                }
            }
            if(!correctVersion || retained<=0 || !Files.isRegularFile(result) || Files.size(result)==0)
                throw new IOException("The upstream process produced no verified annotated posterior tree; see runtime.log");
            boolean hasHeader=false,hasTree=false,hasEnd=false;
            try(var lines=Files.newBufferedReader(result)) {
                String line;
                while((line=lines.readLine())!=null) {
                    String normalized=line.strip().toLowerCase(Locale.ROOT);
                    if(normalized.equals("#nexus")) hasHeader=true;
                    if(normalized.startsWith("tree ") && normalized.contains("=") && normalized.endsWith(";")) hasTree=true;
                    if(hasTree && normalized.equals("end;")) hasEnd=true;
                }
            }
            if(!hasHeader || !hasTree || !hasEnd) throw new IOException("Incomplete original NEXUS output; see runtime.log");
            if(release.equals("2.6.0") && height.equals("keep"))
                warnings.add("BEAST2 2.6.0 accepts -heights keep but computes common-ancestor heights. Use release 2.6.7 for preserved target heights.");
            if(release.equals("2.6.0") && discarded>0 && computedCommonAncestorHeights && Set.of("ca","keep").contains(height))
                warnings.add("BEAST2 2.6.0 included one zero for each of "+discarded+
                        " discarded trees when reporting CAheight_mean, CAheight_median, CAheight_95%_HPD and CAheight_range. "+
                        "It computed the tree branch lengths from the retained samples. Use release 2.6.7 for CAheight summaries over retained trees.");
            Map<String,Object> info=new LinkedHashMap<>();
            info.put("release",release);
            info.put("original_main","beast.app.treeannotator.TreeAnnotator");
            info.put("retained_trees",retained);
            info.put("discarded_trees",discarded);
            info.put("target",opts.containsKey("target-tree")?"user":"maximum_clade_credibility");
            info.put("actual_height_mode",release.equals("2.6.0") && height.equals("keep")?"ca":height);
            info.put("burnin_percent",opts.getOrDefault("burnin-percent","0"));
            return info;
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
}
