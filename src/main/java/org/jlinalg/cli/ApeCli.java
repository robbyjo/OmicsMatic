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

final class ApeCli {
    static final String HELP = """
            ape pcoa-original --distance FILE --out NEW [--correction none|lingoes|cailliez]
            ape moran-original --values FILE --weights FILE --out NEW [--scaled false --na-rm false --alternative two.sided|less|greater]
            ape root-original --tree FILE.nwk --outgroup LABELS.txt --out NEW [--resolve-root false]
            ape patristic-original --tree FILE.nwk --out NEW
            Each original route accepts --runtime-version 5.6-2|5.8 (default 5.8), --rscript PATH,
            --r-library DIRECTORY and --timeout-seconds 3600. It writes result.rds and portable tables or rooted.nwk.
            Distance/weight matrices are tab-separated with header id followed by the same IDs as the rows.
            The trait file has id and value columns in that order. The outgroup has one tip label per line.
            """;
    private static final Map<String,Set<String>> OPTIONS=Map.of("pcoa-original",Set.of("distance","correction"),
            "moran-original",Set.of("values","weights","scaled","na-rm","alternative"),
            "root-original",Set.of("tree","outgroup","resolve-root"),"patristic-original",Set.of("tree"));
    private ApeCli() { }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);out.print(ApeNative.HELP);out.print(ApeTree.HELP);return 0;
        }
        String op=args[0];
        if(Set.of("pcoa","moran").contains(op)) return ApeNative.run(args,out,err);
        if(Set.of("root","patristic").contains(op)) return ApeTree.run(args,out,err);
        if(!OPTIONS.containsKey(op)) {err.println("FAIL2. Unknown ape command. See ape --help.");return 2;}
        if(Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var keys=new HashSet<>(OPTIONS.get(op));
            keys.addAll(Set.of("runtime-version","rscript","r-library","out","timeout-seconds"));
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("ape",op,opts,out,err,(work,m,w)->original(op,opts,work,m,w));
        } catch(IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See ape --help.");return 2;}
    }
    static Path input(Map<String,String> o,String key,Map<String,Object> manifest) throws IOException {
        Path file=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(file) || !Files.isReadable(file))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable --"+key+" input "+file);
        manifest.put(key+"_sha256",FollowupSupport.hash(file));
        return file;
    }
    private static String choice(Map<String,String> opts,String key,String fallback,Set<String> accepted) {
        String v=opts.getOrDefault(key,fallback);
        if(!accepted.contains(v)) throw new IllegalArgumentException("Choose --"+key+" from "+accepted);
        return v;
    }
    private static void original(String op,Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=choice(opts,"runtime-version","5.8",Set.of("5.6-2","5.8"));
        Path standard=Path.of(System.getProperty("user.home"),".local","share","omicsmatic","ape",version,"library");
        String lib=opts.getOrDefault("r-library",Files.isDirectory(standard)?standard.toString():"");
        if(opts.containsKey("r-library")) {
            Path explicit=Path.of(lib).toAbsolutePath().normalize();
            if(lib.isBlank()||!Files.isDirectory(explicit)||!Files.isDirectory(explicit.resolve("ape")))
                throw new VariantScoreAnalysis.Unavailable("Install the chosen ape release in --r-library "+explicit);
            lib=explicit.toString();
        }
        int seconds=FollowupSupport.integer(opts,"timeout-seconds",3600,1,2592000);
        Path script=work.resolve("ape.R");
        List<String> args=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("rscript","Rscript")),"--vanilla",
                script.toAbsolutePath().toString(),op,version,lib,work.toAbsolutePath().toString()));
        List<String> products=new ArrayList<>(List.of("result.rds"));
        switch(op) {
            case "pcoa-original" -> {
                args.add(input(opts,"distance",manifest).toString());
                args.add(choice(opts,"correction","none",Set.of("none","lingoes","cailliez")));
                products.addAll(List.of("vectors.tsv","values.tsv","pcoa.tsv"));
            }
            case "moran-original" -> {
                args.add(input(opts,"values",manifest).toString());args.add(input(opts,"weights",manifest).toString());
                args.add(String.valueOf(FollowupSupport.bool(opts,"scaled",false)));args.add(String.valueOf(FollowupSupport.bool(opts,"na-rm",false)));
                args.add(choice(opts,"alternative","two.sided",Set.of("two.sided","greater","less")));products.add("moran.tsv");
            }
            case "root-original" -> {
                args.add(input(opts,"tree",manifest).toString());args.add(input(opts,"outgroup",manifest).toString());
                args.add(String.valueOf(FollowupSupport.bool(opts,"resolve-root",false)));products.add("rooted.nwk");
            }
            case "patristic-original" -> {args.add(input(opts,"tree",manifest).toString());products.add("distances.tsv");}
            default -> throw new AssertionError(op);
        }
        try(var stream=ApeCli.class.getResourceAsStream("/org/jlinalg/ape/original.R")) {
            if(stream==null) throw new IOException("Rebuild the JAR with the ape R worker");
            Files.copy(stream,script);
        }
        manifest.put("worker_sha256",FollowupSupport.hash(script));manifest.put("provider","CRAN ape "+version);
        Path log=work.getParent().resolve("upstream.log");
        Process p;
        try {p=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException ex) {throw new VariantScoreAnalysis.Unavailable("Install R and set --rscript to its Rscript executable");}
        try {
            p.getOutputStream().close();
            if(!p.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("ape timed out; review upstream.log or increase --timeout-seconds");
        } finally {
            if(p.isAlive()) {p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
            Files.deleteIfExists(script);
        }
        String last="Review upstream.log";
        try(var in=Files.newBufferedReader(log)) {
            String line;while((line=in.readLine())!=null) {
                if(line.startsWith("WARNING. ")) warnings.add(line.substring(9));
                if(!line.isBlank()) last=line.strip();
            }
        }
        if(p.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(last);
        if(p.exitValue()!=0) throw new IOException("ape exited "+p.exitValue()+". "+last+"; inspect upstream.log");
        if(Files.exists(work.resolve("vectors-cor.tsv"))) products.add("vectors-cor.tsv");
        for(String item:products) {
            Path file=work.resolve(item);
            if(!Files.isRegularFile(file)||Files.size(file)==0) throw new IOException("Missing original ape product "+item);
            manifest.put(item+"_sha256",FollowupSupport.hash(file));
        }
    }
}
