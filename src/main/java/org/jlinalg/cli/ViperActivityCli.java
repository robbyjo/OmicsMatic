/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class ViperActivityCli {
    private ViperActivityCli() {}
    private static final Set<String> METHODS=Set.of("none","scale","rank","mad","ttest");
    private static final Set<String> NATIVE=Set.of("area","viper","meta","ttest");
    private static final String HELP="""
            viper-activity area|viper|meta --expression FILE --regulon FILE --out NEW [--minsize N]
              viper/meta: --method none|scale|rank|mad|ttest --eset-filter true|false --adaptive-size true|false
              meta: --mvws POWER or INFLECTION,SLOPE
            viper-activity ttest --expression FILE --groups FILE --group1 CASE --group2 REFERENCE --out NEW
            Append -original to an operation to run a private licensed R installation.
            To use ttest results as a signature, select gene and statistic, retaining finite scores and reporting exclusions.
            Expression TSV columns are gene followed by sample IDs. Regulon TSV columns are network, regulator,
            target, tfmode and likelihood. Group columns are sample and group. Output includes WARNINGS.md.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || help(args[0])) {out.print(HELP); return 0;}
        String op=args[0];
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (op.endsWith("-original") && NATIVE.contains(op.substring(0,op.length()-9)))
            return ViperActivityOriginal.run(op,tail,out,err);
        if (!NATIVE.contains(op)) {err.println("FAIL2. Select area, viper, meta or ttest. See viper-activity --help.");return 2;}
        if (tail.length==1 && help(tail[0])) {out.print(HELP);return 0;}
        var keys=new HashSet<>(Set.of("expression","out"));
        if (op.equals("ttest")) keys.addAll(Set.of("groups","group1","group2"));
        else {
            keys.addAll(Set.of("regulon","minsize"));
            if (!op.equals("area")) keys.addAll(Set.of("method","eset-filter","adaptive-size"));
            if (op.equals("meta")) keys.add("mvws");
        }
        try {
            var opts=FollowupSupport.options(tail,keys);
            return VariantScoreAnalysis.execute("viper-activity",op,opts,out,err,
                    (dir,manifest,warnings)->analyse(op,opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See viper-activity --help.");
            return 2;
        }
    }

    private static boolean help(String arg) { return Set.of("help","-h","--help").contains(arg); }

    private static void analyse(String op,Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var paths=new LinkedHashMap<String,Path>();
        boolean ttest=op.equals("ttest");
        for (String key:List.of("expression",ttest?"groups":"regulon")) {
            Path path=Path.of(FollowupSupport.required(opts,key));
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+path);
            paths.put(key,path);
            manifest.put(key+"_sha256",FollowupSupport.hash(path));
        }
        var data=ViperActivityInput.expression(paths.get("expression"));
        manifest.put("expression_genes",data.genes().size());
        manifest.put("expression_samples",data.samples().size());
        if (ttest) {
            String first=FollowupSupport.required(opts,"group1"),second=FollowupSupport.required(opts,"group2");
            int[] groups=ViperActivityInput.groups(paths.get("groups"),data.samples(),first,second);
            int uncertain=0;
            try (var stream=Files.newBufferedWriter(dir.resolve("signature.tsv"))) {
                stream.write("gene\tstatistic\tp_value\n");
                for (int g=0; g<data.genes().size(); g++) {
                    var test=ViperActivitySignature.contrast(data.values()[g],groups);
                    stream.write(data.genes().get(g)+"\t"+format(test.statistic())+"\t"+format(test.pValue())+"\n");
                    if (!Double.isFinite(test.statistic()) || !Double.isFinite(test.pValue())) uncertain++;
                }
            }
            manifest.put("group1",first); manifest.put("group2",second);
            if (uncertain>0) warnings.add(uncertain+" genes have undefined or infinite statistics. Inspect group sizes, missing measurements and within-group variance before ranking them.");
        } else {
            boolean area=op.equals("area"), meta=op.equals("meta");
            var networks=ViperActivityInput.networks(paths.get("regulon"));
            if ((meta && networks.size()<2) || (!meta && networks.size()!=1))
                throw new IOException("area and viper need one network. meta needs at least two named networks.");
            String method=opts.getOrDefault("method","none");
            if (!METHODS.contains(method)) throw new IOException("Unknown expression signature method: "+method);
            int minsize=FollowupSupport.integer(opts,"minsize",area?20:25,1,Integer.MAX_VALUE);
            boolean filter=FollowupSupport.bool(opts,"eset-filter",!area);
            boolean adaptive=FollowupSupport.bool(opts,"adaptive-size",false);
            double[][] signature=ViperActivitySignature.transform(data.values(),method);
            var results=new ArrayList<ViperActivityScores.Scores>();
            for (var net:networks) results.add(ViperActivityScores.network(data,signature,net,minsize,filter,adaptive,warnings));
            var activity=results.get(0).nes();
            if (meta) {
                double[] weights=weights(opts.getOrDefault("mvws","1"));
                manifest.put("mvws",Arrays.toString(weights));
                activity=ViperActivityScores.integrate(results,data.samples().size(),weights,warnings);
            }
            if (area) write(dir.resolve("enrichment.tsv"),data.samples(),results.get(0).es());
            write(dir.resolve("activity.tsv"),data.samples(),activity);
            manifest.put("regulators_returned",activity.size());
            manifest.put("network_order",networks.stream().map(ViperActivityInput.Network::name).toList());
            manifest.put("signature_method",method); manifest.put("eset_filter",filter);
            manifest.put("minsize",minsize); manifest.put("adaptive_size",adaptive);
        }
        for (var entry:paths.entrySet()) if (!FollowupSupport.hash(entry.getValue()).equals(manifest.get(entry.getKey()+"_sha256")))
            throw new IOException("Input changed during analysis: "+entry.getKey());
    }

    static double[] weights(String text) throws IOException {
        String[] tokens=text.split(",",-1);
        if (tokens.length>2) throw new IOException("--mvws accepts a power or inflection,slope.");
        double[] values=new double[tokens.length];
        for (int i=0;i<tokens.length;i++) values[i]=ViperActivityInput.finite(tokens[i],"metaVIPER weight parameter");
        if (values.length==1 && values[0]<0) throw new IOException("Use a nonnegative power for --mvws.");
        return values;
    }

    private static void write(Path path,List<String> samples,Map<String,double[]> scores) throws IOException {
        try (var out=Files.newBufferedWriter(path)) {
            out.write("regulator\t"+String.join("\t",samples)+"\n");
            for (var row:scores.entrySet()) {
                out.write(row.getKey());
                for (double x:row.getValue()) out.write("\t"+format(x));
                out.newLine();
            }
        }
    }

    private static String format(double x) {
        if (x==Double.POSITIVE_INFINITY) return "Inf";
        if (x==Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(x);
    }
}
