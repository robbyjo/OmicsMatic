/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeSet;

final class VerifyBamIdOriginal {
    private VerifyBamIdOriginal() {}
    private static final String SETUP = "Install first-generation VerifyBamID with tools/literature/verifybamid_original_install.py, "
            + "then pass its binary with --executable or VERIFYBAMID_EXECUTABLE.";
    static final String HELP = """
        verifybamid estimate-original --bam ALIGNED.bam --vcf MARKERS.vcf[.gz] --out NEW
          [--runtime-version 1.1.1|1.1.3] [--executable PATH] [--mode site|self|best]
          [--sample-id ID] [--ignore-rg true|false] [--precise true|false]
          [--count-overlaps true|false] [--bai INDEX (1.1.3 only)]
          [--min-mapq 10] [--min-baseq 13] [--max-baseq 40] [--max-depth 20]
          [--min-af 0.01] [--min-call-rate 0.5] [--timeout-seconds 86400]
          Default site, edition 1.1.3, aggregate read groups. Site uses VCF ALT frequencies
          for FREEMIX. Self compares matched donor genotypes. Best compares all candidates.
          --min-maf is an alias for minimum ALT frequency. Provide a local coordinate-sorted
          BAM and adjacent .bai. Outputs selfSM.tsv and depthSM.tsv, plus bestSM.tsv in best
          mode and RG tables with --ignore-rg false. SKIP3 identifies missing prerequisites.
          FAIL2 identifies bad input or failed execution. Read WARNINGS.md for sparse results.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<2 || Set.of("--help","-h","help").contains(args[1])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("bam","vcf","out",
                    "bai","count-overlaps","executable","runtime-version","mode","sample-id","ignore-rg","precise","min-mapq",
                    "min-baseq","max-baseq","max-depth","min-af","min-maf","min-call-rate","timeout-seconds"));
            return VariantScoreAnalysis.execute("verifybamid","estimate-original",opts,out,err,
                    (work,manifest,warnings)->execute(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        Path file=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" "+file);
        return file;
    }

    private static Path index(Path bam) throws IOException {
        Path named=Path.of(bam+".bai");
        if (Files.isRegularFile(named)) return named;
        String file=bam.getFileName().toString();
        if (file.endsWith(".bam")) {
            Path alternate=bam.resolveSibling(file.substring(0,file.length()-4)+".bai");
            if (Files.isRegularFile(alternate)) return alternate;
        }
        throw new VariantScoreAnalysis.Unavailable("Missing BAM index. Coordinate-sort and index the BAM with samtools index");
    }

    private static double fraction(Map<String,String> opts,String key,double fallback) {
        double value=FollowupSupport.number(opts,key,fallback);
        if (!Double.isFinite(value) || value<0 || value>1) throw new IllegalArgumentException("--"+key+" must be between 0 and 1");
        return value;
    }

    private static void execute(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=o.getOrDefault("runtime-version","1.1.3"), mode=o.getOrDefault("mode","site");
        if (!Set.of("1.1.1","1.1.3").contains(version)) throw new IllegalArgumentException("Use --runtime-version 1.1.1 or 1.1.3");
        if (!Set.of("site","self","best").contains(mode)) throw new IllegalArgumentException("Use --mode site, self or best");
        if (o.containsKey("min-af") && o.containsKey("min-maf")) throw new IllegalArgumentException("Supply one of --min-af and --min-maf");
        double minAf=fraction(o,o.containsKey("min-maf")?"min-maf":"min-af",0.01);
        double callRate=fraction(o,"min-call-rate",0.5);
        int mapQ=FollowupSupport.integer(o,"min-mapq",10,0,255);
        int minQ=FollowupSupport.integer(o,"min-baseq",13,0,93);
        int maxQ=FollowupSupport.integer(o,"max-baseq",40,0,93);
        int depth=FollowupSupport.integer(o,"max-depth",20,1,1000000);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        boolean aggregate=FollowupSupport.bool(o,"ignore-rg",true), precise=FollowupSupport.bool(o,"precise",false);
        boolean countOverlaps=FollowupSupport.bool(o,"count-overlaps",false);
        if (o.containsKey("bai") && version.equals("1.1.1")) throw new IllegalArgumentException("Edition 1.1.1 requires a standard adjacent BAM index");
        Path bam=input(o,"bam"),vcf=input(o,"vcf"),bai=o.containsKey("bai")?input(o,"bai"):index(bam);
        String exe=o.getOrDefault("executable",System.getenv().getOrDefault("VERIFYBAMID_EXECUTABLE","verifyBamID"));
        if (o.containsKey("executable") || !exe.equals("verifyBamID")) exe=Path.of(exe).toAbsolutePath().normalize().toString();
        Path scratch=Files.createDirectory(work.resolve("scratch"));
        Path probe=scratch.resolve("version.log");
        Biobambam2Original.invoke(List.of(exe,"--noPhoneHome"),null,null,probe,work,30,SETUP);
        String banner="verifyBamID "+version+" -- verify identity and purity of sequence data";
        if (Files.readAllLines(probe).stream().noneMatch(l->l.strip().equals(banner)))
            throw new VariantScoreAnalysis.Unavailable("Expected first-generation VerifyBamID "+version+". "+SETUP);
        var cmd=new ArrayList<>(List.of(exe,"--noPhoneHome","--bam",bam.toString(),"--vcf",vcf.toString(),"--"+mode,
                "--minMapQ",Integer.toString(mapQ),"--minQ",Integer.toString(minQ),"--maxQ",Integer.toString(maxQ),
                "--maxDepth",Integer.toString(depth),"--minAF",Double.toString(minAf),"--minCallRate",Double.toString(callRate),
                "--out","stock"));
        if (o.containsKey("bai")) cmd.addAll(List.of("--bai",bai.toString()));
        if (countOverlaps) cmd.add("--ignoreOverlapPair");
        if (aggregate) cmd.add("--ignoreRG");
        if (precise) cmd.add("--precise");
        if (o.containsKey("sample-id")) cmd.addAll(List.of("--smID",FollowupSupport.required(o,"sample-id")));
        Path processLog=work.resolve("upstream.log");
        int status=Biobambam2Original.invoke(cmd,null,null,processLog,work,timeout,SETUP);
        if (status!=0) {
            Path log=work.resolve("stock.log");
            throw new IOException("VerifyBamID "+version+" exited "+status+". "+tail(processLog)+" "+(Files.isRegularFile(log)?tail(log):"")
                    +" Check the BAM index, reference chromosomes, VCF frequencies and sample IDs.");
        }
        var tables=new ArrayList<>(List.of("selfSM","depthSM"));
        if (mode.equals("best")) tables.add("bestSM");
        if (!aggregate) {
            tables.addAll(List.of("selfRG","depthRG"));
            if (mode.equals("best")) tables.add("bestRG");
        }
        for (String name:tables) {
            Path file=work.resolve("stock."+name);
            if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Original table "+name+" is missing");
            if (!name.startsWith("depth")) inspect(file,name,mode,warnings);
            Files.move(file,work.resolve(name+".tsv"));
        }
        if (!hasRepeatedCoverage(work.resolve("depthSM.tsv")))
            warnings.add("No retained SNP has two or more observations. FREEMIX cannot distinguish mixture proportions with only single observations. Use more covered common SNPs.");
        if (Files.isRegularFile(work.resolve("stock.log"))) Files.move(work.resolve("stock.log"),work.resolve("original.log"));
        if (depth>20 && !precise) warnings.add("VerifyBamID warns of precision loss above --max-depth 20. Compare a --precise true run.");
        manifest.put("upstream_version",version);
        manifest.put("mode",mode);
        manifest.put("original_command",cmd);
        manifest.put("bam_sha256",FollowupSupport.hash(bam));
        manifest.put("bai_sha256",FollowupSupport.hash(bai));
        manifest.put("vcf_sha256",FollowupSupport.hash(vcf));
        if (Files.isRegularFile(Path.of(exe))) manifest.put("original_executable_sha256",FollowupSupport.hash(Path.of(exe)));
        FollowupSupport.removeTree(scratch);
    }

    private static boolean hasRepeatedCoverage(Path histogram) throws IOException {
        try (BufferedReader in=Files.newBufferedReader(histogram)) {
            if (!"#RG\tDEPTH\t#SNPs\t%SNPs\t%CUMUL".equals(in.readLine())) throw new IOException("Unexpected depthSM header");
            for (String line; (line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if (fields.length!=5) throw new IOException("Unexpected depthSM row");
                if (Integer.parseInt(fields[1])>=2 && Long.parseLong(fields[2])>0) return true;
            }
        }
        return false;
    }

    private static String tail(Path path) throws IOException {
        var lines=new ArrayDeque<String>();
        try (BufferedReader in=Files.newBufferedReader(path)) {
            for (String l; (l=in.readLine())!=null;) if (!l.isBlank()) {
                if (lines.size()==4) lines.removeFirst();
                lines.addLast(l.strip());
            }
        }
        return String.join(" ",lines);
    }

    private static void inspect(Path path,String table,String mode,List<String> warnings) throws IOException {
        var issues=new TreeSet<String>();
        try (BufferedReader in=Files.newBufferedReader(path)) {
            String header=in.readLine();
            if (header==null || !header.startsWith("#SEQ_ID\tRG\tCHIP_ID\t#SNPS\t#READS\tAVG_DP\tFREEMIX\t"))
                throw new IOException("Unexpected original table header in "+table);
            int rows=0;
            for (String l;(l=in.readLine())!=null;) {
                String[] f=l.split("\t",-1);
                if (f.length!=19) throw new IOException("Expected 19 original columns in "+table);
                rows++;
                if (Long.parseLong(f[3])==0 || Long.parseLong(f[4])==0) issues.add("zero retained SNPs or reads");
                if (!mode.equals("site") && (f[2].equals("NA") || f[11].equals("NA"))) issues.add("a missing genotype match or CHIPMIX estimate");
                if (Set.of("na","-nan","nan","inf","-inf").contains(f[6].toLowerCase(java.util.Locale.ROOT)))
                    issues.add("an undefined FREEMIX estimate");
            }
            if (rows==0) issues.add("no result rows");
        }
        if (!issues.isEmpty())
            warnings.add(table+" contains "+String.join(", ",issues)+". Verify chromosome naming, allele frequencies, BAM coverage and donor IDs before interpreting estimates.");
    }
}
