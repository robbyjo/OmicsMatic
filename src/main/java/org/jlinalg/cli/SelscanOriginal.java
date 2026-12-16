/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class SelscanOriginal {
    static final String HEADER="id\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh";
    private static final Set<String> SCAN=Set.of("vcf","vcf-ref","map","out","exe","threads","cutoff","max-gap",
            "gap-scale","max-extend","pmap","alt","trunc-ok","unphased","wagh","timeout-seconds");
    private static final Set<String> NORM=Set.of("inputs","out","exe","crit-val","crit-percent","bp-win","winsize",
            "min-snps","qbins","timeout-seconds");
    private static final String HELP="""
            selscan xpehh-original --vcf TARGET.vcf[.gz] --vcf-ref REF.vcf[.gz] --map MATCHED.map --out NEW
              [--unphased true|false] [--pmap true] [--cutoff 0.05] [--gap-scale 20000] [--max-gap 200000]
              [--max-extend 1000000] [--threads 1] [--alt true] [--trunc-ok true] [--wagh true]
            selscan norm-original --inputs FILELIST --out NEW [--crit-val 2 | --crit-percent FRACTION]
              [--bp-win true --winsize 100000 --min-snps 10 --qbins 10]
            Select a local original executable using --exe FILE, SELSCAN_BINARY or SELSCAN_NORM_BINARY, or PATH.
            The scanner is selscan v2.0.0 and the companion is norm v1.3.0 from the same release.
            Input one matching chromosome per scan. --pmap true uses the VCF physical positions instead of a genetic map.
            The scanner writes xpehh.tsv. Normalization pools the score files in FILELIST (one path per line,
            relative to that list), then writes normalized-0001.tsv onward and files.tsv in input order.
            Both commands accept --timeout-seconds N (default 86400). Use a new output directory.
            """;
    private SelscanOriginal() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || List.of("help","-h","--help").contains(args[0])) {
            out.print(SelscanXpEhh.HELP); out.print(HELP); return 0;
        }
        if (args[0].equals("xpehh")) return SelscanXpEhh.run(args,out,err);
        boolean norm=args[0].equals("norm-original");
        if (!norm && !args[0].equals("xpehh-original")) {
            err.println("FAIL2. Unknown selscan operation. See selscan --help."); return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),norm?NORM:SCAN);
            return VariantScoreAnalysis.execute("selscan",args[0],opt,out,err,(work,manifest,warnings)->{
                int timeout=FollowupSupport.integer(opt,"timeout-seconds",86400,1,Integer.MAX_VALUE);
                Path exe=runtime(norm,opt,work,manifest);
                if (norm) normalize(exe,opt,work,manifest,warnings,timeout);
                else scan(exe,opt,work,manifest,warnings,timeout);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See selscan --help."); return 2;
        }
    }

    private static Path readable(Path path, String role) throws IOException {
        Path f=path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(f) || !Files.isReadable(f))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable "+role+" at "+f);
        return f;
    }

    private static Path runtime(boolean norm, Map<String,String> o, Path work, Map<String,Object> manifest) throws Exception {
        String name=norm?"norm":"selscan", env=norm?"SELSCAN_NORM_BINARY":"SELSCAN_BINARY";
        String value=o.getOrDefault("exe",System.getenv(env));
        if (value==null || value.isBlank()) value=name+(System.getProperty("os.name").startsWith("Windows")?".exe":"");
        String resolved=FollowupSupport.executable(value);
        if (!Path.of(resolved).isAbsolute()) {
            resolved=null;
            String search=System.getenv("PATH");
            if (search!=null) for (String dir:search.split(java.util.regex.Pattern.quote(java.io.File.pathSeparator))) {
                if (dir.isBlank()) continue;
                Path candidate=Path.of(dir).resolve(value);
                if (Files.isRegularFile(candidate) && Files.isExecutable(candidate)) { resolved=candidate.toString(); break; }
            }
        }
        if (resolved==null) throw new VariantScoreAnalysis.Unavailable("Install the "+name+" executable from the selscan v2.0.0 release and pass --exe FILE or set "+env);
        Path f=readable(Path.of(resolved),name+" executable");
        String version=norm?"norm v1.3.0":"selscan v2.0.0";
        Path log=work.getParent().resolve("version.log");
        int exit=launch(List.of(f.toString(),"--help"),work,log,20);
        String help=Files.readString(log);
        if ((exit!=0 && exit!=1) || !help.lines().anyMatch(s->s.startsWith(version)) || !help.contains("--xpehh")
                || (!norm && !help.contains("--unphased")))
            throw new IOException("Expected "+version+" from release v2.0.0 at "+f+". Check version.log; build tag v2.0.0 for Windows (its published scanner EXE is v1.3.0)");
        manifest.put("release","v2.0.0"); manifest.put("original_version",version);
        manifest.put("executable",f.toString()); manifest.put("executable_sha256",FollowupSupport.hash(f));
        return f;
    }

    private static void scan(Path exe, Map<String,String> o, Path work, Map<String,Object> manifest,
                             List<String> warnings, int timeout) throws Exception {
        Path target=readable(Path.of(FollowupSupport.required(o,"vcf")),"target VCF");
        Path ref=readable(Path.of(FollowupSupport.required(o,"vcf-ref")),"reference VCF");
        boolean physical=FollowupSupport.bool(o,"pmap",false), unphased=FollowupSupport.bool(o,"unphased",false);
        Path map=physical?null:readable(Path.of(FollowupSupport.required(o,"map")),"matched genetic map");
        if (physical && o.containsKey("map")) warnings.add("The --pmap true setting uses VCF physical distances and ignores the supplied genetic map.");
        if (unphased && FollowupSupport.bool(o,"wagh",false)) throw new IllegalArgumentException("--wagh requires phased haplotypes");
        double cutoff=FollowupSupport.number(o,"cutoff",0.05);
        if (!(cutoff>0 && cutoff<1)) throw new IllegalArgumentException("--cutoff must be between zero and one");
        for (String key:List.of("max-gap","gap-scale","threads")) FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE);
        FollowupSupport.integer(o,"max-extend",1000000,Integer.MIN_VALUE,Integer.MAX_VALUE);
        int loci=SelscanPanel.validate(target,ref,map,unphased);
        var args=new ArrayList<>(List.of(exe.toString(),"--xpehh","--vcf",target.toString(),"--vcf-ref",ref.toString(),"--out","result"));
        if (map!=null) args.addAll(List.of("--map",map.toString()));
        for (String key:List.of("threads","cutoff","max-gap","gap-scale","max-extend"))
            if (o.containsKey(key)) args.addAll(List.of("--"+key,o.get(key)));
        for (String key:List.of("pmap","unphased","alt","wagh","trunc-ok"))
            if (FollowupSupport.bool(o,key,false)) args.add("--"+key);
        var inputs=new LinkedHashMap<String,String>();
        inputs.put("vcf",FollowupSupport.hash(target)); inputs.put("vcf-ref",FollowupSupport.hash(ref));
        if (map!=null) inputs.put("map",FollowupSupport.hash(map));
        manifest.put("input_sha256",inputs); manifest.put("paired_markers",loci); manifest.put("original_arguments",args.subList(1,args.size()));
        execute(args,work,timeout);
        String stem=FollowupSupport.bool(o,"alt",false)?"result.xpehh.alt":"result.xpehh";
        Path scores=work.resolve(stem+".out");
        if (!Files.isRegularFile(scores)) throw new IOException("Original completed without its score table; inspect upstream.log");
        long rows=validateScores(scores,false,null);
        Files.move(scores,work.resolve("xpehh.tsv"));manifest.put("reported_rows",rows);
        if (rows<loci) warnings.add("The original reported "+rows+" of "+loci+" markers. Inspect "+stem+".log for edge and gap exclusions.");
    }

    private static int launch(List<String> args, Path work, Path log, int timeout) throws Exception {
        Process p=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original timed out. Inspect "+log.getFileName()+" or increase --timeout-seconds for the analysis");
            return p.exitValue();
        } finally {
            if (p.isAlive()) { p.destroyForcibly(); p.waitFor(); }
        }
    }

    private static void execute(List<String> args, Path work, int timeout) throws Exception {
        Path log=work.getParent().resolve("upstream.log");int code=launch(args,work,log,timeout);
        if (code!=0) {
            String hint;
            try (var lines=Files.lines(log)) { hint=lines.filter(s->s.contains("ERROR") || s.contains("Error")).findFirst().orElse("inspect upstream.log"); }
            throw new IOException("Upstream returned exit "+code+". "+hint+". See upstream.log");
        }
    }

    private static void normalize(Path exe, Map<String,String> o, Path work, Map<String,Object> manifest,
                                  List<String> warnings, int timeout) throws Exception {
        Path list=readable(Path.of(FollowupSupport.required(o,"inputs")),"score-file list");
        if (o.containsKey("crit-val") && o.containsKey("crit-percent"))
            throw new IllegalArgumentException("Choose --crit-val or --crit-percent");
        if (o.containsKey("crit-val") && !(FollowupSupport.number(o,"crit-val",2)>0))
            throw new IllegalArgumentException("--crit-val must be positive");
        double percentile=FollowupSupport.number(o,"crit-percent",0.01);
        if (!(percentile>0 && percentile<1)) throw new IllegalArgumentException("--crit-percent must be between zero and one");
        boolean windows=FollowupSupport.bool(o,"bp-win",false);
        for (String key:List.of("winsize","min-snps","qbins")) {
            if (o.containsKey(key) && !windows) throw new IllegalArgumentException("--"+key+" requires --bp-win true");
            FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE);
        }
        var inputs=new ArrayList<Path>();
        var unique=new HashSet<Path>();
        for (String line:Files.readAllLines(list)) {
            if (line.isBlank()) continue;
            Path f=readable(list.getParent().resolve(line.strip()),"listed XP-EHH table");
            if (!unique.add(f.toRealPath())) throw new IOException("Duplicate score file in --inputs: "+f);
            inputs.add(f);
        }
        if (inputs.isEmpty()) throw new VariantScoreAnalysis.Unavailable("The input list is empty. Supply one chromosome score table per line");
        var args=new ArrayList<>(List.of(exe.toString(),"--xpehh","--log","norm.log"));
        for (String key:List.of("crit-val","crit-percent","winsize","min-snps","qbins"))
            if (o.containsKey(key)) args.addAll(List.of("--"+key,o.get(key)));
        if (windows) args.add("--bp-win");
        args.add("--files");
        var inputRecords=new ArrayList<Map<String,Object>>();
        var staged=new ArrayList<String>();
        long total=0, fixedCount=0;
        Path fixedFile=work.resolve("fixed-frequency.tsv");
        try (var fixed=Files.newBufferedWriter(fixedFile)) {
            fixed.write("input_index\tinput_row\tid\tpos\tprevious_eligible_id\tprevious_eligible_pos\n");
            for (int i=0;i<inputs.size();i++) {
                String name=String.format(Locale.ROOT,"input-%04d.out",i+1);
                ScoreCounts counts=inspectScores(inputs.get(i),false,work.resolve(name),i+1,fixed);
                total+=counts.rows(); fixedCount+=counts.fixed(); staged.add(name); args.add(name);
                inputRecords.add(Map.of("file",inputs.get(i).toString(),"sha256",FollowupSupport.hash(inputs.get(i)),
                        "rows",counts.rows(),"fixed_test_frequency_rows",counts.fixed()));
            }
        }
        if (fixedCount==0) Files.delete(fixedFile);
        else warnings.add("Original norm v1.3.0 fits only test frequencies below 1. For "+fixedCount+
                " raw rows with p1=1 it may omit leading records or repeat the preceding eligible row's standardized score. "+
                "Inspect fixed-frequency.tsv and the source tables in files.tsv before interpreting their tail flags.");
        manifest.put("score_inputs",inputRecords); manifest.put("original_arguments",args.subList(1,args.size()));
        manifest.put("input_list_sha256",FollowupSupport.hash(list));
        if (total==0) throw new VariantScoreAnalysis.Unavailable("No score rows in the supplied chromosomes. Check upstream edge and gap exclusions");
        if (windows && total<20) throw new VariantScoreAnalysis.Unavailable("Fewer than 20 pooled scores. Supply more markers before calculating windows");
        execute(args,work,timeout);
        long normRows=0;
        try (var index=VariantScoreAnalysis.output(work,"files.tsv","input_index","source","input_rows","normalized_file","normalized_rows","windows_file")) {
            for (int i=0;i<staged.size();i++) {
                String name=staged.get(i), normalized=String.format(Locale.ROOT,"normalized-%04d.tsv",i+1);
                Path generated=work.resolve(name+".norm");
                if (!Files.isRegularFile(generated)) throw new IOException("Missing expected upstream normalization product "+generated.getFileName());
                long count=validateScores(generated,true,null); normRows+=count;
                Files.move(generated,work.resolve(normalized));
                String winName="";
                if (windows) {
                    try (var candidates=Files.newDirectoryStream(work,name+".norm.*kb.windows")) {
                        var it=candidates.iterator();
                        if (!it.hasNext()) throw new IOException("Missing upstream window table for "+name);
                        Path file=it.next();
                        if (it.hasNext()) throw new IOException("Ambiguous window products for "+name);
                        winName=String.format(Locale.ROOT,"windows-%04d.tsv",i+1);
                        Files.move(file,work.resolve(winName));
                    }
                }
                Files.delete(work.resolve(name));
                index.printRecord(i+1,inputs.get(i).toString(),inputRecords.get(i).get("rows"),normalized,count,winName);
            }
        }
        manifest.put("reported_rows",normRows);
        if (normRows==0) warnings.add("norm retained no rows. Its single pooled XP-EHH bin requires at least 20 eligible scores.");
        else if (normRows<total) warnings.add("norm retained "+normRows+" of "+total+" raw scores; inspect its original frequency rules.");
        for (int i=0;i<inputs.size();i++) {
            Path file=work.resolve(String.format(Locale.ROOT,"normalized-%04d.tsv",i+1));
            try (var lines=Files.lines(file)) {
                long undefined=lines.skip(1).filter(s->!Double.isFinite(normalizedNumber(s.split("\\s+")[8]))).count();
                if (undefined>0) warnings.add(file.getFileName()+" has "+undefined+" undefined original standardized scores. Check pooled score variance.");
            }
        }
    }

    private static double normalizedNumber(String s) {
        String token=s.toLowerCase(Locale.ROOT);
        if (List.of("nan","-nan","+nan","nan(ind)","-nan(ind)","1.#ind","-1.#ind","1.#qnan","-1.#qnan","1.#snan","-1.#snan").contains(token)) return Double.NaN;
        if (List.of("inf","+inf","infinity","+infinity").contains(token)) return Double.POSITIVE_INFINITY;
        if (List.of("-inf","-infinity").contains(token)) return Double.NEGATIVE_INFINITY;
        return Double.parseDouble(s);
    }

    private record ScoreCounts(long rows, long fixed) { }

    static long validateScores(Path path, boolean normalized, Path copy) throws IOException {
        return inspectScores(path,normalized,copy,0,null).rows();
    }

    private static ScoreCounts inspectScores(Path path, boolean normalized, Path copy, int inputIndex,
                                            java.io.BufferedWriter fixed) throws IOException {
        String header=normalized?HEADER+"\tnormxpehh\tcrit":HEADER;
        int width=normalized?10:8;
        try (var in=FollowupSupport.textReader(path);var out=copy==null?null:Files.newBufferedWriter(copy)) {
            String first=in.readLine();
            if (first==null || !header.equals(first.strip().replaceAll("\\s+","\t")))
                throw new IOException("Unexpected XP-EHH columns in "+path.getFileName()+". Expected "+header.replace('\t',' '));
            if (out!=null) { out.write(header); out.write('\n'); }
            long n=0, fixedCount=0; int previous=0;
            String previousId="", previousPosition="";
            for (String line;(line=in.readLine())!=null;) {
                String[] fields=line.strip().split("\\s+");
                if (fields.length!=width) throw new IOException("Incorrect XP-EHH field count on line "+(n+2)+" of "+path.getFileName());
                int pos=Integer.parseInt(fields[1]);
                if (pos<1 || pos<previous) throw new IOException("Positions must be positive and ordered within each chromosome score file");
                previous=pos;
                for (int j=2;j<8;j++) if (!Double.isFinite(Double.parseDouble(fields[j])))
                    throw new IOException("Nonfinite raw XP-EHH field on line "+(n+2)+". Supply the original finite raw table");
                if (fixed!=null && Double.parseDouble(fields[7])!=-9999) {
                    double frequency=Double.parseDouble(fields[3]);
                    if (frequency==1.0) {
                        fixedCount++;
                        fixed.write(inputIndex+"\t"+(n+1)+"\t"+fields[0]+"\t"+fields[1]+"\t"+
                                previousId+"\t"+previousPosition+"\n");
                    } else if (frequency<1.0) {
                        previousId=fields[0]; previousPosition=fields[1];
                    }
                }
                if (normalized) {
                    normalizedNumber(fields[8]);
                    int flag=Integer.parseInt(fields[9]);
                    if (flag < -1 || flag > 1) throw new IOException("Invalid normalized tail flag in "+path);
                }
                if (out!=null) { out.write(line); out.write('\n'); }
                n++;
            }
            return new ScoreCounts(n,fixedCount);
        }
    }
}
