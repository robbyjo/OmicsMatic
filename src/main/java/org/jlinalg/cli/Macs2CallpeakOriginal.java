/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Direct original MACS2 callpeak for prepared tag or fragment inputs. */
final class Macs2CallpeakOriginal {
    private Macs2CallpeakOriginal() {}

    static final String HELP = """
            macs2 callpeak-original --treatment FILE --format BED|BEDPE|BAM|BAMPE --genome-size hs|NUMBER
              --expected-version EXACT_2.X_VERSION --executable PATH --out NEW [--control FILE]
              [--treatment-list PATH instead of --treatment] [--control-list PATH instead of --control]
              [--broad true --broad-cutoff X] [--qvalue X | --pvalue X] [--call-summits true]
              [--nomodel true --shift INT --extsize INT] [--keep-dup all|auto|N] [--nolambda true]
              [--fe-cutoff X] [--bedgraph true --spmr true] [--timeout SECONDS]
            Lists have one file path per line without a header. Relative paths use the list's directory.
            Each call pools its treatments and controls separately. Use separate calls for independent
            pseudobulk groups. The Signac workflow handles barcode-to-group preparation.
            BED supplies single-end tags; MACS BEDPE supplies three columns (chromosome, start, end).
            BAMPE uses sequenced fragment spans. Supply matched treatment/control formats and assembly.
            hs uses the original release's human genome-size constant. Omitted flags keep upstream defaults.
            Output includes original.log, peaks_peaks.xls, summary.tsv and either peaks_peaks.narrowPeak
            with peaks_summits.bed or peaks_peaks.broadPeak with peaks_peaks.gappedPeak. A successful call
            may yield zero peaks. Missing or mismatched MACS2 gives SKIP3; unsuccessful calls give FAIL2.
            """;
    private static final Set<String> OPTIONS = Set.of("treatment","treatment-list","control","control-list",
            "format","genome-size","expected-version","executable","out","broad","broad-cutoff","qvalue","pvalue",
            "nomodel","shift","extsize","keep-dup","call-summits","nolambda","bedgraph","spmr","fe-cutoff","timeout");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Map<String,String> opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("macs2","callpeak-original",opts,out,err,
                    (work,manifest,warnings) -> call(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See macs2 callpeak-original --help."); return 2;
        }
    }

    private static void call(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String expected=FollowupSupport.required(o,"expected-version");
        if (!expected.matches("2(?:\\.[0-9]+){1,4}(?:[a-z][a-z0-9.]*)?"))
            throw new IOException("Supply an exact MACS2 version such as 2.2.7.1 or 2.2.9.1");
        int timeout=FollowupSupport.integer(o,"timeout",3600,1,86400);
        List<Path> treatment=sources(o,"treatment"), control=sources(o,"control");
        var flags=new ArrayList<>(List.of("callpeak","-t"));
        treatment.forEach(p -> flags.add(p.toString()));
        if (!control.isEmpty()) {
            flags.add("-c");
            control.forEach(p -> flags.add(p.toString()));
        }
        flags.addAll(settings(o,warnings)); flags.addAll(List.of("-n","peaks","--outdir","."));
        for (Path p : treatment) inspectInput(p,o.get("format"));
        for (Path p : control) inspectInput(p,o.get("format"));
        String exe=FollowupSupport.executable(o.getOrDefault("executable","macs2"));
        Path log=work.resolve("external.log");
        try { FollowupSupport.process(List.of(exe,"--version"),work,Math.min(timeout,30)); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot run MACS2 "+expected+
                ". Supply --executable for a working installation of that release. "+ex.getMessage()); }
        try (var lines=Files.lines(log)) {
            if (!lines.map(String::strip).anyMatch(s -> s.matches("(?i)macs2\\s+"+Pattern.quote(expected))))
                throw new VariantScoreAnalysis.Unavailable("Version probe did not identify MACS2 "+expected+". Supply the matching original executable");
        }
        manifest.put("runtime_version",expected);
        manifest.put("original_arguments",flags);
        var command=new ArrayList<>(List.of(exe)); command.addAll(flags);
        FollowupSupport.process(command,work,timeout);
        Files.move(log,work.resolve("original.log"));
        boolean broad=FollowupSupport.bool(o,"broad",false);
        String primary=broad ? "peaks_peaks.broadPeak" : "peaks_peaks.narrowPeak";
        String companion=broad ? "peaks_peaks.gappedPeak" : "peaks_summits.bed";
        for (String f : List.of(primary,companion,"peaks_peaks.xls"))
            if (!Files.isRegularFile(work.resolve(f))) throw new IOException("MACS2 returned without writing "+f+". Check model fit and treatment/control contig names");
        if (Files.size(work.resolve("peaks_peaks.xls"))==0) throw new IOException("Original XLS report is empty");
        long peaks=intervals(work.resolve(primary),broad ? 9 : 10);
        long extra=intervals(work.resolve(companion),broad ? 15 : 5);
        if (FollowupSupport.bool(o,"bedgraph",false)) {
            for (String f : List.of("peaks_treat_pileup.bdg","peaks_control_lambda.bdg"))
                if (!Files.isRegularFile(work.resolve(f))) throw new IOException("Requested bedGraph missing: "+f);
        }
        try (var t=VariantScoreAnalysis.output(work,"summary.tsv","mode","treatment_files","control_files",
                "peak_file","peak_rows","companion_file","companion_rows")) {
            t.printRecord(broad ? "broad" : "narrow",treatment.size(),control.size(),primary,peaks,companion,extra);
        }
        if (peaks==0) warnings.add("The original completed and reported zero peaks at the requested settings.");
    }

    static List<String> settings(Map<String,String> o,List<String> warnings) throws IOException {
        String format=FollowupSupport.required(o,"format"), genome=FollowupSupport.required(o,"genome-size");
        if (!Set.of("BED","BEDPE","BAM","BAMPE").contains(format)) throw new IOException("Select BED, BEDPE, BAM or BAMPE");
        if (!genome.equals("hs")) positive(genome,"genome-size",Double.POSITIVE_INFINITY);
        var args=new ArrayList<>(List.of("-g",genome,"-f",format));
        if (o.containsKey("pvalue") && o.containsKey("qvalue")) throw new IOException("Choose --qvalue or --pvalue");
        boolean broad=FollowupSupport.bool(o,"broad",false), summits=FollowupSupport.bool(o,"call-summits",false);
        if (!broad && o.containsKey("broad-cutoff")) throw new IOException("--broad-cutoff requires --broad true");
        if (broad && summits) throw new IOException("MACS2 forbids --call-summits with --broad true");
        boolean graph=FollowupSupport.bool(o,"bedgraph",false), spmr=FollowupSupport.bool(o,"spmr",false);
        if (spmr && !graph) throw new IOException("--spmr requires --bedgraph true");
        for (String key : List.of("qvalue","pvalue","broad-cutoff","fe-cutoff")) {
            if (o.containsKey(key)) {
                String value=o.get(key);
                positive(value,key,key.equals("fe-cutoff") ? Double.POSITIVE_INFINITY : 1);
                args.addAll(List.of("--"+key,value));
            }
        }
        for (String key : List.of("broad","nomodel","call-summits","nolambda"))
            if (FollowupSupport.bool(o,key,false)) args.add("--"+key);
        if (graph) args.add("--bdg");
        if (spmr) args.add("--SPMR");
        if (o.containsKey("shift")) {
            int value=FollowupSupport.integer(o,"shift",0,Integer.MIN_VALUE,Integer.MAX_VALUE);
            args.addAll(List.of("--shift",Integer.toString(value)));
            if (format.endsWith("PE") && value!=0) warnings.add("MACS2 resets --shift to zero in paired-end mode.");
        }
        if (o.containsKey("extsize")) {
            int value=FollowupSupport.integer(o,"extsize",0,1,Integer.MAX_VALUE);
            args.addAll(List.of("--extsize",Integer.toString(value)));
            if (format.endsWith("PE")) warnings.add("MACS2 uses observed paired-end fragment spans; the supplied extsize does not set them.");
        }
        if (o.containsKey("keep-dup")) {
            String value=o.get("keep-dup");
            if (!Set.of("all","auto").contains(value)) FollowupSupport.integer(o,"keep-dup",1,1,Integer.MAX_VALUE);
            args.addAll(List.of("--keep-dup",value));
        }
        return args;
    }

    private static void positive(String text,String name,double maximum) throws IOException {
        double value;
        try { value=Double.parseDouble(text); }
        catch (NumberFormatException ex) { throw new IOException("--"+name+" must be a positive finite number"); }
        if (!Double.isFinite(value) || value<=0 || value>maximum) throw new IOException("Invalid --"+name+" value "+text);
    }

    private static List<Path> sources(Map<String,String> o,String kind) throws IOException {
        String list=kind+"-list";
        if (o.containsKey(kind) && o.containsKey(list)) throw new IOException("Choose --"+kind+" or --"+list);
        if (o.containsKey(kind)) return List.of(input(Path.of(o.get(kind))));
        if (!o.containsKey(list)) {
            if (kind.equals("control")) return List.of();
            throw new IOException("Supply --treatment or --treatment-list");
        }
        Path file=input(Path.of(o.get(list)));
        var files=new ArrayList<Path>();
        var unique=new HashSet<Path>();
        try (var reader=Files.newBufferedReader(file)) {
            for (String line; (line=reader.readLine())!=null;) {
                if (line.isBlank()) continue;
                Path p=input(file.getParent().resolve(line));
                if (!unique.add(p)) throw new IOException("Repeated input in --"+list+": "+p);
                files.add(p);
            }
        }
        if (files.isEmpty()) throw new IOException("No paths in --"+list);
        return files;
    }

    private static Path input(Path p) throws IOException {
        Path canonical=p.toRealPath();
        if (!Files.isRegularFile(canonical)) throw new IOException("Expected a regular input: "+p);
        return canonical;
    }

    private static void inspectInput(Path p,String format) throws IOException {
        if (Files.size(p)==0) throw new IOException("Empty "+format+" input: "+p);
        if (format.equals("BEDPE")) {
            try (var in=FollowupSupport.textReader(p)) {
                for (String line; (line=in.readLine())!=null;) {
                    if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                    String[] f=line.split("\\t",-1);
                    if (f.length!=3) throw new IOException("MACS2 BEDPE requires a single chromosome/start/end triple per row. Convert BEDTools BEDPE or barcode-tagged fragments explicitly: "+p);
                    validInterval(f,p);
                }
            }
        }
    }

    private static long intervals(Path file,int expectedFields) throws IOException {
        long rows=0;
        try (var in=Files.newBufferedReader(file)) {
            for (String line; (line=in.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f=line.split("\\t",-1);
                if (f.length!=expectedFields) throw new IOException("Unexpected peak fields in "+file.getFileName());
                validInterval(f,file);
                rows++;
            }
        }
        return rows;
    }

    private static void validInterval(String[] fields,Path file) throws IOException {
        try {
            long start=Long.parseLong(fields[1]),end=Long.parseLong(fields[2]);
            if (fields[0].isBlank() || start<0 || end<=start) throw new NumberFormatException();
        } catch (NumberFormatException ex) { throw new IOException("Invalid half-open interval in "+file.getFileName()); }
    }
}
