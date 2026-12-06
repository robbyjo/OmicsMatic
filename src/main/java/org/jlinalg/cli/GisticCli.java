/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class GisticCli {
    private GisticCli() {}
    static final String HELP="""
        gistic report [--lesions FILE] [--amp-genes FILE] [--del-genes FILE] [--scores FILE]
                      [--broad FILE] [--threshold-matrix FILE] [--q-cutoff 0.25] [--genome-build BUILD] --out NEW_DIR
        gistic compare --reference REPORT_DIR --observed REPORT_DIR [--scope wide|peak|region] --out NEW_DIR
        gistic plot --scores FILE [--genome-build BUILD] [--plot-q 0.01] [--max-neg-log10-q Y] --out NEW_DIR
        gistic marker-profile --segments SEG --markers MARKERS --unit copy-change|log2
                      [--amp-threshold 0.1] [--del-threshold 0.1] [--denominator covered|cohort] --out NEW_DIR
        gistic run --segments SEG --refgene MAT [--executable FILE] [--mcr-root DIR] --out NEW_DIR
          Original runtime options: --markers FILE, --cnv FILE, --sample-list FILE, --confidence P,
          --q-cutoff P, --amp-threshold X, --del-threshold X, --cap X, --resolution X, --broad-length X,
          --max-segments N, --join-segments N, --sample-center METHOD, --timeout-seconds N.
          --broad-analysis, --arm-peel, --gene-gistic, --remove-x, --save-gene, --save-data and --save-seg take true or false.
        Coordinates are 1-based inclusive. The Java marker profile calculates frequencies and mean
        event magnitudes. For deconstruction, G-scores, q-values and fitted peaks, supply your
        registered GISTIC executable or set GISTIC_EXECUTABLE. Missing resources produce SKIP3.
        """;
    private static final Map<String,Set<String>> KEYS=Map.of(
        "report",Set.of("lesions","amp-genes","del-genes","scores","broad","threshold-matrix","q-cutoff","genome-build","out"),
        "plot",Set.of("scores","out","genome-build","plot-q","max-neg-log10-q"),"compare",Set.of("reference","observed","scope","out"),
        "marker-profile",Set.of("segments","markers","unit","amp-threshold","del-threshold","denominator","out"),
        "run",Set.of("segments","refgene","executable","markers","cnv","sample-list","mcr-root","amp-threshold","del-threshold",
                "confidence","q-cutoff","cap","resolution","broad-length","max-segments","join-segments","sample-center",
                "timeout-seconds","broad-analysis","arm-peel","gene-gistic","remove-x","save-gene","save-data","save-seg","out"));
    private static final List<String> INPUTS=List.of("lesions","amp-genes","del-genes","scores","broad","threshold-matrix","segments","refgene","markers","cnv","sample-list");
    private static Path path(Map<String,String> opts,String key) {
        return opts.containsKey(key)?Path.of(opts.get(key)).toAbsolutePath().normalize():null;
    }
    private static void capture(Path file,Map<String,String> hashes) throws IOException {
        if(!Files.exists(file))throw new NoSuchFileException(file.toString());
        if(!Files.isRegularFile(file))throw new IOException("Expected a regular input file at "+file);
        hashes.put(file.toString(),FollowupSupport.hash(file));
    }
    private static Map<String,String> hashes(Map<String,String> opts) throws IOException {
        Map<String,String> result=new LinkedHashMap<>();
        for(String key:INPUTS) if(opts.containsKey(key))capture(path(opts,key),result);
        for(String key:List.of("reference","observed")) if(opts.containsKey(key)) {
            Path dir=path(opts,key);
            if(!Files.isDirectory(dir))throw new NoSuchFileException(dir.toString());
            for(String name:List.of("lesions.tsv","gene-peaks.tsv","peak-genes.tsv","genome-build.txt")) {
                Path file=dir.resolve(name); if(Files.exists(file))capture(file,result);
            }
        }
        return result;
    }
    private static void execute(String op,Map<String,String> opts,Path work,Path stage,Map<String,Object> manifest) throws Exception {
        switch(op) {
            case "report","plot" -> {
                if(op.equals("plot"))FollowupSupport.required(opts,"scores");
                if(opts.containsKey("threshold-matrix") && opts.containsKey("lesions"))throw new IOException("Use separate output directories for a complete lesion report and a published matrix extract.");
                if(opts.containsKey("q-cutoff") && !opts.containsKey("broad"))throw new IOException("--q-cutoff requires --broad for arm significance.");
                if(opts.containsKey("genome-build")) {
                    String build=opts.get("genome-build").strip();
                    if(build.isBlank() || build.lines().count()!=1)throw new IOException("Supply a single assembly identifier.");
                    Files.writeString(work.resolve("genome-build.txt"),build+"\n");
                }
                boolean partial=opts.containsKey("threshold-matrix");
                if(!partial || List.of("amp-genes","del-genes","scores","broad").stream().anyMatch(opts::containsKey)) {
                    var counts=GisticResults.write(path(opts,"lesions"),path(opts,"amp-genes"),path(opts,"del-genes"),path(opts,"scores"),path(opts,"broad"),work);
                    manifest.put("normalized_rows",counts);
                }
                if(partial) GisticAnalysis.partial(path(opts,"threshold-matrix"),work);
                if(opts.containsKey("lesions")) GisticAnalysis.samples(work);
                if(opts.containsKey("broad")) GisticAnalysis.arms(work,opts.getOrDefault("q-cutoff","0.25"));
                if(op.equals("plot")) GisticPlot.write(work,opts);
            }
            case "compare" -> {
                FollowupSupport.required(opts,"reference");FollowupSupport.required(opts,"observed");
                GisticCompare.write(path(opts,"reference"),path(opts,"observed"),opts.getOrDefault("scope","wide"),work);
            }
            case "marker-profile" -> {
                FollowupSupport.required(opts,"segments");FollowupSupport.required(opts,"markers");
                manifest.put("markers",GisticMarkers.write(path(opts,"segments"),path(opts,"markers"),opts,work));
            }
            case "run" -> GisticRuntime.run(opts,work,stage,manifest);
            default -> throw new IOException("Unknown GISTIC operation "+op);
        }
    }
    private static void delete(Path root) throws IOException {
        if(!Files.exists(root))return;
        try(var paths=Files.walk(root)) {
            for(Path p:paths.sorted(Comparator.reverseOrder()).toList())Files.delete(p);
        }
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || (args.length==1 && Set.of("--help","help","-h").contains(args[0]))) {out.print(HELP);return 0;}
        String op=args[0];
        try {
            if(!KEYS.containsKey(op))throw new IllegalArgumentException("Unknown GISTIC operation "+op);
            Map<String,String> opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),KEYS.get(op));
            int[] code={0};
            FollowupSupport.externalTransaction(opts,"gistic-"+op,(stage,manifest)->{
                Path work=Files.createDirectory(stage.resolve("work")); List<Path> promoted=new ArrayList<>();
                String warning="";
                try {
                    Map<String,String> before=hashes(opts);manifest.put("scientific_input_sha256",before);
                    execute(op,opts,work,stage,manifest);
                    if(!before.equals(hashes(opts)))throw new IOException("An input changed during analysis.");
                    for(String note:List.of("comparison-warning.txt","plot-warning.txt")) if(Files.exists(work.resolve(note)))warning+=Files.readString(work.resolve(note))+"\n";
                    try(var files=Files.list(work)) {
                        for(Path p:files.toList()) {
                            Path target=stage.resolve(p.getFileName());Files.move(p,target);promoted.add(target);
                        }
                    }
                } catch(NoSuchFileException e) {
                    code[0]=3;warning="SKIP3. Missing resource: "+e.getMessage()+". Supply the specified input or registered executable, then retry in a new directory.\n";
                } catch(Exception e) {
                    code[0]=2;warning="FAIL2. "+e.getMessage()+". Check the stated input or upstream diagnostics, then retry in a new directory.\n";
                } finally {
                    if(code[0]!=0)for(Path p:promoted)delete(p);
                    delete(work);
                }
                String status=code[0]==3?"skipped":code[0]==2?"failed":warning.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warning.isEmpty())Files.writeString(stage.resolve("WARNINGS.md"),"# GISTIC "+status+"\n\n"+warning);
            });
            Path dir=path(opts,"out"),warning=dir.resolve("WARNINGS.md");
            if(Files.isRegularFile(warning))err.print(Files.readString(warning));
            if(code[0]==0)out.println("Wrote GISTIC "+op+" results to "+dir);
            return code[0];
        } catch(Exception e) {err.println("FAIL2. "+e.getMessage()+". Check gistic --help and select a new output directory.");return 2;}
    }
}
