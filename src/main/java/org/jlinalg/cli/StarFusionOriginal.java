/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.*;
import java.util.zip.GZIPInputStream;

/** Typed access to the original human RNA fusion caller. */
final class StarFusionOriginal {
    static final String HELP = """
        star-fusion original --genome-lib CTAT_DIR (--junctions Chimeric.out.junction[.gz] | --left reads.fq[.gz] [--right mates.fq[.gz]]) --out NEW
          [--star-fusion EXECUTABLE --star STAR --threads 2 --timeout-seconds 86400]
          [--min-junction-reads N --min-sum-frags N --min-spanning-frags-only N --min-ffpm X]
          [--max-mate-distance N --max-sensitivity true|false --no-annotation-filter true|false]
          [--examine-coding-effect true|false --inspector inspect|validate --denovo-reconstruct true|false]
        Accepts the 1.10.1 caller, STAR >=2.7.8a and a compatible CTAT genome library.
        Supplying both junctions and matching FASTQ reads uses the existing alignment and supplies reads to FusionInspector.
        Junction input must retain the final # Nreads line. Results are under original/, with caller.log and summary.tsv.
        """;
    private static final Map<String,String> SWITCHES=Map.of("max-sensitivity","--max_sensitivity","no-annotation-filter","--no_annotation_filter",
        "examine-coding-effect","--examine_coding_effect","denovo-reconstruct","--denovo_reconstruct");
    private static final Map<String,String> NUMERIC=Map.of("min-junction-reads","--min_junction_reads","min-sum-frags","--min_sum_frags",
        "min-spanning-frags-only","--min_spanning_frags_only","max-mate-distance","--STAR_max_mate_dist");
    private static final Set<String> OPTIONS;
    static {
        var keys=new HashSet<>(List.of("genome-lib","junctions","left","right","out","star-fusion","star","threads","timeout-seconds","min-ffpm","inspector"));
        keys.addAll(SWITCHES.keySet()); keys.addAll(NUMERIC.keySet()); OPTIONS=Set.copyOf(keys);
    }
    private static final String PREDICTIONS="star-fusion.fusion_predictions";
    private static final List<String> DB=List.of("AnnotFilterRule.pm","fusion_annot_lib.idx","blast_pairs.idx","trans.blast.align_coords.align_coords.dbm","pfam_domains.dbm");
    private static final Pattern TOTAL=Pattern.compile("^# Nreads ([0-9]+)(?:\\s.*)?$");
    static int run(String[] args, PrintStream out, PrintStream err) {
        if(args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("STAR-Fusion","original",o,out,err,(w,m,n)->run(o,w,m,n));
        } catch(IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See star-fusion original --help.");return 2;}
    }

    static List<String> settings(Map<String,String> o) throws IOException {
        if(!o.containsKey("left")&&!o.containsKey("junctions"))throw new IOException("Supply --left or --junctions");
        if(o.containsKey("right")&&!o.containsKey("left"))throw new IOException("--right requires --left");
        if(!o.containsKey("genome-lib"))throw new IOException("Supply --genome-lib with the matching CTAT reference and annotation");
        var settings=new ArrayList<String>();
        for(String k:new TreeSet<>(SWITCHES.keySet())) if(o.containsKey(k)) {
            if(!Set.of("true","false").contains(o.get(k)))throw new IOException("--"+k+" requires true or false");
            if(o.get(k).equals("true"))settings.add(SWITCHES.get(k));
        }
        if("true".equals(o.get("denovo-reconstruct"))&&!o.containsKey("inspector"))throw new IOException("--denovo-reconstruct requires --inspector inspect or validate");
        if(o.containsKey("inspector")) {
            if(!Set.of("inspect","validate").contains(o.get("inspector"))||!o.containsKey("left"))
                throw new IOException("--inspector requires inspect or validate and the matching --left FASTQ (and --right for paired reads)");
            settings.addAll(List.of("--FusionInspector",o.get("inspector")));
        }
        for (String k:new TreeSet<>(NUMERIC.keySet())) if(o.containsKey(k)) {
            int value=FollowupSupport.integer(o,k,0,0,Integer.MAX_VALUE);
            settings.addAll(List.of(NUMERIC.get(k),Integer.toString(value)));
        }
        if(o.containsKey("min-ffpm")) {
            double v=Double.parseDouble(o.get("min-ffpm"));
            if(!Double.isFinite(v)||v<0)throw new IOException("--min-ffpm must be finite and nonnegative");
            settings.addAll(List.of("--min_FFPM",Double.toString(v)));
        }
        return settings;
    }

    static long checkJunctions(Path file) throws IOException {
        String last=null;
        try(var rows=Files.newBufferedReader(file)) {
            for(String line;(line=rows.readLine())!=null;)last=line;
        }
        var m=TOTAL.matcher(last==null?"":last);
        if(!m.matches())throw new IOException("Missing final # Nreads denominator. Supply the complete STAR --chimOutJunctionFormat 1 report");
        long total=Long.parseLong(m.group(1));
        if(total==0)throw new IOException("STAR reported zero input fragments; FFPM requires a positive total");
        return total;
    }

    private static int execute(List<String> cmd,Path cwd,Path log,int timeout) throws Exception {
        Process p;
        try {p=new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch(IOException e){throw new VariantScoreAnalysis.Unavailable("Restore the executable STAR-Fusion v1.10.1 launcher and specify --star-fusion FILE");}
        try {
            if(!p.waitFor(timeout,TimeUnit.SECONDS))throw new IOException("STAR-Fusion exceeded --timeout-seconds. Inspect "+log.getFileName());
            return p.exitValue();
        } finally {
            if(p.isAlive()) {
                var children=OwnedProcesses.descendants(p).toList();children.forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();for(var child:children)if(child.isAlive())child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    private static Path file(Map<String,String> o,String key) throws IOException {
        Path p=Path.of(o.get(key)).toAbsolutePath().normalize();
        if(!Files.isRegularFile(p))throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" FILE");
        if(Files.size(p)==0)throw new IOException("Empty --"+key);
        return p;
    }

    private static void run(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var settings=settings(o);
        int threads=FollowupSupport.integer(o,"threads",2,1,Integer.MAX_VALUE),timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","star-fusion","1.10.1","bin","star-fusion");
        String exe=o.containsKey("star-fusion")?file(o,"star-fusion").toString():Files.isExecutable(installed)?installed.toString():"STAR-Fusion";
        Path lib=Path.of(o.get("genome-lib")).toAbsolutePath().normalize();
        for(String name:DB)if(!Files.isRegularFile(lib.resolve(name))||Files.size(lib.resolve(name))==0)
            throw new VariantScoreAnalysis.Unavailable("Restore the compatible CTAT --genome-lib directory containing "+name);
        if(!o.containsKey("junctions")&&!Files.isRegularFile(lib.resolve("ref_genome.fa.star.idx/Genome")))
            throw new VariantScoreAnalysis.Unavailable("Restore the CTAT ref_genome.fa.star.idx STAR index for FASTQ input");
        manifest.put("release","1.10.1");manifest.put("ctat_genome_lib",lib.toString());manifest.put("ctat_annotation_rules_sha256",FollowupSupport.hash(lib.resolve(DB.get(0))));
        manifest.put("caller_settings",settings);manifest.put("threads",threads);
        Path stage=Files.createTempDirectory("omicsmatic-starfusion-").toAbsolutePath();
        try {
            if(!stage.toString().matches("[A-Za-z0-9_./-]+"))throw new IOException("Use a Linux java.io.tmpdir path containing only letters, digits, dots, slashes, underscores and dashes for the upstream shell pipeline");
            var version=work.getParent().resolve("version.log");
            if(execute(List.of(exe,"--version"),stage,version,Math.min(60,timeout))!=0||
               Files.readAllLines(version).stream().noneMatch(x->x.strip().equals("STAR-Fusion version: 1.10.1")))
                throw new VariantScoreAnalysis.Unavailable("Restore original STAR-Fusion v1.10.1 and its Perl dependencies. Inspect version.log");
            var result=stage.resolve("results");
            var cmd=new ArrayList<>(List.of(exe,"--genome_lib_dir",Files.createSymbolicLink(stage.resolve("ctat"),lib).toString(),
                "-O",result.toString(),"--CPU",Integer.toString(threads)));
            for(String key:List.of("left","right","junctions","star"))if(o.containsKey(key)) {
                Path p=file(o,key); manifest.put(key+"_sha256",FollowupSupport.hash(p));
                boolean gz=p.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".gz");
                Path local=stage.resolve(key.equals("junctions")?"Chimeric.out.junction":key.equals("star")?"STAR":key+(gz?".fq.gz":".fq"));
                if(key.equals("junctions")&&gz) {
                    try(var source=new GZIPInputStream(Files.newInputStream(p))){Files.copy(source,local);}
                } else Files.createSymbolicLink(local,p);
                if(key.equals("junctions"))manifest.put("junction_total_fragments",checkJunctions(local));
                cmd.addAll(List.of(switch(key){case "junctions"->"-J";case "star"->"--STAR_PATH";default->"--"+key+"_fq";},local.toString()));
            }
            cmd.addAll(settings);
            Path log=work.getParent().resolve("caller.log");
            int status=execute(cmd,stage,log,timeout);
            checkLog(log,status,warnings);
            Path full=result.resolve(PREDICTIONS+".tsv"),abridged=result.resolve(PREDICTIONS+".abridged.tsv");
            long n=predictionRows(full),nShort=predictionRows(abridged);
            if(n!=nShort)throw new IOException("Extended and abridged STAR-Fusion results have different row counts. Inspect caller.log");
            if("true".equals(o.get("examine-coding-effect")))predictionRows(result.resolve(PREDICTIONS+".abridged.coding_effect.tsv"));
            if(n==0)warnings.add("WARNING. STAR-Fusion published zero candidates under the selected thresholds.");
            Inspection inspection=checkInspector(o.get("inspector"),result,log,n);
            if(inspection.status().equals("header-only"))warnings.add("WARNING. FusionInspector reported zero supported candidates.");
            if(inspection.status().equals("no-input-candidates"))warnings.add("WARNING. FusionInspector exited before validation because discovery supplied no candidates.");
            copyResults(result,work.resolve("original"));
            try(var summary=VariantScoreAnalysis.output(work,"summary.tsv","release","candidates","input","inspector","inspector_status","inspector_candidates")) {
                summary.printRecord("1.10.1",n,o.containsKey("junctions")?"junctions":"reads",o.getOrDefault("inspector","none"),inspection.status(),inspection.candidates());
            }
        } finally {FollowupSupport.removeTree(stage);}
    }

    static void checkLog(Path log,int status,List<String> warnings) throws IOException {
        boolean complete=false,missing=false;long notes=0;
        try(var in=Files.newBufferedReader(log)) {
            for(String line;(line=in.readLine())!=null;) {
                if(line.contains("STAR-Fusion complete."))complete=true;
                if(line.toLowerCase(Locale.ROOT).contains("warning"))notes++;
                if(line.contains("Can't locate ")&&line.contains(".pm")||line.contains("ModuleNotFoundError:")||
                    line.contains("cannot locate STAR")||line.contains("command not found")||line.contains("must set the environment variable TRINITY_HOME"))missing=true;
            }
        }
        if(notes>0)warnings.add("WARNING. The upstream pipeline reported "+notes+" warning lines. Inspect caller.log.");
        if(missing&&status!=0)throw new VariantScoreAnalysis.Unavailable("Restore the missing upstream caller dependency identified in caller.log");
        if(status!=0||!complete)throw new IOException("Original STAR-Fusion did not finish the requested analysis (status "+status+"). Inspect caller.log");
    }

    static long predictionRows(Path file) throws IOException {
        if(!Files.isRegularFile(file))throw new IOException("Missing original "+file.getFileName()+". Inspect caller.log");
        try(var reader=Files.newBufferedReader(file)) {
            String header=reader.readLine();
            if(header==null||!header.startsWith("#FusionName\t")||!header.contains("\tJunctionReadCount\t")||!header.contains("\tSpanningFragCount\t"))
                throw new IOException("Unrecognized original STAR-Fusion table header in "+file.getFileName());
            int columns=header.split("\t",-1).length;long count=0;
            for(String row;(row=reader.readLine())!=null;) {
                if(row.isBlank())continue;
                if(row.split("\t",-1).length!=columns)throw new IOException("Incomplete original prediction row in "+file.getFileName());
                count++;
            }
            return count;
        }
    }

    record Inspection(String status,String candidates) {}

    static Inspection checkInspector(String mode,Path result,Path log,long discoveryCount) throws IOException {
        if(mode==null)return new Inspection("not-requested","");
        Path dir=result.resolve("FusionInspector-"+mode);
        Path full=dir.resolve("finspector.FusionInspector.fusions.tsv");
        Path abridged=dir.resolve("finspector.FusionInspector.fusions.abridged.tsv");
        if(discoveryCount==0 && !Files.exists(full) && !Files.exists(abridged)) {
            try(var rows=Files.lines(log)) {
                if(rows.anyMatch(x->x.startsWith("No fusions listed in input file: ") && x.endsWith(", exiting gracefully.") ||
                                    x.startsWith("All fusion files: ") && x.endsWith(" are empty. Exiting gracefully.")))
                    return new Inspection("no-input-candidates","");
            }
        }
        long count=predictionRows(full);
        if(count!=predictionRows(abridged))throw new IOException("FusionInspector full and abridged result counts differ. Inspect caller.log");
        return new Inspection(count==0?"header-only":"completed",Long.toString(count));
    }

    private static void copyResults(Path source,Path destination) throws IOException {
        Files.createDirectory(destination);
        try(var paths=Files.walk(source)) {
            for(Path p:paths.sorted().toList()) {
                if(p.equals(source))continue;
                Path d=destination.resolve(source.relativize(p));
                if(Files.isSymbolicLink(p)) {
                    Path target=p.toAbsolutePath().getParent().resolve(Files.readSymbolicLink(p)).normalize();
                    if(target.startsWith(source))Files.createSymbolicLink(d,p.getParent().relativize(target));
                } else if(Files.isDirectory(p))Files.createDirectory(d);
                else if(Files.isRegularFile(p))Files.move(p,d);
            }
        }
    }
    private StarFusionOriginal() {}
}
