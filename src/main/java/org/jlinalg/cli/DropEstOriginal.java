/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Tagged-BAM molecule counting with an external, version-checked dropEst executable. */
final class DropEstOriginal {
    private static final String HELP = """
            dropest count-original (--bam FILE | --bam-list FILE) --config-xml FILE --out NEW
              [--gtf FILE --locations eiEIBA --velocity true|false --min-genes N --max-cells N]
              [--exe FILE --rscript FILE --timeout-seconds N]
            Supply aligned, tagged BAMs and the matching annotation or original gene tags.
            The adapter sets -f -w. With --velocity true it also writes the three upstream layers.
            Without --locations the source uses eEBA. The P015 command used --velocity true --locations eiEIBA.
            A BAM list has one path per line relative to the list. Install dropEst 0.8.6 and R with Matrix.
            See docs/literature/dropest/ORIGINAL.md for tag and cell-filter settings.
            """;
    private static final Set<String> OPTIONS=Set.of("bam","bam-list","config-xml","out","gtf","locations","velocity",
            "exe","rscript","timeout-seconds","min-genes","max-cells");

    private DropEstOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP); out.print(DropEstNative.HELP); out.print(DropEstMatrixQc.HELP); return 0;
        }
        if (args[0].equals("count")) return DropEstNative.run(args,out,err);
        if (args[0].equals("matrix-qc")) return DropEstMatrixQc.run(args,out,err);
        if (!args[0].equals("count-original")) { err.println("FAIL2. See dropest --help for supported operations."); return 2; }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("dropest",args[0],options,out,err,
                    (work,manifest,warnings)->count(options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See dropest count-original --help."); return 2;
        }
    }

    static List<Path> inputs(Map<String,String> o) throws IOException {
        if (o.containsKey("bam")==o.containsKey("bam-list"))
            throw new IOException("Supply exactly one of --bam FILE or --bam-list FILE");
        if (o.containsKey("bam")) return List.of(readable(Path.of(o.get("bam"))));
        Path roster=readable(Path.of(o.get("bam-list")));
        var bams=new ArrayList<Path>();
        for (String name:Files.readAllLines(roster)) {
            if (name.isBlank()) continue;
            Path file=readable(roster.getParent().resolve(name.strip())).toRealPath();
            if (bams.contains(file)) throw new IOException("Duplicate aligned input in BAM list: "+file);
            bams.add(file);
        }
        if (bams.isEmpty()) throw new IOException("BAM list is empty");
        return bams;
    }

    private static Path readable(Path file) throws IOException {
        file=file.toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new VariantScoreAnalysis.Unavailable("Restore input "+file);
        return file;
    }

    private static Path executable(String supplied,String name,String action) throws IOException {
        if (supplied!=null && !supplied.isBlank()) {
            Path file=Path.of(supplied).toAbsolutePath().normalize();
            if (Files.isRegularFile(file) && Files.isExecutable(file)) return file;
        } else {
            for (String dir:System.getenv().getOrDefault("PATH","").split(java.util.regex.Pattern.quote(java.io.File.pathSeparator))) {
                if (dir.isBlank()) continue;
                for (String suffix:List.of("",".exe")) {
                    Path file=Path.of(dir,name+suffix);
                    if (Files.isRegularFile(file) && Files.isExecutable(file)) return file.toAbsolutePath().normalize();
                }
            }
        }
        throw new VariantScoreAnalysis.Unavailable(action);
    }

    static String locations(String value) throws IOException {
        if (!value.matches("[eiEIBA]+") || value.chars().distinct().count()!=value.length())
            throw new IOException("Supply distinct location codes from e, i, E, I, B, A");
        return value;
    }

    private static void process(List<String> cmd, Path work, Path log, int timeout) throws Exception {
        Process process=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out. See "+log.getFileName()+" and increase --timeout-seconds if appropriate");
            if (process.exitValue()!=0) {
                String last;
                try (var lines=Files.lines(log)) {
                    last=lines.filter(line->!line.isBlank()).reduce((first,second)->second).orElse("No upstream message");
                }
                if (last.contains("Can't open file with barcodes"))
                    throw new VariantScoreAnalysis.Unavailable(last+". Restore the barcode reference at its XML-relative path");
                throw new IOException("External command returned "+process.exitValue()+": "+last+". See "+log.getFileName()+
                        " and verify the BAM, tags, chromosome names and XML settings");
            }
        } finally {
            if (process.isAlive()) { process.descendants().forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
        }
    }

    private static void count(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Path exe=executable(o.getOrDefault("exe",System.getenv("DROPEST_BINARY")),"dropest","Install dropEst 0.8.6 and set --exe FILE or DROPEST_BINARY");
        Path r=executable(o.getOrDefault("rscript",System.getenv("RSCRIPT_BINARY")),"Rscript","Install Rscript and the Matrix package and supply --rscript FILE");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,604800);
        Path logs=work.getParent();
        Path help=logs.resolve("dropest-version.log");
        process(List.of(exe.toString(),"-h"),work,help,Math.min(timeout,60));
        if (!Files.readAllLines(help).stream().anyMatch(line->line.strip().equals("Version: 0.8.6")))
            throw new VariantScoreAnalysis.Unavailable("This provider requires the dropEst 0.8.6 release; see dropest-version.log and set --exe FILE");
        Path config=readable(Path.of(FollowupSupport.required(o,"config-xml")));
        Path gtf=o.containsKey("gtf")?readable(Path.of(o.get("gtf"))):null;
        List<Path> bams=inputs(o);
        var tags=DropEstInput.tags(config);
        DropEstInput.check(bams,tags,gtf==null);
        boolean velocity=FollowupSupport.bool(o,"velocity",false);
        var cmd=new ArrayList<>(List.of(exe.toString(),"-f","-w","-c",config.toString(),"-o","result"));
        if (velocity) cmd.add("-V");
        if (gtf!=null) cmd.addAll(List.of("-g",gtf.toString()));
        if (o.containsKey("locations")) cmd.addAll(List.of("-L",locations(o.get("locations"))));
        if (o.containsKey("min-genes")) cmd.addAll(List.of("-G",Integer.toString(FollowupSupport.integer(o,"min-genes",1,0,Integer.MAX_VALUE))));
        if (o.containsKey("max-cells")) cmd.addAll(List.of("-C",Integer.toString(FollowupSupport.integer(o,"max-cells",1,1,Integer.MAX_VALUE))));
        var digests=new LinkedHashMap<String,String>();
        for (Path bam:bams) { cmd.add(bam.toString()); digests.put(bam.toString(),FollowupSupport.hash(bam)); }
        manifest.put("bam_sha256",digests);
        manifest.put("dropest_sha256",FollowupSupport.hash(exe));
        manifest.put("config_sha256",FollowupSupport.hash(config));
        if (gtf!=null) manifest.put("annotation_sha256",FollowupSupport.hash(gtf));
        manifest.put("original_version","0.8.6");
        manifest.put("command",cmd);
        Path script=work.resolve("export-counts.R");
        try (var stream=DropEstOriginal.class.getResourceAsStream("/org/jlinalg/dropest/export-counts.R")) {
            if (stream==null) throw new IOException("Missing packaged dropEst matrix reader; reinstall OmicsMatic");
            Files.copy(stream,script);
        }
        Path check=logs.resolve("R-environment.log");
        try {
            process(List.of(r.toString(),"--vanilla","-e","stopifnot(requireNamespace('Matrix', quietly=TRUE))"),work,check,Math.min(timeout,120));
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Rscript must load Matrix; inspect R-environment.log and install it in the selected R library");
        }
        process(cmd,work,logs.resolve("dropest.log"),timeout);
        for (String name:List.of("result.mtx","result.genes.tsv","result.cells.tsv","result.rds")) {
            if (!Files.isRegularFile(work.resolve(name))) throw new IOException("dropEst did not produce "+name+"; inspect dropest.log");
        }
        if (velocity && !Files.isRegularFile(work.resolve("result.matrices.rds"))) throw new IOException("Missing result.matrices.rds from the original -V run");
        process(List.of(r.toString(),"--vanilla",script.toString(),Boolean.toString(velocity)),work,logs.resolve("matrix-export.log"),timeout);
        Files.delete(script);
        if (Files.size(work.resolve("result.cells.tsv"))==0 || Files.size(work.resolve("result.genes.tsv"))==0)
            warnings.add("dropEst returned an empty filtered count matrix. Check the XML pre- and post-merge gene thresholds, annotated reference names and the configured cell/UMI tags.");
        if (velocity && gtf==null && !tags.hasReadType())
            warnings.add("Velocity was requested with gene tags only and no configured read-type tag. Supply a matched GTF or the type annotation in the XML to distinguish intronic molecules.");
    }
}