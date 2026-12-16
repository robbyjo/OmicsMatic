/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class GeomxOriginal {
    static final String HELP = """
            geomxtools q3-original (--counts TSV | --rds NanoStringGeoMxSet.rds) --out NEW
              [--assay NUMERATOR.tsv | --elt ASSAY] [--quantile 0.75]
            geomxtools mixed-original (--counts TSV --metadata TSV | --rds NanoStringGeoMxSet.rds)
              --group FACTOR --out NEW [--formula "~ group + (1 | patient)"] [--reference-level LEVEL]
              [--factors FIELD,...] [--assay VALUES.tsv | --elt ASSAY] [--adjust BY|BH|holm|none|NULL]
              [--pairwise true|false] [--threads N]
            Both use original GeomxTools 3.10.0. Optional --rscript EXEC --r-library DIR(S) --timeout-seconds N.
            TSV counts are feature by segment. Metadata start with segment ID. RDS inputs may use their stored design.
            Q3 writes factors.tsv and normalized.tsv. Mixed models return anova.tsv, lsmeans.tsv and model.rds.
            Select a formula and assay scale for your analysis. See docs/literature/geomxtools/ORIGINAL.md.
            """;
    private static final Set<String> OPTIONS = Set.of("counts","assay","rds","elt","quantile","metadata","formula",
            "group","reference-level","factors","adjust","pairwise","threads","rscript","r-library","timeout-seconds","out");
    private GeomxOriginal() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length<=1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("geomxtools",args[0],options,out,err,(w,m,a)->original(args[0],options,w,m,a));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See geomxtools --help.");return 2;}
    }
    private static void original(String op, Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean mix=op.equals("mixed-original");
        if (!mix && !op.equals("q3-original")) throw new IOException("Unknown original operation");
        if (o.containsKey("counts")==o.containsKey("rds")) throw new IOException("Choose exactly one of --counts or --rds");
        if (o.containsKey("assay") && o.containsKey("elt")) throw new IOException("Choose either --assay or --elt");
        if (o.containsKey("rds") && (o.containsKey("metadata") || o.containsKey("factors"))) throw new IOException("Use stored sample annotations and factors for --rds");
        if (!mix) for (String k:List.of("metadata","formula","group","reference-level","factors","adjust","pairwise","threads"))
            if (o.containsKey(k)) throw new IOException("--"+k+" applies to mixed-original");
        if (mix && o.containsKey("quantile")) throw new IOException("--quantile applies to q3-original");
        var job=new LinkedHashMap<String,String>();job.put("operation",op);
        if (mix) {
            job.put("group",FollowupSupport.required(o,"group"));
            if (o.containsKey("counts")) {FollowupSupport.required(o,"metadata");FollowupSupport.required(o,"formula");}
            String adjust=o.getOrDefault("adjust","BY");
            if (!Set.of("none","holm","hochberg","hommel","bonferroni","BH","BY","fdr","NULL").contains(adjust)) throw new IOException("Supply an R p.adjust method or NULL for --adjust");
            job.put("adjust",adjust);
            String pair=o.getOrDefault("pairwise","true");
            if (!Set.of("true","false").contains(pair)) throw new IOException("Use true or false for --pairwise");
            job.put("pairwise",pair);job.put("threads",Integer.toString(FollowupSupport.integer(o,"threads",1,1,256)));
        } else {
            double q=Double.parseDouble(o.getOrDefault("quantile","0.75"));
            if (!(q>=0 && q<=1)) throw new IOException("--quantile must be between zero and one");
            job.put("quantile",Double.toString(q));
        }
        for (String k:List.of("formula","reference-level","factors","elt")) if (o.containsKey(k)) job.put(k,o.get(k));
        for (String k:List.of("counts","rds","assay","metadata")) if (o.containsKey(k)) {
            var path=Path.of(o.get(k)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Restore the input for --"+k+" at "+path);
            job.put(k,path.toString());manifest.put(k+"_sha256",FollowupSupport.hash(path));
        }
        var lib=Path.of(System.getProperty("user.home"),".local","share","omicsmatic","geomxtools","3.10.0","R-library");
        if (o.containsKey("r-library")) job.put("r-library",o.get("r-library")); else if (Files.isDirectory(lib)) job.put("r-library",lib.toString());
        if (job.values().stream().anyMatch(v->v.isBlank() || v.chars().anyMatch(c->c<32))) throw new IOException("Options must have nonempty single-line values");
        Path config=work.resolve("selection.dcf"), script=work.resolve("geomx-original.R");
        Files.write(config,job.entrySet().stream().map(e->e.getKey()+": "+e.getValue()).toList());
        try (var in=GeomxOriginal.class.getResourceAsStream("/org/jlinalg/geomxtools/original.R")) {
            if (in==null) throw new IOException("Rebuild the package with the original GeomxTools R adapter");
            Files.copy(in,script);
        }
        String r=FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
        int timeout=FollowupSupport.integer(o,"timeout-seconds",1200,1,86400);
        Path log=work.getParent().resolve("upstream.log");Process proc;
        try {
            proc=new ProcessBuilder(r,"--vanilla",script.toAbsolutePath().toString(),config.toAbsolutePath().toString())
                    .directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Supply --rscript and the original --r-library");}
        try {
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new VariantScoreAnalysis.Unavailable("GeomxTools timed out. Increase --timeout-seconds or reduce the requested model panel");
        } finally {if (proc.isAlive()) {proc.descendants().forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly();proc.waitFor();}}
        String diagnostic="Inspect upstream.log";
        try (var reader=Files.newBufferedReader(log)) {
            for (String line;(line=reader.readLine())!=null;) {
                if (line.startsWith("WARNING. ") && !warnings.contains(line.substring(9))) warnings.add(line.substring(9));
                if (line.startsWith("SKIP3. ") || line.startsWith("FAIL2. ")) diagnostic=line;
            }
        }
        if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(diagnostic);
        if (proc.exitValue()!=0) throw new IOException(diagnostic);
        for (String name:mix?List.of("anova.tsv","lsmeans.tsv","model.rds"):List.of("normalized.tsv","factors.tsv")) {
            Path file=work.resolve(name);
            if (!Files.isRegularFile(file) || Files.size(file)==0L) throw new IOException("Missing original GeomxTools output "+name);
        }
        var runtime=Files.readAllLines(work.resolve("runtime.txt"));
        if (!runtime.contains("GeomxTools 3.10.0")) throw new IOException("Unexpected GeomxTools version");
        manifest.put("provider","Bioconductor GeomxTools 3.10.0");manifest.put("runtime",runtime);
        Files.delete(script);
    }
}
