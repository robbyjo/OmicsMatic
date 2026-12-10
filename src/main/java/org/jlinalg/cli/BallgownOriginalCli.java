/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class BallgownOriginalCli {
    static final String HELP = """
            ballgown expression-original --samples FILE --feature transcript|gene|exon|intron --measure NAME --out NEW
            ballgown stattest-original --samples FILE --phenotypes FILE --covariate COLUMN --out NEW
              [--feature NAME] [--measure NAME] [--type categorical|continuous] [--reference LEVEL]
              [--adjust COLUMN1,COLUMN2] [--df 4] [--lib-adjust auto|none] [--log true|false] [--fold-change true|false]
              [--min-transcript-fpkm-variance N]  Keep transcripts with across-sample FPKM variance strictly above N before fitting.
            Both accept --version 2.36.0|2.46.0 (default 2.46.0), --rscript PATH, --r-library DIR, --timeout-seconds 3600.
            Sample TSV: sample,directory. Relative paths resolve against the manifest. Phenotype TSV starts with sample;
            rows are matched by ID. Continuous tests use the original spline model. Gene uses FPKM; transcripts also
            support cov. Introns use rcount, ucount or mrcount. Exons additionally support cov and mcov; expression
            also supports cov_sd and mcov_sd. expression.tsv begins with feature_id. stattest.tsv retains the original
            feature,id,pval,qval and any fc or difference columns. Inspect settings.tsv, input-files.tsv and WARNINGS.md.
            P223 attributed differential expression to edgeR. See docs/literature/ballgown/ORIGINAL.md.
            """;
    private static final Set<String> OPTIONS=Set.of("samples","feature","measure","phenotypes","covariate","type",
            "reference","adjust","df","lib-adjust","log","fold-change","min-transcript-fpkm-variance","version","rscript","r-library","timeout-seconds","out");
    private static final Set<String> TEST_OPTIONS=Set.of("phenotypes","covariate","type","reference","adjust","df","lib-adjust","log","fold-change","min-transcript-fpkm-variance");
    private static final List<String> TABLES=List.of("e_data.ctab","i_data.ctab","t_data.ctab","e2t.ctab","i2t.ctab");
    private static final String SETUP="Use tools/literature/ballgown/runtime_install.py or select a matching "
            +"Bioconductor library using --r-library and --rscript. See docs/literature/ballgown/ORIGINAL.md.";
    private BallgownOriginalCli() {}
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || args.length==1 && Set.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            if (!Set.of("expression-original","stattest-original").contains(op)) throw new IllegalArgumentException("Unknown Ballgown operation");
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ballgown",op,opts,out,err,(work,manifest,warnings)->execute(op,opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See ballgown "+op+" --help."); return 2;
        }
    }
    private static String choice(Map<String,String> opts,String key,String fallback,String... allowed) throws IOException {
        String value=opts.getOrDefault(key,fallback);
        if (!List.of(allowed).contains(value)) throw new IOException("Choose --"+key+" from "+String.join(", ",allowed));
        return value;
    }
    private static void execute(String op,Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean test=op.equals("stattest-original");
        if (!test) for (String k:TEST_OPTIONS) if (opts.containsKey(k)) throw new IOException("--"+k+" applies only to stattest-original");
        String version=choice(opts,"version","2.46.0","2.36.0","2.46.0");
        String feature=choice(opts,"feature","transcript","transcript","gene","exon","intron");
        Set<String> measures=switch(feature) {
            case "gene" -> Set.of("FPKM");
            case "transcript" -> Set.of("FPKM","cov");
            case "intron" -> Set.of("rcount","ucount","mrcount");
            default -> test ? Set.of("rcount","ucount","mrcount","cov","mcov")
                    : Set.of("rcount","ucount","mrcount","cov","mcov","cov_sd","mcov_sd");
        };
        String measure=opts.getOrDefault("measure",measures.contains("FPKM")?"FPKM":"rcount");
        if (!measures.contains(measure)) throw new IOException("Unsupported "+feature+" measurement '"+measure+"' for "+op);
        String type=choice(opts,"type","categorical","categorical","continuous");
        String libAdjust=choice(opts,"lib-adjust","auto","auto","none");
        if (type.equals("categorical") && opts.containsKey("df")) throw new IOException("--df applies to continuous spline tests");
        if (type.equals("continuous") && opts.containsKey("reference")) throw new IOException("--reference applies to categorical tests");
        int df=FollowupSupport.integer(opts,"df",4,1,Integer.MAX_VALUE);
        boolean log=FollowupSupport.bool(opts,"log",true),fold=FollowupSupport.bool(opts,"fold-change",false);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        Path input=Path.of(FollowupSupport.required(opts,"samples")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new IOException("Missing sample manifest "+input);
        List<BallgownInputs.Sample> samples=BallgownInputs.samples(input);
        String pheno="",cov="";
        if (test) {
            Path path=Path.of(FollowupSupport.required(opts,"phenotypes")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)) throw new IOException("Missing phenotype table "+path);
            pheno=path.toString(); manifest.put("phenotypes_sha256",FollowupSupport.hash(path));
            cov=FollowupSupport.required(opts,"covariate");
        }
        String variance=opts.getOrDefault("min-transcript-fpkm-variance","");
        if (opts.containsKey("min-transcript-fpkm-variance")) {
            double threshold;
            try { threshold=Double.parseDouble(variance); }
            catch (NumberFormatException e) { throw new IOException("Expected a finite nonnegative --min-transcript-fpkm-variance"); }
            if (!Double.isFinite(threshold) || threshold < 0) throw new IOException("Expected a finite nonnegative --min-transcript-fpkm-variance");
            variance=Double.toString(threshold);
        }
        String lib=opts.getOrDefault("r-library",System.getenv().getOrDefault("BALLGOWN_R_LIBRARY",""));
        if (!lib.isBlank()) {
            Path path=Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Missing Ballgown R library. "+SETUP);
            lib=path.toString();
        }
        String r=FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("BALLGOWN_RSCRIPT","Rscript")));
        manifest.put("requested_ballgown",version); manifest.put("samples_manifest_sha256",FollowupSupport.hash(input)); manifest.put("sample_count",samples.size());
        Path stage=Files.createTempDirectory(work,".ballgown-");
        try {
            Path sampleFile=stage.resolve("samples.tsv");
            prepare(samples,stage,sampleFile,work.resolve("input-files.tsv"));
            Path bridge=stage.resolve("original.R");
            try (var stream=BallgownOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/ballgown/original.R")) {
                if(stream==null) throw new IOException("Packaged original.R missing. Restore the application JAR");
                Files.copy(stream,bridge);
            }
            var command=List.of(r,"--vanilla",bridge.toString(),op,version,lib,sampleFile.toString(),feature,measure,pheno,cov,
                    type,opts.getOrDefault("reference",""),opts.getOrDefault("adjust",""),Integer.toString(df),libAdjust,
                    Boolean.toString(log),Boolean.toString(fold),work.toAbsolutePath().toString(),variance);
            launch(command,stage,work.getParent().resolve("original.log"),timeout);
            for(String name:List.of(test?"stattest.tsv":"expression.tsv","settings.tsv")) {
                if(!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name))==0) throw new IOException("Original Ballgown omitted "+name+". Inspect original.log");
            }
            if(Files.isRegularFile(work.resolve("source-warnings.txt"))) warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally { FollowupSupport.removeTree(stage); }
    }
    private static void prepare(List<BallgownInputs.Sample> samples,Path stage,Path map,Path audit) throws IOException {
        try(var records=Files.newBufferedWriter(audit);var writer=Files.newBufferedWriter(map)) {
            records.write("sample\tfile\tbytes\tsha256\n");
            writer.write("sample\tdirectory\n");
            int i=0;
            for(var sample:samples) {
                Path alias=Files.createDirectory(stage.resolve(String.format(Locale.ROOT,"bg%08d",++i)));
                writer.write(sample.id()+"\t"+alias.toAbsolutePath().toString().replace('\\','/')+"\n");
                for(String name:TABLES) {
                    Path src=sample.directory().resolve(name);
                    if(!Files.isRegularFile(src)) throw new IOException("Missing "+name+" for sample "+sample.id()+". Supply all five .ctab files from a common assembly");
                    Path dst=alias.resolve(name);
                    try { Files.createSymbolicLink(dst,src.toAbsolutePath()); }
                    catch(IOException|UnsupportedOperationException|SecurityException e) {
                        try { Files.createLink(dst,src); }
                        catch(IOException|UnsupportedOperationException|SecurityException ignored) { Files.copy(src,dst); }
                    }
                    records.write(sample.id()+"\t"+name+"\t"+Files.size(src)+"\t"+FollowupSupport.hash(dst)+"\n");
                }
            }
        }
    }
    private static void launch(List<String> command,Path stage,Path log,int timeout) throws Exception {
        Process p;
        try { p=new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch(IOException e) { throw new VariantScoreAnalysis.Unavailable("Unable to start Rscript. "+SETUP); }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Ballgown timed out. Inspect original.log and raise --timeout-seconds if necessary");
        } finally {
            if (p.isAlive()) { OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);p.destroyForcibly(); }
        }
        if (p.exitValue()!=0) {
            var tail=new ArrayDeque<String>();
            try(var lines=Files.lines(log)) { lines.filter(s->!s.isBlank()).forEach(s->{
                if(tail.size()==6)tail.removeFirst();tail.addLast(s.substring(0,Math.min(400,s.length())));
            }); }
            String detail=String.join(" ",tail)+". Inspect original.log";
            if(p.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
            throw new IOException(detail+". Check CTAB files, common assembly, sample IDs and model design");
        }
    }
}
