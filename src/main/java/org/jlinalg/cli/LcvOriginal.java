/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Invokes the separately installed original R implementation on harmonized GWAS statistics. */
final class LcvOriginal {
    static final String PIN = "39950a8b9c67d812a5f7ec8a1df6951942cb258e";
    private static final Map<String,String> HASHES = Map.of(
        "RunLCV.R", "3a3adbe1436d17f07ed3e16ad6a19be11f0efad6f1bef64f9ddabecaba7e4a0b",
        "MomentFunctions.R", "ecc71e512ff36a0be51fa14467e30286f98212017661fcf8ccf8bb937410d0e8");
    private static final Set<String> OPTIONS = Set.of("input","out","source","rscript","blocks","trait-intercept",
        "cross-intercept","n1","n2","overlap-intercept","sig-threshold","timeout-seconds");
    static final String HELP = """
        lcv original --input TSV[.gz] --out NEW [--source DIR --rscript FILE --blocks 100
          --trait-intercept estimated|fixed --cross-intercept estimated|fixed
          --n1 1 --n2 1 --overlap-intercept 0 --sig-threshold 2147483647 --timeout-seconds 86400]
        Supply aligned autosomal CHR BP SNP L2 Z1 Z2 with optional nonnegative WEIGHT, in genomic order.
        Default weights are 1/max(1,L2). Fixed trait intercepts are 1/n1 and 1/n2 in the input scale.
        Provide the original R directory with RunLCV.R and MomentFunctions.R from commit
        39950a8b9c67d812a5f7ec8a1df6951942cb258e of lukejoconnor/LCV. R needs base and stats.
        Inspect result.tsv, original.rds, runtime.tsv, caller.log and any WARNINGS.md.
        """;
    private LcvOriginal() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("LCV","original",options,out,err,
                (work,manifest,warnings)->fit(options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See lcv original --help.");return 2;
        }
    }
    private static void fit(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        int blocks=FollowupSupport.integer(o,"blocks",100,3,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var trait=intercept(o,"trait-intercept");var cross=intercept(o,"cross-intercept");
        double n1=positive(o,"n1",1),n2=positive(o,"n2",1),threshold=positive(o,"sig-threshold",Integer.MAX_VALUE);
        double overlap=FollowupSupport.number(o,"overlap-intercept",0);
        Path input=Path.of(FollowupSupport.required(o,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new NoSuchFileException("Restore --input with the harmonized SNP vectors");
        if (Files.size(input)==0) throw new IOException("Empty --input. Supply genome-wide signed GWAS summary statistics");
        if (trait.equals("estimated") && (o.containsKey("n1")||o.containsKey("n2")))
            warnings.add("WARNING. The original estimated trait intercepts ignore --n1 and --n2.");
        if (cross.equals("estimated") && o.containsKey("overlap-intercept"))
            warnings.add("WARNING. The original estimated cross-trait intercept ignores --overlap-intercept.");
        Path source=o.containsKey("source")?Path.of(o.get("source")).toAbsolutePath().normalize():
            Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","lcv",PIN,"R");
        for (var entry : HASHES.entrySet()) {
            Path file=source.resolve(entry.getKey());
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Provide "+entry.getKey()+" from lukejoconnor/LCV commit "+PIN+" in --source DIR");
            if (!FollowupSupport.hash(file).equals(entry.getValue())) throw new VariantScoreAnalysis.Unavailable("Source digest differs for "+entry.getKey()+". Restore the exact upstream bytes from commit "+PIN+" and retry with --source DIR");
        }
        String exe=o.getOrDefault("rscript","Rscript");
        if (o.containsKey("rscript")) {
            Path path=Path.of(exe).toAbsolutePath().normalize();
            if (!Files.isRegularFile(path)||!Files.isExecutable(path))
                throw new VariantScoreAnalysis.Unavailable("Install R and select an executable Rscript with --rscript FILE");
            exe=path.toString();
        }
        manifest.put("input_sha256",FollowupSupport.hash(input));manifest.put("upstream_commit",PIN);
        manifest.put("source_sha256",HASHES);manifest.put("blocks",blocks);
        manifest.put("trait_intercept",trait);manifest.put("cross_intercept",cross);
        manifest.put("n1",n1);manifest.put("n2",n2);manifest.put("overlap_intercept",overlap);manifest.put("sig_threshold",threshold);
        Path script=work.resolve("run.R"),log=work.getParent().resolve("caller.log");
        try (var in=LcvOriginal.class.getResourceAsStream("/org/jlinalg/lcv/run.R")) {
            if (in==null) throw new IOException("Reinstall the full OmicsMatic JAR containing the LCV driver");
            Files.copy(in,script);
        }
        var builder=new ProcessBuilder(exe,"--vanilla",script.toString(),source.toRealPath().toString(),input.toRealPath().toString(),
            work.toString(),Integer.toString(blocks),trait,cross,Double.toString(n1),Double.toString(n2),Double.toString(overlap),Double.toString(threshold));
        builder.redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("OPENBLAS_NUM_THREADS","1");builder.environment().put("OMP_NUM_THREADS","1");
        Process child;
        try {child=builder.start();}
        catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Install R and provide its Rscript with --rscript FILE");}
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original LCV exceeded --timeout-seconds. Increase the limit and inspect caller.log");
        } finally {
            if (child.isAlive()) {
                var tree=OwnedProcesses.descendants(child).toList();tree.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();for (var p:tree) if (p.isAlive()) p.onExit().get(10,TimeUnit.SECONDS);
            }
            Files.deleteIfExists(script);
        }
        Path notes=work.resolve("warnings.txt");
        if(Files.isRegularFile(notes)) for(String note:Files.readAllLines(notes)) if (!note.isBlank()) warnings.add("WARNING. "+note);
        if(child.exitValue()!=0) {
            var why=work.resolve("diagnosis.txt");
            throw new IOException(Files.isRegularFile(why)?Files.readString(why).strip():"Original LCV failed. Inspect caller.log");
        }
        for(String name:List.of("result.tsv","original.rds","runtime.tsv"))
            if(!Files.isRegularFile(work.resolve(name))||Files.size(work.resolve(name))==0)
                throw new IOException("Original LCV did not produce "+name+". Inspect caller.log");
        Files.deleteIfExists(notes);
    }
    private static String intercept(Map<String,String> o,String key) throws IOException {
        String value=o.getOrDefault(key,"estimated");
        if (!Set.of("estimated","fixed").contains(value)) throw new IOException("Choose estimated or fixed for --"+key);
        return value;
    }
    private static double positive(Map<String,String> o,String key,double fallback) throws IOException {
        double v=FollowupSupport.number(o,key,fallback);
        if (!(v>0)||!Double.isFinite(v)) throw new IOException("Supply a positive finite --"+key);
        return v;
    }
}
