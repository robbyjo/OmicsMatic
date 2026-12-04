/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.jlinalg.genetics.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class CauseMrCli {
    static final String HELP = """
        cause-mr (--exposure GWAS.tsv --outcome GWAS.tsv | --merged DATA.tsv[.gz]|DATA.rds)
                 (--variants PRUNED_IDS.txt | --ld-reference BED_PREFIX --ld-r2 R2 --ld-kb KB)
                 [--direction forward|reverse] [--p-threshold 0.001] [--q-beta 2,10,100]
                 [--nuisance-variants IDS.txt | --nuisance-count 1000000] [--seed 100]
                 [--rscript PATH] [--r-library DIR] [--timeout-minutes 240] --out NEW_DIR
        cause-mr --replay COMPARISONS.tsv --out NEW_DIR
        Trait inputs use snp, beta_hat, se, A1, A2. Merged data use snp, beta_hat_1,
        seb1, beta_hat_2, seb2 with effects on the same allele. ID lists use one SNP per
        line, no header. Use direction-specific LD-independent IDs or a matched BED panel.
        Native replay accepts id, model1, model2 and z or delta_elpd and se_delta_elpd.
        """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var o = options(args, Set.of("merged","exposure","outcome","variants","ld-reference","ld-r2","ld-kb","direction",
                    "p-threshold","q-beta","nuisance-variants","nuisance-count","seed","rscript","r-library","timeout-minutes","out","replay"));
            int[] status = {0};
            externalTransaction(o,"cause-mr",(dir,manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work")), results = Files.createDirectory(work.resolve("results"));
                try {
                    Map<Path,String> hashes = new LinkedHashMap<>();
                    if (o.containsKey("replay")) {
                        require(o.keySet().equals(Set.of("replay","out")), "Replay accepts only --replay and --out");
                        CauseTables.replay(input(o,"replay",hashes),results.resolve("comparisons.tsv"),null);
                    } else {
                        fit(o,work,dir,hashes,err);
                        CauseTables.replay(results.resolve("elpd.tsv"),results.resolve("comparisons.tsv"),results.resolve("variants.tsv"));
                    }
                    RegenieRuntime.verify(hashes);
                    try (var writer = Files.newBufferedWriter(results.resolve("inputs.tsv"))) {
                        writer.write("sha256\tpath\n");
                        for (var e : hashes.entrySet()) row(writer,new String[]{e.getValue(),e.getKey().toString()});
                    }
                    Files.move(results,dir.resolve("results"));
                    manifest.put("results_admitted",true);
                } catch (Exception failure) {
                    status[0] = failure instanceof MissingRuntime ? 3 : 2;
                    String message = (status[0]==3 ? "SKIPPED. " : "ERROR. ") + failure.getMessage();
                    String action = status[0]==3 ? "Install CAUSE 1.2.0 with loo 2.4.1 and supply --rscript or --r-library. Native table replay remains available."
                            : "Inspect the input columns, variant lists, model orientation and retained stage logs. Retry in a new output directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n"+action+"\n"); err.println(message+"\n"+action);
                    manifest.put("results_admitted",false);
                } finally {
                    try (var paths = Files.walk(work)) {
                        for (var p : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            if (status[0]==0) out.println("CAUSE results written to "+o.get("out"));
            return status[0];
        } catch (Exception ex) { err.println("ERROR. "+ex.getMessage()+"\nSee cause-mr --help."); return 2; }
    }

    private static void fit(Map<String,String> o, Path work, Path dir, Map<Path,String> hashes, PrintStream err) throws Exception {
        require(o.containsKey("exposure")==o.containsKey("outcome") && o.containsKey("merged")!=o.containsKey("exposure"),
                "Supply --merged or both --exposure and --outcome");
        require(o.containsKey("variants")!=o.containsKey("ld-reference"),"Supply --variants or --ld-reference");
        boolean clump = o.containsKey("ld-reference");
        require(clump==o.containsKey("ld-kb") && clump==o.containsKey("ld-r2"),"Clumping needs --ld-reference, --ld-kb and --ld-r2 together");
        require(!(o.containsKey("nuisance-variants") && o.containsKey("nuisance-count")),"Choose one source of nuisance variants");
        require(Set.of("forward","reverse").contains(o.getOrDefault("direction","forward")),"Invalid direction");
        double p = number(o,"p-threshold",0.001);
        require(p>0 && p<=1,"--p-threshold must be in (0,1]");
        integer(o,"nuisance-count",1000000,1,Integer.MAX_VALUE); integer(o,"seed",100,0,Integer.MAX_VALUE);
        Set<Double> priors = new HashSet<>();
        for (String s : o.getOrDefault("q-beta","10").split(",",-1)) {
            double b = Double.parseDouble(s); require(Double.isFinite(b) && b>0 && priors.add(b),"Expected distinct positive q-beta values");
        }
        LdClumpOptions ld = clump ? new LdClumpOptions(integer(o,"ld-kb",10000,1,Integer.MAX_VALUE),number(o,"ld-r2",0.01),p) : null;
        Map<String,String> config = new LinkedHashMap<>(o);
        for (String k : List.of("exposure","outcome","merged","variants","nuisance-variants"))
            if (o.containsKey(k)) config.put(k,input(o,k,hashes).toString());
        Path prefix = clump ? Path.of(required(o,"ld-reference")).toAbsolutePath().normalize() : null;
        if (clump) for (String ext : List.of(".bed",".bim",".fam")) {
            Path file = Path.of(prefix+ext).toRealPath(); hashes.put(file,hash(file));
        }
        Path script = work.resolve("cause.R");
        try (var in = CauseMrCli.class.getResourceAsStream("/org/jlinalg/omics/cause-mr.R")) {
            require(in!=null,"Packaged CAUSE driver missing"); Files.copy(in,script);
        }
        execute("prepare",config,work,dir,err);
        if (clump) clump(prefix,work,ld,err,dir);
        execute("fit",config,work,dir,err);
    }

    private static void clump(Path prefix, Path work, LdClumpOptions options, PrintStream err, Path dir) throws IOException {
        List<LdClumpCandidate> candidates = new ArrayList<>();
        try (var reader=Files.newBufferedReader(work.resolve("candidates.tsv"))) {
            require("snp\tp".equals(reader.readLine()),"Missing exposure P values");
            String line;
            while ((line=reader.readLine())!=null) {
                String[] f=line.split("\t",-1);
                require(f.length==2,"Malformed clump candidate");
                candidates.add(new LdClumpCandidate(f[0],Double.parseDouble(f[1]),"exposure"));
            }
        }
        var clumped=PlinkBedLdClumper.clump(prefix,candidates,options);
        Files.write(work.resolve("clumped.txt"),clumped.retained().stream().map(LdClumpCandidate::variantId).toList());
        try (var w=Files.newBufferedWriter(work.resolve("results/clump-exclusions.tsv"))) {
            w.write("snp\treason\tindex_snp\tr2\n");
            for (var e : clumped.exclusions()) row(w,new String[]{e.candidate().variantId(),e.reason().toString(),
                    Objects.toString(e.indexVariantId(),"NA"),Double.isFinite(e.rSquared())?Double.toString(e.rSquared()):"NA"});
        }
        if (!clumped.exclusions().isEmpty()) {
            String msg="LD clumping excluded "+clumped.exclusions().size()+" candidates. Review their reasons in clump-exclusions.tsv.";
            err.println("WARNING. "+msg); Files.writeString(dir.resolve("WARNINGS.md"),msg+"\n",StandardOpenOption.CREATE,StandardOpenOption.APPEND);
        }
    }

    private static void execute(String stage, Map<String,String> config, Path work, Path dir, PrintStream err) throws Exception {
        int timeout = integer(config,"timeout-minutes",240,1,10080);
        List<String> command = new ArrayList<>(List.of(executable(config.getOrDefault("rscript","Rscript")),"--vanilla",
                work.resolve("cause.R").toString(),stage,work.toString()));
        config.forEach((k,v)-> {command.add(k);command.add(v);});
        var pb = new ProcessBuilder(command);
        pb.environment().put("OPENBLAS_NUM_THREADS","1"); pb.environment().put("OMP_NUM_THREADS","1"); pb.environment().put("RCPP_PARALLEL_NUM_THREADS","1");
        Path log=dir.resolve(stage+".stderr.log");
        pb.redirectError(log.toFile()); pb.redirectOutput(dir.resolve(stage+".stdout.log").toFile());
        Process proc;
        try { proc=pb.start(); } catch (IOException ex) { throw new MissingRuntime("Could not launch Rscript. "+ex.getMessage()); }
        try {
            require(proc.waitFor(timeout,TimeUnit.MINUTES),"CAUSE "+stage+" timed out. Check the stage logs and --timeout-minutes");
            if (proc.exitValue()==3) throw new MissingRuntime("The CAUSE 1.2.0 / loo 2.4.1 runtime is unavailable. See "+log.getFileName());
            require(proc.exitValue()==0,"CAUSE "+stage+" failed. See "+log.getFileName());
        } finally {
            if (proc.isAlive()) {proc.destroyForcibly();proc.waitFor();}
        }
        try (var lines=Files.lines(log)) {
            for (String warning : lines.filter(s->s.startsWith("CAUSE WARNING:")).distinct().toList()) {
                err.println(warning); Files.writeString(dir.resolve("WARNINGS.md"),warning+"\n",StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            }
        }
    }

    private static Path input(Map<String,String> o,String k,Map<Path,String> hashes) throws IOException {
        Path f=Path.of(required(o,k)).toRealPath(); hashes.put(f,hash(f)); return f;
    }
    private static void require(boolean test,String message) throws IOException {if (!test) throw new IOException(message);}
    private static final class MissingRuntime extends IOException {
        private static final long serialVersionUID=1L;
        MissingRuntime(String message) {super(message);}
    }
    private CauseMrCli() {}
}
