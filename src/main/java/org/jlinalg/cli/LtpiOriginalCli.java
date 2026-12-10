/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the published LTPI 1.0 binary, quantitative and trait selection workflows. */
final class LtpiOriginalCli {
    static final String HELP = """
            ltpi binary-original --bin FILE --prevalence FILE --gencov FILE --out NEW
                [--nsample 50000] [--shrink G|E|B --shrink-target 1.5]
            ltpi quantitative-original --con FILE --gencov FILE --bout BINARY_OUTPUT/result --out NEW
            ltpi select-original --gencov FILE --pi TRAIT --out NEW [--Q 30] [--r2 0]
            Fit options: [--pi EXPECTED_TARGET] [--envcov FILE] [--rint] [--pick --Q 30 --r2 0]
            Runtime: [--source-dir DIR] [--python PATH] [--seed 0] [--timeout-seconds 14400]
            Covariances have a trait header and no row labels. Supply IID-keyed phenotype TSVs.
            Binary target is the first nonmissing prevalence trait; quantitative target is the first covariance column.
            result.ltpi_scores.gz, binary result.config_summary and ltpi_scores.tsv retain source scores.
            selected-traits.tsv reports actual ATSA selection including target-only outcomes. Read WARNINGS.md.
            """;
    private static final String SETUP = "Install the published LTPI 1.0 source and numerical dependencies with "
            + "tools/literature/ltpi/runtime_install.py; set --source-dir and --python (or LTPI_SOURCE_DIR and LTPI_PYTHON).";
    private static final Set<String> OPERATIONS = Set.of("binary-original","quantitative-original","select-original");
    private LtpiOriginalCli() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (!OPERATIONS.contains(op)) { err.println("Unknown original LTPI operation: "+op); return 2; }
        if (args.length==0 || args.length==1 && Set.of("--help","-h","help").contains(args[0])) { out.print(HELP); return 0; }
        try {
            var allowed=new HashSet<>(Set.of("out","source-dir","python","seed","timeout-seconds","gencov","pi","Q","r2"));
            if (op.equals("binary-original")) allowed.addAll(List.of("bin","prevalence","nsample","shrink","shrink-target"));
            if (op.equals("quantitative-original")) allowed.addAll(List.of("con","bout"));
            if (!op.equals("select-original")) allowed.addAll(List.of("envcov","pick","rint"));
            var expanded=new ArrayList<String>();
            for (int i=0;i<args.length;i++) {
                expanded.add(args[i]);
                if (Set.of("--pick","--rint").contains(args[i]) && (i+1==args.length || args[i+1].startsWith("--")))
                    expanded.add("true");
            }
            var options=FollowupSupport.options(expanded.toArray(String[]::new),allowed);
            return VariantScoreAnalysis.execute("ltpi",op,options,out,err,
                    (work,manifest,warnings)->execute(op,options,work,manifest,warnings));
        } catch (RuntimeException ex) { err.println("FAIL2. "+ex.getMessage()+". See ltpi "+op+" --help."); return 2; }
    }

    private static Path input(String value, String flag, Map<String,Object> manifest) throws IOException {
        Path file=Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new IOException("Missing --"+flag+" input "+file);
        manifest.put(flag+"_sha256",FollowupSupport.hash(file));
        return file;
    }

    private static void execute(String op, Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var flags=new ArrayList<String>();
        boolean pick=op.equals("select-original") || FollowupSupport.bool(opts,"pick",false);
        if (!pick && (opts.containsKey("Q") || opts.containsKey("r2"))) throw new IOException("--Q and --r2 require trait selection");
        flags.addAll(List.of("--gencov",input(FollowupSupport.required(opts,"gencov"),"gencov",manifest).toString()));
        if (op.equals("binary-original")) {
            for (String key : List.of("bin","prevalence"))
                flags.addAll(List.of("--"+key,input(FollowupSupport.required(opts,key),key,manifest).toString()));
            flags.addAll(List.of("--nsample",String.valueOf(FollowupSupport.integer(opts,"nsample",50000,1,Integer.MAX_VALUE))));
            if (opts.containsKey("shrink-target") && !opts.containsKey("shrink")) throw new IOException("--shrink-target requires --shrink");
            if (opts.containsKey("shrink")) {
                String shrink=opts.get("shrink");
                if (!Set.of("G","E","B").contains(shrink)) throw new IOException("Choose --shrink G, E or B");
                double target=FollowupSupport.number(opts,"shrink-target",1.5);
                if (target<=1) throw new IOException("--shrink-target must be greater than one");
                flags.addAll(List.of("--shrink",shrink,"--shrink_target",String.valueOf(target)));
            }
        } else if (op.equals("quantitative-original")) {
            flags.addAll(List.of("--con",input(FollowupSupport.required(opts,"con"),"con",manifest).toString()));
            Path prefix=Path.of(FollowupSupport.required(opts,"bout")).toAbsolutePath().normalize();
            for (String ext : List.of(".config_summary",".ltpi_scores.gz")) input(prefix+ext,"bout"+ext,manifest);
            flags.addAll(List.of("--bout",prefix.toString()));
        } else FollowupSupport.required(opts,"pi");
        if (opts.containsKey("envcov")) flags.addAll(List.of("--envcov",input(opts.get("envcov"),"envcov",manifest).toString()));
        if (pick) {
            flags.add("--pick");
            flags.addAll(List.of("--Q",String.valueOf(FollowupSupport.integer(opts,"Q",30,1,Integer.MAX_VALUE)),
                    "--r2",String.valueOf(FollowupSupport.number(opts,"r2",0))));
        }
        if (FollowupSupport.bool(opts,"rint",false)) flags.add("--rint");
        if (opts.containsKey("pi")) flags.addAll(List.of("--pi",FollowupSupport.required(opts,"pi")));
        int seed=FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",14400,1,604800);
        String source=opts.getOrDefault("source-dir",System.getenv("LTPI_SOURCE_DIR"));
        if (source==null || !Files.isRegularFile(Path.of(source).resolve("LTPI.py")))
            throw new VariantScoreAnalysis.Unavailable("LTPI.py is unavailable. "+SETUP);
        String python=FollowupSupport.executable(opts.getOrDefault("python",System.getenv().getOrDefault("LTPI_PYTHON","python3")));
        manifest.put("source","Zenodo 14531633, LTPI 1.0");
        manifest.put("seed",seed);
        Path stage=Files.createTempDirectory(work,".ltpi-");
        Path log=work.getParent().resolve("original.log");
        try {
            Path script=stage.resolve("original.py");
            try (var stream=LtpiOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/ltpi/original.py")) {
                if (stream==null) throw new IOException("Missing packaged LTPI driver. Restore the application JAR");
                Files.copy(stream,script);
            }
            var command=new ArrayList<>(List.of(python,"-I","-B",script.toString(),
                    Path.of(source).toAbsolutePath().normalize().toString(),work.toAbsolutePath().toString(),
                    op,String.valueOf(seed)));
            command.addAll(flags);
            var builder=new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            for (String key : List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS"))
                builder.environment().put(key,"1");
            Process process;
            try { process=builder.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot start Python. "+SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("LTPI timed out. Inspect original.log or raise --timeout-seconds");
            } finally {
                if (process.isAlive()) {
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                }
            }
            if (process.exitValue()!=0) {
                String detail;
                try (var lines=Files.lines(log)) {
                    detail=lines.filter(s->s.startsWith("LTPI analysis failed:") || s.startsWith("Unavailable original LTPI runtime:"))
                            .reduce((a,b)->b).orElse("Python exited with status "+process.exitValue()+". Inspect original.log");
                }
                if (process.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(detail+". "+SETUP);
                throw new IOException(detail+". Inspect original.log and the named input files");
            }
            var outputs=new ArrayList<>(List.of("settings.tsv","result.log"));
            if (!op.equals("select-original")) outputs.addAll(List.of("ltpi_scores.tsv","result.ltpi_scores.gz"));
            if (op.equals("binary-original")) outputs.add("result.config_summary");
            if (pick) outputs.add("selected-traits.tsv");
            for (String name : outputs) if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name))==0)
                throw new IOException("LTPI did not produce "+name+". Inspect original.log");
            if (Files.isRegularFile(work.resolve("source-warnings.txt")))
                warnings.addAll(Files.readAllLines(work.resolve("source-warnings.txt")));
        } finally { FollowupSupport.removeTree(stage); }
    }
}
