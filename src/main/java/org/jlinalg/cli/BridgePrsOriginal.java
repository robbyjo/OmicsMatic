/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.TimeUnit;

/** Executes the authors' publication-era full two-population BridgePRS driver. */
final class BridgePrsOriginal {
    private static final String NOVEMBER_COMMIT = "e441bccdc5b831b9e32796933ade05acd3c55e99";
    private static final Map<String,String> NOVEMBER_SOURCES = Map.of(
            "src/Bash/BridgePRS.sh", "02b42cf18506336c0bfbb80a30be9c53c275f36aed594dfec5a6ea26eb6f68d2",
            "src/Rscripts/est_beta_bychr.R", "fad25d36780a8a813d85b5f623b8faf5c97ba584e4ecc91f4b1242c3be5d5fbb",
            "src/Rscripts/est_beta_InformPrior_bychr.R", "bc7093cb9037f9e0201d00c499042725fff14f61b6aa2846aeb07f6fe6bfca76",
            "src/Rscripts/predict_bychr.R", "de9a72257ba06f8ddacafae381bb83d882278eee0e4f7150fc4de8bc515adb12",
            "src/Rscripts/pred_combine_en.R", "9de5558fe2b45c83e2a70586c165ced90915d645d1bea9649139c14966760923",
            "src/Rscripts/functions.R", "58282791bd64bd0a06f318fc585595e3059ce5f97acac11105d85e667f8a7b2f");
    record Release(String label, String commit, String directory, Map<String,String> hashes, String scoreHeader) {}
    static Release release(String label) throws IOException {
        if ("2023-11-13".equals(label))
            return new Release(label, NOVEMBER_COMMIT, "e441bccd", NOVEMBER_SOURCES, "--- pheno Stage1 Stage2 Stages1+2 Weighted");
        if (!"0.1".equals(label)) throw new IOException("--release must be 0.1 or 2023-11-13");
        var hashes = new LinkedHashMap<>(NOVEMBER_SOURCES);
        hashes.put("src/Bash/BridgePRS.sh", "030cbba36ff391c7757fdcb23da9c1103b0754e04d831de3f73ded1cb849a2b2");
        hashes.put("src/Rscripts/est_beta_bychr.R", "1da8a6352727420281f6a38a095d208ce1b183b9da1920ce14a01e147650e6b2");
        hashes.put("src/Rscripts/pred_combine_en.R", "aac7931a5737dd191955f325f213fbefff37c2b4dfad7e95444a23431be2ea64");
        return new Release(label, "fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b", "0.1", Map.copyOf(hashes),
                "--- pheno prs.Stage1 prs.Stage2 prs.Stages1+2 prs.weighted");
    }
    private static final Map<String,String> COLUMNS = Map.of("snp","snpID", "p","p", "beta","beta", "effect-allele","allele1",
            "other-allele","allele0", "sample-size","n", "se","se", "frequency","frq");
    private static final Map<String,String> DEFAULTS = Map.of("snp","ID","p","P","beta","BETA","effect-allele","ALT",
            "other-allele","REF", "sample-size","OBS_CT","se","SE","frequency","A1_FREQ");
    private static final String DEPENDENCIES = """
            p <- c("BEDMatrix","MASS","parallel","data.table","optparse","boot","glmnet","doMC")
            missing <- p[!vapply(p, requireNamespace, logical(1), quietly=TRUE)]
            if(length(missing)) {
              writeLines(paste(missing, collapse=", "), "missing-r-packages.txt")
              quit(status=3L)
            }
            for (name in p) cat(name, as.character(packageVersion(name)), "\\n")
            cat(R.version.string, "\\n")
            """;
    private static final String SEEDED_R = """
            set.seed(as.integer(Sys.getenv("OMICSMATIC_BRIDGEPRS_SEED")))
            source(Sys.getenv("OMICSMATIC_BRIDGEPRS_SCRIPT"), local=.GlobalEnv)
            """;
    private static final String R_LAUNCHER = """
            #!/bin/sh
            [ "$1" = "--vanilla" ] && [ "$3" = "--fpath" ] || exit 2
            case "${2##*/}" in
              est_beta_bychr.R|predict_bychr.R|est_beta_InformPrior_bychr.R|pred_combine_en.R) ;;
              *) exit 2 ;;
            esac
            OMICSMATIC_BRIDGEPRS_SCRIPT=engine/src/Rscripts/${2##*/}
            export OMICSMATIC_BRIDGEPRS_SCRIPT
            shift 4
            if [ -n "${OMICSMATIC_BRIDGEPRS_SEED:-}" ]; then
              exec "$OMICSMATIC_BRIDGEPRS_R" --vanilla controls/seed.R --fpath engine/src/Rscripts/functions.R "$@"
            fi
            exec "$OMICSMATIC_BRIDGEPRS_R" --vanilla "$OMICSMATIC_BRIDGEPRS_SCRIPT" --fpath engine/src/Rscripts/functions.R "$@"
            """;
    private BridgePrsOriginal() {}

    static void run(Map<String,String> opts, Path stage, Map<String,Object> result, List<String> warnings) throws Exception {
        Release release=release(opts.getOrDefault("release","0.1"));
        if (!System.getProperty("os.name").toLowerCase(java.util.Locale.ROOT).contains("linux"))
            throw new NoSuchFileException("Use a Linux host with Bash, PLINK 1.9, Rscript and the authors' BridgePRS runtime");
        Path cfg = Path.of(FollowupSupport.required(opts,"populations")).toAbsolutePath().normalize();
        List<BridgePrsInputs.Population> populations = BridgePrsInputs.populations(cfg);
        Path runtime = Path.of(opts.getOrDefault("runtime-dir", Path.of(System.getProperty("user.home"),
                ".local","opt","omicsmatic","bridgeprs",release.directory()).toString())).toAbsolutePath().normalize();
        for (var entry : release.hashes().entrySet()) {
            Path src = BridgePrsInputs.regular(runtime.resolve(entry.getKey()));
            if (!FollowupSupport.hash(src).equals(entry.getValue()))
                throw new IOException("BridgePRS source differs from " + release.commit() + ": " + src);
        }
        Path plink = executable(opts.getOrDefault("plink", Files.isExecutable(runtime.resolve("bin/plink"))
                ? runtime.resolve("bin/plink").toString() : "plink"));
        Path rscript = executable(opts.getOrDefault("rscript","Rscript"));
        Path bash = executable("bash");
        Path controls = Files.createDirectory(stage.resolve("controls"));
        Files.createSymbolicLink(stage.resolve("engine"), runtime);
        Files.createSymbolicLink(controls.resolve("plink"), plink);
        Map<String,String> env = new LinkedHashMap<>();
        env.put("PATH", controls.toAbsolutePath() + File.pathSeparator + System.getenv().getOrDefault("PATH",""));
        if (opts.containsKey("r-library") || Files.isDirectory(runtime.resolve("Rlib"))) {
            Path lib = opts.containsKey("r-library") ? Path.of(opts.get("r-library")).toAbsolutePath().normalize() : runtime.resolve("Rlib");
            if (!Files.isDirectory(lib)) throw new NoSuchFileException("R package library " + lib);
            env.put("R_LIBS_USER", lib.toString());
        }
        Path launcher = Files.writeString(controls.resolve("Rscript"), R_LAUNCHER);
        if (!launcher.toFile().setExecutable(true,true)) throw new IOException("Cannot enable BridgePRS R launcher");
        env.put("OMICSMATIC_BRIDGEPRS_R", rscript.toString());
        env.put("OMICSMATIC_BRIDGEPRS_SEED","");
        if (opts.containsKey("seed")) {
            int seed = FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE);
            Files.writeString(controls.resolve("seed.R"), SEEDED_R);
            for (String key:List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")) env.put(key,"1");
            env.put("OMICSMATIC_BRIDGEPRS_SEED", Integer.toString(seed));
            result.put("r_seed_before_each_stage",seed);
        }
        int timeout = FollowupSupport.integer(opts,"timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        int r = process(List.of(rscript.toString(),"--vanilla","-e",DEPENDENCIES),stage,env,"r-runtime.log",Math.min(timeout,120));
        if (r==3 && Files.isRegularFile(stage.resolve("missing-r-packages.txt")))
            throw new NoSuchFileException("Install the R packages " + Files.readString(stage.resolve("missing-r-packages.txt")).strip()
                    + " and select their library with --r-library");
        if (r!=0) throw new IOException("Original R environment check exited " + r + "; inspect r-runtime.log");
        if (process(List.of(plink.toString(),"--version"),stage,env,"plink-version.log",Math.min(timeout,60))!=0
                || !Files.readString(stage.resolve("plink-version.log")).contains("PLINK v1.9"))
            throw new IOException("The clumping step requires PLINK 1.9; check --plink and plink-version.log");

        boolean splitLd = BridgePrsInputs.split(opts,"ld-layout"), splitTarget=BridgePrsInputs.split(opts,"genotype-layout");
        String suffix=BridgePrsInputs.suffix(opts);
        var inputs = new BridgePrsInputs.Stage(stage);
        var command = new ArrayList<>(List.of(bash.toString(),"engine/src/Bash/BridgePRS.sh"));
        if (release.label().equals("2023-11-13")) command.add("engine/src/Rscripts");
        command.addAll(List.of("--outdir","original","--by_chr",splitLd ? "1":"0","--by_chr_ld",splitLd ? "1":"0",
                "--by_chr_target",splitTarget || splitLd ? "1":"0","--by_chr_sumstats",suffix));
        for (int i=0;i<populations.size();i++) inputs.append(command,populations.get(i),i+1,suffix,splitLd,splitTarget);
        int cores=FollowupSupport.integer(opts,"cores",1,1,Integer.MAX_VALUE);
        double fst=FollowupSupport.number(opts,"fst",.15);
        if (fst<0 || fst>1) throw new IOException("--fst must be between zero and one");
        String phenotype=BridgePrsInputs.token(FollowupSupport.required(opts,"phenotype"),"phenotype column");
        String trait=opts.getOrDefault("trait","continuous");
        if (!List.of("continuous","binary").contains(trait)) throw new IOException("--trait must be continuous or binary");
        command.addAll(List.of("--n_cores",Integer.toString(cores),"--fst",Double.toString(fst),"--pheno_name",phenotype,
                "--binary",trait.equals("binary") ? "1":"0","--strand_check",FollowupSupport.bool(opts,"strand-check",true) ? "1":"0"));
        if (opts.containsKey("covariates")) {
            String cov=opts.get("covariates");
            for (String name:cov.split(",",-1)) BridgePrsInputs.token(name,"covariate column");
            command.addAll(List.of("--cov_names",cov));
        }
        for (String k:List.of("snp","p","beta","effect-allele","other-allele","sample-size","se","frequency")) {
            String val=BridgePrsInputs.token(opts.getOrDefault(k+"-column",DEFAULTS.get(k)),k+" column");
            command.addAll(List.of("--sumstats_"+COLUMNS.get(k),val));
        }
        if (opts.containsKey("thinned-snplist") != opts.containsKey("max-locus-snps"))
            throw new IOException("--thinned-snplist and --max-locus-snps must be supplied together");
        if (opts.containsKey("thinned-snplist")) {
            String alias=inputs.link("inputs/thinned", Path.of(opts.get("thinned-snplist")));
            command.addAll(List.of("--thinned_snplist",alias,"--n_max_locus",
                    Integer.toString(FollowupSupport.integer(opts,"max-locus-snps",1,1,Integer.MAX_VALUE))));
        }
        result.put("release",release.label()); result.put("source_commit",release.commit()); result.put("source_sha256",release.hashes());
        result.put("plink_sha256",FollowupSupport.hash(plink)); result.put("population_manifest_sha256",FollowupSupport.hash(cfg));
        result.put("input_files",inputs.inputs); result.put("command",command);
        int exit=process(command,stage,env,"runtime.log",timeout);
        result.put("upstream_exit",exit);
        if (exit!=0) throw new IOException("BridgePRS driver exited "+exit+"; inspect runtime.log");
        BridgePrsResults.inspect(stage,populations,release,result,warnings);
    }

    static Path executable(String name) throws IOException {
        if (name.contains("/") || name.contains("\\")) {
            Path path=Path.of(name).toAbsolutePath().normalize();
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
        } else {
            for (String dir:System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
                Path path=Path.of(dir,name).toAbsolutePath().normalize();
                if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
            }
        }
        throw new NoSuchFileException("Executable " + name + " was unavailable");
    }

    private static int process(List<String> args, Path stage, Map<String,String> env, String log, int timeout)
            throws Exception {
        ProcessBuilder builder=new ProcessBuilder(args).directory(stage.toFile()).redirectErrorStream(true)
                .redirectOutput(stage.resolve(log).toFile());
        builder.environment().putAll(env);
        Process child=builder.start();
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out after "+timeout+" seconds; inspect "+log);
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                var descendants=OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for (var descendant:descendants) if (descendant.isAlive()) descendant.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
