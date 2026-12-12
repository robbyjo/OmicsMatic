/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class SysviCli {
    private SysviCli() {}
    private static final String HELP = """
            sysvi fit --input NORMALIZED.h5ad --batch-key SYSTEM --out NEW_DIR [--python INTERPRETER]
              [--layer NAME] [--hvg-key BOOLEAN_VAR_COLUMN] [--epochs 200] [--seed 0]
              [--categorical-covariates KEY1,KEY2] [--continuous-covariates KEY1,KEY2]
              [--batch-size 128] [--latent-dim 15] [--hidden 256] [--layers 2] [--dropout 0.1]
              [--prior vamp|standard_normal] [--prior-components 5] [--pseudoinput-indices ROW1,ROW2,...]
              [--weight-batches true|false] [--cycle-weight 2] [--train-size 0.9] [--validation-every 1]
              [--accelerator cpu|gpu] [--threads 1] [--timeout-seconds N]
            sysvi embed --input NORMALIZED.h5ad --model FIT_DIR/model --out NEW_DIR [--reference TRAIN.h5ad]
              [--python INTERPRETER] [--batch-size 128] [--seed 0] [--threads 1] [--accelerator cpu|gpu]
            sysvi encode --input NORMALIZED.h5ad --model FIT_DIR/encoder.h5 --out NEW_DIR
            Use one row per cell and one column per gene. Supply normalized gene expression and select
            the study's highly variable genes with --hvg-key or before this command. Training and embed
            call the original scvi.external.SysVI; encode runs its exported posterior mean in Java.
            LATENT output is latent.tsv with cell identifiers from the H5AD. Use models from a trusted
            fit. For an inference cohort with different cells, supply the original training H5AD via
            --reference. See WARNINGS.md on exits 2 (invalid input or execution failure) and 3
            (missing input, runtime or requested device).
            """;
    private static final Set<String> COMMON = Set.of("input","out","python","batch-size","threads","seed","accelerator","timeout-seconds");
    private static final Set<String> FIT = Set.of("batch-key","layer","hvg-key","epochs","categorical-covariates","continuous-covariates",
            "latent-dim","hidden","layers","dropout","prior","prior-components","pseudoinput-indices","weight-batches",
            "cycle-weight","train-size","validation-every");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("encode")) return SysviEncode.run(args, out, err);
        if (args.length == 0 || Arrays.stream(args).anyMatch(x -> x.equals("-h") || x.equals("--help"))) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean fit = args[0].equals("fit");
            if (!fit && !args[0].equals("embed")) throw new IllegalArgumentException("Choose fit, embed or encode");
            Set<String> keys = new HashSet<>(COMMON);
            keys.addAll(fit ? FIT : Set.of("reference", "model"));
            Map<String,String> opt = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("sysvi", args[0], opt, out, err,
                    (dir, manifest, warnings) -> execute(args[0], opt, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See sysvi --help.");
            return 2;
        }
    }

    private static void execute(String operation, Map<String,String> opt, Path dir,
                                Map<String,Object> manifest, List<String> warnings) throws Exception {
        var paths = new LinkedHashMap<String,Path>();
        for (String key : List.of("input","reference")) {
            if (!key.equals("input") && !opt.containsKey(key)) continue;
            Path file = Path.of(FollowupSupport.required(opt, key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply a readable --" + key + " H5AD at " + file);
            paths.put(key, file);
            manifest.put(key + "_sha256", FollowupSupport.hash(file));
        }
        if (operation.equals("embed")) {
            Path model = Path.of(FollowupSupport.required(opt, "model")).toAbsolutePath().normalize();
            for (String member : List.of("model.pt", "sysvi.json", "features.tsv")) {
                if (!Files.isRegularFile(model.resolve(member))) {
                    throw new VariantScoreAnalysis.Unavailable("Restore the complete trusted fit model directory. Missing " + member + " in " + model);
                }
                manifest.put("model_" + member.replace('.', '_') + "_sha256", FollowupSupport.hash(model.resolve(member)));
            }
            paths.put("model", model);
        } else FollowupSupport.required(opt, "batch-key");
        String python = FollowupSupport.executable(opt.getOrDefault("python", System.getenv().getOrDefault("SYSVI_PYTHON", "python3")));
        int timeout = FollowupSupport.integer(opt,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path root = dir.getParent();
        Path scratch = Files.createTempDirectory(root,".sysvi-worker-");
        Path log = root.resolve("sysvi.log");
        try {
            for (String name : List.of("sysvi_run.py", "sysvi_export.py")) {
                try (var resource = SysviCli.class.getResourceAsStream("/org/jlinalg/omics/" + name)) {
                    if (resource == null) throw new IOException("Runtime resource missing from the JAR: " + name);
                    Files.copy(resource, scratch.resolve(name));
                }
            }
            var cmd = new ArrayList<>(List.of(python,"-B",scratch.resolve("sysvi_run.py").toString(),operation,"--out",dir.toString()));
            for (var e : opt.entrySet()) {
                if (Set.of("out","python","timeout-seconds").contains(e.getKey())) continue;
                cmd.add("--" + e.getKey());
                cmd.add(paths.containsKey(e.getKey()) ? paths.get(e.getKey()).toString() : e.getValue());
            }
            var builder = new ProcessBuilder(cmd).directory(scratch.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().put("PYTHONNOUSERSITE","1");
            builder.environment().put("PYTHONDONTWRITEBYTECODE","1");
            builder.environment().put("MPLCONFIGDIR",scratch.resolve("matplotlib").toString());
            builder.environment().put("NUMBA_CACHE_DIR",scratch.resolve("numba").toString());
            Process child;
            try {
                child = builder.start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Set --python or SYSVI_PYTHON to an interpreter with scvi-tools and SysVI installed. " + ex.getMessage());
            }
            try {
                if (!child.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("SysVI timed out. Inspect sysvi.log and increase --timeout-seconds or use a faster device");
            } finally {
                if (child.isAlive()) {
                    child.descendants().forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly();
                    child.waitFor();
                }
            }
            String diag = Files.exists(scratch.resolve("diagnostic.txt")) ? Files.readString(scratch.resolve("diagnostic.txt")).strip() : "See sysvi.log";
            if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(diag);
            if (child.exitValue() != 0) throw new IOException(diag);
            for (String file : List.of("latent.tsv","run.json")) {
                if (!Files.isRegularFile(dir.resolve(file)) || Files.size(dir.resolve(file)) == 0) throw new IOException("Missing SysVI product " + file);
            }
            if (Files.isRegularFile(scratch.resolve("warnings.txt"))) warnings.addAll(Files.readAllLines(scratch.resolve("warnings.txt")));
            manifest.put("engine","scvi.external.SysVI");
            manifest.put("operation_summary","run.json");
            manifest.put("latent_sha256",FollowupSupport.hash(dir.resolve("latent.tsv")));
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
}
