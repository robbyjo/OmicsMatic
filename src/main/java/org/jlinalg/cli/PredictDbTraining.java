/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** Runs the original GTEx v7 training implementation with TSS-centered protein-coding windows. */
final class PredictDbTraining {
    private static final String SOURCE_HASH="feff22265fd7bdd286ecdd9d1b715595cbfa5978f82e5789a3e901d571b41ec1";
    private static final List<String> INPUTS=List.of("variants","genes","genotypes","expression","covariates");
    private PredictDbTraining() {}

    static int run(String[] args,PrintStream out,PrintStream err) throws Exception {
        var o=options(args,Set.of("method","genotypes","expression","covariates","genes","variants","chromosome","seed",
                "training-script","rscript","out","timeout-minutes"));
        int chr=integer(o,"chromosome",0,1,22);
        required(o,"seed");
        int seed=integer(o,"seed",0,0,Integer.MAX_VALUE);
        int minutes=integer(o,"timeout-minutes",180,1,10080);
        var paths=new ArrayList<Path>();
        for (String key : INPUTS) paths.add(Path.of(required(o,key)).toRealPath());
        Path source=Path.of(o.getOrDefault("training-script",Path.of(System.getProperty("user.home"),".local","opt",
                "omicsmatic","predictdb","54dad648","gtex_v7_nested_cv_elnet.R").toString())).toAbsolutePath().normalize();
        int[] status={0};
        externalTransaction(o,"predictdb",(dir,manifest) -> {
            Path temp=Files.createTempDirectory(dir,"training-");
            var hashes=new LinkedHashMap<String,String>();
            try {
                for (Path p : paths) hashes.put(p.toString(),hash(p));
                if (!Files.isRegularFile(source)) throw new Missing("Install the pinned PredictDB v7 training script and select it with --training-script. See docs/predictdb.md.");
                if (!hash(source).equals(SOURCE_HASH)) throw new IOException("Unexpected PredictDB training script. Use the pinned original in docs/predictdb.md.");
                hashes.put(source.toString(),SOURCE_HASH);
                Path bridge=temp.resolve("train.R"),upstream=temp.resolve("upstream.R");
                Files.copy(source,upstream);
                if (!hash(upstream).equals(SOURCE_HASH)) throw new IOException("Training source changed during capture.");
                try (var in=PredictDbTraining.class.getResourceAsStream("predictdb-train.R")) {
                    if (in==null) throw new IOException("Packaged PredictDB bridge missing.");
                    Files.copy(in,bridge);
                }
                var cmd=new ArrayList<>(List.of(executable(o.getOrDefault("rscript","Rscript")),"--vanilla",bridge.toString(),upstream.toString()));
                for (var p : paths) cmd.add(p.toString());
                cmd.add(Integer.toString(chr));cmd.add(Integer.toString(seed));
                var builder=new ProcessBuilder(cmd).directory(temp.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("training.log").toFile());
                builder.environment().put("OPENBLAS_NUM_THREADS","1");
                Process process;
                try {process=builder.start();}
                catch (IOException e) {throw new Missing("Rscript could not start. Install R and the packages in docs/predictdb.md, or select --rscript.");}
                try {
                    if (!process.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("Training timed out. Check training.log or increase --timeout-minutes.");
                    if (process.exitValue()==3) throw new Missing("Install the R packages listed in training.log and retry.");
                    if (process.exitValue()!=0) throw new IOException("PredictDB training failed. Check training.log for the input or runtime error.");
                } finally {if (process.isAlive()) {process.destroyForcibly();process.waitFor();}}
                Path produced=temp.resolve("results");
                for (String f : List.of("models.tsv","weights.tsv","covariances.txt","decisions.tsv","model.db","training.tsv","runtime.tsv"))
                    if (!Files.isRegularFile(produced.resolve(f)) || Files.size(produced.resolve(f))==0) throw new IOException("Missing training result "+f);
                for (var e : hashes.entrySet()) if (!hash(Path.of(e.getKey())).equals(e.getValue())) throw new IOException("Source changed during training: "+e.getKey());
                Path notices=temp.resolve("training-warnings.txt");
                boolean warned=Files.isRegularFile(notices);
                if (warned) {
                    String warning=Files.readString(notices).strip();
                    Files.writeString(dir.resolve("WARNINGS.md"),"WARNING. "+warning+"\n");err.println("WARNING. "+warning);
                }
                Files.move(produced,dir.resolve("results"));
                manifest.put("analysis_status",warned?"completed-with-warnings":"completed");
            } catch (Exception e) {
                status[0]=e instanceof Missing ? 3 : 2;
                PredictDbCli.report(dir,manifest,err,status[0]==3?"skipped":"failed",e.getMessage());
            } finally {remove(temp);}
            manifest.put("source_sha256",hashes);
        });
        if (status[0]==0) out.println("Wrote PredictDB training metrics, filtered weights database and covariance tables.");
        return status[0];
    }
    static void remove(Path directory) throws IOException {
        try(var files=Files.walk(directory)) {for (var f : files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);}
    }
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) {super(message);}
    }
}
