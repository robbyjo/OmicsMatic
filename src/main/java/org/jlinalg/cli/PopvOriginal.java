/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the published popV 0.2.2 preprocessing and ensemble. */
final class PopvOriginal {
    static final String HELP = """
        popv original --reference REF.h5ad --query QUERY.h5ad --reference-label COLUMN --out NEW
          [--reference-batch COLUMN --query-batch COLUMN --query-layer NAME --mode retrain|inference|fast
           --methods knn_on_scvi,svm,rf --trained-models DIR --ontology DIR --hvg N --cells-per-label N
           --epochs N --onclass-epochs N --embedding false --cores 1 --seed 0 --python EXEC --timeout-seconds 86400]
          Supply raw counts with unique cell and gene names. Fast needs only --query and a trusted
          --trained-models directory. Inference also needs a reference, scVI, scANVI and OnClass.
          Omit --methods for the release ensemble. --ontology needs cl.obo, cl.ontology and
          cl.ontology.nlp.emb plus OnClass. Read predictions.tsv, methods.tsv, query-status.tsv and
          WARNINGS.md. Retraining writes models/. Use --hvg 0 to retain all overlapping genes.
        """;
    private static final Set<String> OPTIONS=Set.of("reference","query","out","reference-label","reference-batch",
        "query-batch","query-layer","mode","methods","trained-models","ontology","hvg","cells-per-label",
        "epochs","onclass-epochs","embedding","cores","seed","python","timeout-seconds");
    private static final Set<String> METHODS=Set.of("knn_on_bbknn","knn_on_scanorama","knn_on_scvi",
        "scanvi","svm","rf","onclass","celltypist");
    private PopvOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) {out.print(HELP);return 0;}
        try {
            if (!op.equals("original")) throw new IllegalArgumentException("Use popv original");
            var o=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("popV",op,o,out,err,(work,manifest,warnings)->analyze(o,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See popv original --help.");return 2;
        }
    }

    static Map<String,String> settings(Map<String,String> o) {
        var p=new LinkedHashMap<String,String>();
        String mode=o.getOrDefault("mode","retrain");
        if (!Set.of("retrain","inference","fast").contains(mode)) throw new IllegalArgumentException("Choose retrain, inference or fast");
        p.put("mode",mode);
        if (mode.equals("retrain") && o.containsKey("trained-models"))
            throw new IllegalArgumentException("Retrain writes new models under --out. Use --trained-models with fast or inference");
        if (!mode.equals("retrain") && o.containsKey("hvg")) throw new IllegalArgumentException("Fast and inference use the trained gene order. Omit --hvg");
        if (o.containsKey("methods")) {
            var methods=new LinkedHashSet<String>();
            for (String raw:o.get("methods").split(",",-1)) {
                String name=raw.strip();
                if (!METHODS.contains(name) || !methods.add(name)) throw new IllegalArgumentException("Use distinct release method names. See --help");
                if (mode.equals("fast") && Set.of("knn_on_bbknn","knn_on_scanorama").contains(name))
                    throw new IllegalArgumentException(name+" needs reference cells. Choose retrain or inference");
            }
            if (methods.contains("onclass") != o.containsKey("ontology"))
                throw new IllegalArgumentException("The ontology ensemble requires OnClass and --ontology together. For plain voting omit both");
            p.put("methods",String.join(",",methods));
        }
        if (!mode.equals("fast")) p.put("reference-label",FollowupSupport.required(o,"reference-label"));
        for (String key:List.of("reference-batch","query-batch","query-layer")) if (o.containsKey(key)) p.put(key,o.get(key));
        p.put("cores",String.valueOf(FollowupSupport.integer(o,"cores",1,1,Integer.MAX_VALUE)));
        p.put("seed",String.valueOf(FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE)));
        p.put("cells-per-label",String.valueOf(FollowupSupport.integer(o,"cells-per-label",300,1,Integer.MAX_VALUE)));
        if (mode.equals("retrain")) p.put("hvg",String.valueOf(FollowupSupport.integer(o,"hvg",4000,0,Integer.MAX_VALUE)));
        for (String key:List.of("epochs","onclass-epochs")) if (o.containsKey(key)) p.put(key,String.valueOf(FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE)));
        p.put("embedding",String.valueOf(FollowupSupport.bool(o,"embedding",false)));
        return p;
    }

    private static void analyze(Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var p=settings(o);
        for (String key:List.of("reference","query")) {
            if (key.equals("reference") && !o.containsKey(key) && p.get("mode").equals("fast")) continue;
            Path file=Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file)) throw new NoSuchFileException("Restore the "+key+" raw-count H5AD, or correct --"+key);
            if (Files.size(file)==0) throw new IOException("Empty "+key+" file. Supply a readable raw-count H5AD");
            p.put(key,file.toRealPath().toString());manifest.put(key+"_sha256",FollowupSupport.hash(file));
        }
        if (!p.get("mode").equals("retrain") && !o.containsKey("trained-models"))
            throw new VariantScoreAnalysis.Unavailable("Supply trusted models from popV 0.2.2 retraining with --trained-models");
        for (String key:List.of("trained-models","ontology")) if (o.containsKey(key)) {
            Path dir=Path.of(o.get(key)).toAbsolutePath().normalize();
            if (!Files.isDirectory(dir)) throw new VariantScoreAnalysis.Unavailable("Restore --"+key+" as a readable directory");
            p.put(key,dir.toRealPath().toString());
        }
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path preferred=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","popv","0.2.2","bin","python");
        String python=o.getOrDefault("python",Files.isExecutable(preferred)?preferred.toString():"python3");
        if (o.containsKey("python")) {
            Path executable=Path.of(python).toAbsolutePath().normalize();
            if (!Files.isRegularFile(executable)||!Files.isExecutable(executable)) throw new VariantScoreAnalysis.Unavailable("Install the popV 0.2.2 Python runtime and select its interpreter with --python");
            python=executable.toString();
        }
        Path script=work.resolve("run.py");
        try (var resource=PopvOriginal.class.getResourceAsStream("/org/jlinalg/popv/run.py")) {
            if (resource==null) throw new IOException("Restore the complete OmicsMatic JAR containing the popV worker");
            Files.copy(resource,script);
        }
        var command=new ArrayList<>(List.of(python,script.toString()));
        p.forEach((key,value)->{command.add("--"+key);command.add(value);});
        var builder=new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
            .redirectOutput(work.getParent().resolve("caller.log").toFile());
        for (String v:List.of("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMBA_NUM_THREADS",
                "TF_NUM_INTRAOP_THREADS","TF_NUM_INTEROP_THREADS")) builder.environment().put(v,p.get("cores"));
        builder.environment().put("CUDA_VISIBLE_DEVICES","");builder.environment().put("PYTHONHASHSEED",p.get("seed"));
        manifest.put("popv_version","0.2.2");manifest.put("settings",p);
        Process child;
        try {child=builder.start();} catch (IOException ex) {throw new VariantScoreAnalysis.Unavailable("Install popV 0.2.2 and select a working interpreter using --python");}
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("popV exceeded --timeout-seconds. Inspect caller.log, allocate more time or select fewer methods");
        } finally {
            if (child.isAlive()) {
                var descendants=OwnedProcesses.descendants(child).toList();descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for (var descendant:descendants) if (descendant.isAlive()) descendant.onExit().get(10,TimeUnit.SECONDS);
            }
            Files.deleteIfExists(script);
        }
        if (child.exitValue()!=0) {
            Path file=work.resolve("diagnosis.txt");
            String message=Files.isRegularFile(file)?Files.readString(file).strip():"Original popV exited "+child.exitValue()+". Inspect caller.log and the dependency lock";
            if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(message);
            throw new IOException(message);
        }
        for (String file:List.of("methods.tsv","predictions.tsv","query-status.tsv","runtime.tsv")) {
            Path result=work.resolve(file);
            if (!Files.isRegularFile(result) || Files.size(result)==0) throw new IOException("Original popV failed to return "+file+". Inspect caller.log");
        }
        for (String message:Files.readAllLines(work.resolve("warnings.txt"))) if (!message.isBlank()) warnings.add("WARNING. "+message);
        Files.delete(work.resolve("warnings.txt"));
    }
}
