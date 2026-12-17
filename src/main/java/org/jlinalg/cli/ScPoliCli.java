/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R020 prototype integration, reference mapping, and native label scoring. */
final class ScPoliCli {
    private ScPoliCli() {}
    private static final int K=100;
    private static final Map<String,String> SOURCE=Map.of(
        "__init__.py","aab9b6dcfe802a713a84904690c9af7fb7f7480d93528199152b3992b7da3aff",
        "mapper.py","21639ea64d49f80c04d21b37326706228b4fa97639d8156c7b89974197d3e5a4",
        "matching.py","eb986fe26bdbcfd505c64c699839fac49ea777e4c0f16d79d04c088ff7da6c50",
        "utils.py","ea6576b4e0e3ea262342a5172150f4c6e9038149607951287769061ba4f14313",
        "wknn.py","9c0e5a027d36caee9f91224fe2c96ecd99d5ec9c4666ff62557c4ceb6764b9d8");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    scpoli fit --reference REF.h5ad --python FILE --out NEW
                    scpoli map --reference REF.h5ad --query QUERY.h5ad --trusted-model DIR
                       --mapper DIR --neighbors exact --python FILE --out NEW
                    Use 3000 prepared reference genes, count matrix X, string batch and study metadata.
                    Only load trusted scPoli models. The upstream pickle loader can execute code.
                    Supply hnoca/map from HNOCA-tools fe38c52. Exact CPU neighbors are an explicit
                    alternative to the published CPU fallback. Check identifiers and WARNINGS.md.
                    See docs/literature/scpoli.md for the environment, schema and study settings.
                    Optional --seed 333 --timeout-seconds 7200. SKIP3 missing software. FAIL2 analysis error.""");
            return 0;
        }
        try {
            boolean map=args[0].equals("map");
            if (!map && !args[0].equals("fit")) throw new IOException("Select fit or map");
            var keys=new HashSet<>(List.of("reference","python","seed","out","timeout-seconds"));
            if (map) keys.addAll(List.of("query","trusted-model","mapper","neighbors"));
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("scpoli",args[0],opt,out,err,
                    (dir,m,w)->execute(map,opt,dir,m,w));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See scpoli --help.");
            return 2;
        }
    }

    private static Path path(Map<String,String> opt,String name) {
        return Path.of(FollowupSupport.required(opt,name)).toAbsolutePath().normalize();
    }

    private static void execute(boolean map,Map<String,String> opt,Path dir,Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        if (map && !"exact".equals(opt.get("neighbors")))
            throw new IOException("Select --neighbors exact after reviewing the CPU neighbor discrepancy in scpoli.md");
        int timeout=FollowupSupport.integer(opt,"timeout-seconds",7200,1,604800);
        int seed=FollowupSupport.integer(opt,"seed",333,0,Integer.MAX_VALUE);
        Path python=path(opt,"python"),ref=path(opt,"reference");
        if (!Files.isRegularFile(python) || !Files.isExecutable(python))
            throw new VariantScoreAnalysis.Unavailable("Supply the isolated --python executable. See scpoli.md");
        var pins=new ArrayList<AnalysisFileSupport.Pin>();
        pins.add(AnalysisFileSupport.Pin.read(ref));
        Path runner=dir.resolve("engine.py");
        var cmd=new ArrayList<>(List.of(python.toString(),"-s","-B","-X","utf8",runner.toString(),
                map?"map":"fit",ref.toString(),Integer.toString(seed)));
        if (map) {
            Path query=path(opt,"query"),model=path(opt,"trusted-model"),mapper=path(opt,"mapper");
            pins.add(AnalysisFileSupport.Pin.read(query));
            for (String key:List.of("attr.pkl","model_params.pt","var_names.csv"))
                pins.add(AnalysisFileSupport.Pin.read(model.resolve(key)));
            Path checked=Files.createDirectory(dir.resolve("atlas"));
            for (var item:SOURCE.entrySet()) {
                Path f=mapper.resolve(item.getKey());
                if (!Files.isRegularFile(f)) throw new VariantScoreAnalysis.Unavailable("Supply hnoca/map from fe38c52 including "+f);
                Path copy=Files.copy(f,checked.resolve(item.getKey()));
                if (!FollowupSupport.hash(copy).equalsIgnoreCase(item.getValue()))
                    throw new IOException("Unexpected "+item.getKey()+" hash. Use unmodified HNOCA-tools fe38c52");
            }
            cmd.add(query.toString());
            cmd.add(model.toString());
        }
        Files.writeString(runner,ScPoliWorker.SCRIPT);
        var builder=new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("training.log").toFile());
        var env=builder.environment();
        env.remove("PYTHONPATH");env.remove("PYTHONHOME");
        env.put("PYTHONHASHSEED","0");env.put("CUDA_VISIBLE_DEVICES","");
        for (String k:List.of("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMBA_NUM_THREADS"))
            env.put(k,"1");
        var process=builder.start();
        try {
            if (!process.waitFor(timeout,java.util.concurrent.TimeUnit.SECONDS))
                throw new IOException("scPoli timed out. Check available memory and --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue()==3 && Files.isRegularFile(dir.resolve("missing.txt")))
            throw new VariantScoreAnalysis.Unavailable(Files.readString(dir.resolve("missing.txt")));
        if (process.exitValue()!=0) {
            String last="";
            try (var lines=Files.lines(dir.resolve("training.log"))) {
                last=lines.filter(s->!s.isBlank()).reduce((a,b)->b).orElse("no program diagnostic");
            }
            throw new IOException("scPoli exited "+process.exitValue()+". "+last.substring(0,Math.min(last.length(),800)));
        }
        for (var pin:pins) pin.check();
        Files.delete(runner);
        if (map) FollowupSupport.removeTree(dir.resolve("atlas"));
        for (String f:List.of("latent.tsv","batches.tsv","model/attr.pkl","model/model_params.pt","model/var_names.csv"))
            if (!Files.isRegularFile(dir.resolve(f)) || Files.size(dir.resolve(f))==0)
                throw new IOException("Missing model output "+f);
        manifest.put("seed",seed);manifest.put("scarches","0.6.1");
        manifest.put("input_sha256",pins.stream().map(AnalysisFileSupport.Pin::sha256).toList());
        warnings.add("Use training.log to check convergence. Keep the model private. The upstream checkpoint includes pickled metadata.");
        if (map) {
            var summary=Files.readAllLines(dir.resolve("summary.txt"));
            int n=Integer.parseInt(summary.get(0));
            int count=transfer(dir,warnings);
            if (n!=count) throw new IOException("Query count differs from transferred labels");
            manifest.put("mapped",n);manifest.put("neighbors","exact Euclidean k=100");manifest.put("mapper","fe38c52");
            warnings.add("Excluded "+summary.get(1)+" cells below 200 detected genes. Filled "+summary.get(2)+
                    " missing reference features with zero. Check filter.tsv and features.tsv.");
            warnings.add("Exact CPU neighbors selected. The released CPU path passes distances as indices. Labels may differ from the original GPU analysis. Scores are unnormalized.");
        }
    }

    // Both tables contain zero-based positions in the reference. Sorting preserves
    // the ascending reference order of sparse matrix accumulation in HNOCA-tools.
    static int[] neighbors(String s,int count) throws IOException {
        if (s==null) throw new IOException("Incomplete neighborhood");
        String[] v=s.split("\t",-1);
        if (v.length!=K) throw new IOException("Expected 100 neighbor indices");
        int[] ids=new int[K];
        for (int j=0;j<K;j++) ids[j]=Integer.parseInt(v[j]);
        Arrays.sort(ids);
        if (ids[0]<0 || ids[K-1]>=count) throw new IOException("Neighbor index outside reference");
        for (int j=1;j<K;j++) if (ids[j]==ids[j-1]) throw new IOException("Repeated neighbor index");
        return ids;
    }

    static double weight(int[] a,int[] b) {
        int i=0,j=0,n=0;
        while (i<a.length && j<b.length) {
            if (a[i]<b[j]) i++;
            else if (a[i]>b[j]) j++;
            else { i++;j++;n++; }
        }
        double ratio=(double)n/(a.length+b.length-n);
        return ratio*ratio;
    }

    static int transfer(Path dir,List<String> warnings) throws IOException {
        var labels=Files.readAllLines(dir.resolve("labels.txt"));
        var ref=Files.readAllLines(dir.resolve("reference-labels.tsv"));
        Map<String,Integer> ids=new HashMap<>();
        for (String l:labels) if (l.isBlank() || ids.put(l,ids.size())!=null) throw new IOException("Invalid label dictionary");
        if (labels.isEmpty() || ref.size()<K) throw new IOException("Missing reference labels or too few reference cells");
        int[] groups=new int[ref.size()];
        int[][] refKnn=new int[ref.size()][];
        try (var reader=Files.newBufferedReader(dir.resolve("reference-neighbors.tsv"))) {
            for (int i=0;i<ref.size();i++) {
                String[] row=ref.get(i).split("\t",-1);
                if (row.length!=2 || !ids.containsKey(row[1])) throw new IOException("Reference label mismatch");
                groups[i]=ids.get(row[1]);
                refKnn[i]=neighbors(reader.readLine(),ref.size());
            }
            if (reader.readLine()!=null) throw new IOException("Extra reference neighborhoods");
        }
        int n=0,ties=0;
        try (var queries=Files.newBufferedReader(dir.resolve("query-ids.txt"));
             var graph=Files.newBufferedReader(dir.resolve("query-neighbors.tsv"));
             var result=output(dir,"predictions.tsv","cell","best_label","best_score","tied");
             var scores=output(dir,"scores.tsv","cell","label","score")) {
            for (String id;(id=queries.readLine())!=null;) {
                int[] q=neighbors(graph.readLine(),ref.size());
                double[] row=new double[labels.size()];
                for (int r:q) row[groups[r]]+=weight(q,refKnn[r]);
                int winner=0;
                for (int j=1;j<row.length;j++) if (row[j]>row[winner]) winner=j;
                int maxima=0;
                for (int j=0;j<row.length;j++) {
                    if (row[j]==row[winner]) maxima++;
                    if (row[j]!=0) scores.printRecord(id,labels.get(j),row[j]);
                }
                if (maxima>1) ties++;
                result.printRecord(id,labels.get(winner),row[winner],maxima>1);
                n++;
            }
            if (n==0 || graph.readLine()!=null) throw new IOException("Query IDs and neighborhoods do not match");
        }
        if (ties>0) warnings.add(ties+" tied predictions. Review scores.tsv. The first maximum in labels.txt order was used.");
        return n;
    }
}
