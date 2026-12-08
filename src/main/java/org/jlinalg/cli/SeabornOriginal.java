/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs historical seaborn releases on named columns of local tables. */
final class SeabornOriginal {
    private SeabornOriginal() {}
    static final String HELP = """
            seaborn original --kind regplot|kde|displot|scatter|relplot|qq|heatmap|clustermap --input TSV --out NEW
                [--release 0.12.2|0.11.2|0.11.1 --python EXEC --timeout-seconds 600]
            Axes: --x COLUMN [--y COLUMN --hue COLUMN --palette NAME]. QQ accepts caller-supplied quantiles.
            Regression: --ci 95|none --n-boot 1000 --seed 0 --truncate true
            KDE: --weights COLUMN --bw-adjust 1 --gridsize 200 --cut 3 --common-norm true --common-grid false
            KDE grid: --kind displot --facet COLUMN [--col-wrap 7 --share-x false --share-y false
                --facet-height 1.714 --aspect 1 --line-width 2 --hue-order LABELS_CSV --palette COLORS_CSV]
            Matrix: --row-label COLUMN --columns CSV. Clustering: --method average --metric euclidean
                --row-cluster true --col-cluster true --z-score 0|1 OR --standard-scale 0|1
            Figure: --width INCHES --height INCHES --dpi 100 --style darkgrid|whitegrid|dark|white|ticks
            """;
    private static final Map<String,String> KEYS=Map.of(
            "regplot","x y hue palette ci n-boot seed truncate",
            "kde","x hue palette weights bw-adjust gridsize cut common-norm common-grid",
            "displot","x hue palette weights bw-adjust gridsize cut common-norm common-grid facet col-wrap share-x share-y facet-height aspect line-width hue-order",
            "scatter","x y hue palette","relplot","x y hue palette","qq","x y hue palette",
            "heatmap","row-label columns","clustermap","row-label columns row-cluster col-cluster method metric z-score standard-scale");
    static Map<String,String> options(String[] args) {
        var keys=new HashSet<>(List.of("kind input out release python timeout-seconds width height dpi style".split(" ")));
        var any=new HashSet<>(keys);
        for (var value:KEYS.values()) any.addAll(List.of(value.split(" ")));
        var o=new LinkedHashMap<>(FollowupSupport.options(args,any));
        String kind=FollowupSupport.required(o,"kind");
        kind=Map.of("kdeplot","kde","scatterplot","scatter","qqplot","qq").getOrDefault(kind,kind);
        if (!KEYS.containsKey(kind)) throw new IllegalArgumentException("Unknown --kind "+kind);
        keys.addAll(List.of(KEYS.get(kind).split(" ")));
        for (String key:o.keySet()) if (!keys.contains(key)) throw new IllegalArgumentException("--"+key+" is unsupported for "+kind);
        o.put("kind",kind);
        o.putIfAbsent("release","0.12.2");
        if (!Set.of("0.12.2","0.11.2","0.11.1").contains(o.get("release"))) throw new IllegalArgumentException("Use a supported --release. See seaborn --help");
        FollowupSupport.required(o,"input");
        FollowupSupport.required(o,"out");
        if (!kind.endsWith("map")) {
            FollowupSupport.required(o,"x");
            if (kind.equals("displot")) FollowupSupport.required(o,"facet");
            if (!Set.of("kde","displot").contains(kind)) FollowupSupport.required(o,"y");
        }
        for (String key:List.of("truncate","common-norm","common-grid","row-cluster","col-cluster","share-x","share-y"))
            if (o.containsKey(key) && !Set.of("true","false").contains(o.get(key))) throw new IllegalArgumentException("--"+key+" needs true or false");
        if (o.containsKey("z-score") && o.containsKey("standard-scale")) throw new IllegalArgumentException("Choose either --z-score or --standard-scale");
        for (String key:List.of("z-score","standard-scale")) if (o.containsKey(key)) FollowupSupport.integer(o,key,0,0,1);
        FollowupSupport.integer(o,"timeout-seconds",600,1,86400);
        FollowupSupport.integer(o,"dpi",100,1,1200);
        FollowupSupport.integer(o,"seed",0,0,Integer.MAX_VALUE);
        FollowupSupport.integer(o,"n-boot",1000,1,10000000);
        FollowupSupport.integer(o,"gridsize",200,2,1000000);
        FollowupSupport.integer(o,"col-wrap",1,1,1000);
        for (String key:List.of("width","height","bw-adjust","facet-height","aspect","line-width")) if (o.containsKey(key) && FollowupSupport.number(o,key,1)<=0) throw new IllegalArgumentException("--"+key+" must be positive");
        if (FollowupSupport.number(o,"cut",3)<0) throw new IllegalArgumentException("--cut must be nonnegative");
        if (o.containsKey("ci") && !o.get("ci").equalsIgnoreCase("none")) {
            double ci=FollowupSupport.number(o,"ci",95);
            if (ci<=0 || ci>100) throw new IllegalArgumentException("--ci must be in (0,100] or none");
        }
        return o;
    }
    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        try {
            if (!"original".equals(op)) throw new IllegalArgumentException("Expected seaborn original");
            var o=options(args);
            var warnings=new ArrayList<String>();
            int[] code={0};
            FollowupSupport.externalTransaction(o,"seaborn-original",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("original"));
                try {
                    Path input=Path.of(o.get("input")).toAbsolutePath().normalize();
                    if (!Files.isRegularFile(input)) throw new IOException("Cannot read --input "+input);
                    var request=new LinkedHashMap<>(o);
                    request.put("input",input.toString());
                    Files.writeString(work.resolve("request.json"),new Gson().toJson(request));
                    manifest.put("input_sha256",FollowupSupport.hash(input));
                    Path script=work.resolve("plot.py");
                    try (var bundled=SeabornOriginal.class.getResourceAsStream("/org/jlinalg/cli/seaborn-original.py")) {
                        if (bundled==null) throw new IOException("Rebuild the CLI with its seaborn plotting resource");
                        Files.copy(bundled,script);
                    }
                    String release=o.get("release");
                    Path installed=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","seaborn",release,"bin","python");
                    String python=o.getOrDefault("python",System.getenv().getOrDefault("SEABORN_PYTHON",Files.isExecutable(installed)?installed.toString():"python3"));
                    var builder=new ProcessBuilder(FollowupSupport.executable(python),"-B","plot.py","request.json");
                    builder.directory(work.toFile()).redirectErrorStream(true).redirectOutput(work.resolve("external.log").toFile());
                    builder.environment().putAll(Map.of("MPLBACKEND","Agg","PYTHONNOUSERSITE","1","OPENBLAS_NUM_THREADS","1","OMP_NUM_THREADS","1"));
                    Process process;
                    try { process=builder.start(); }
                    catch (IOException e) {
                        String message=String.valueOf(e.getMessage());
                        if (!message.matches("(?is).*(error[=: ]+2\\b|cannot find|no such file).*")) throw e;
                        throw new NoSuchFileException("Supply --python pointing to an environment with seaborn "+release+" and its dependencies");
                    }
                    if (!process.waitFor(Integer.parseInt(o.getOrDefault("timeout-seconds","600")),TimeUnit.SECONDS)) {
                        process.destroyForcibly(); process.waitFor(); throw new IOException("Plot timed out. Increase --timeout-seconds or reduce the input size");
                    }
                    for (String line:Files.readAllLines(work.resolve("external.log")))
                        if (line.startsWith("WARNING.") || line.startsWith("FAIL2.") || line.startsWith("SKIP3.")) warnings.add(line);
                    code[0]=process.exitValue()==3?3:process.exitValue()==0?0:2;
                    if (code[0]==0) {
                        if (!Files.isRegularFile(work.resolve("artists.json")) || Files.size(work.resolve("figure.png"))==0)
                            throw new IOException("Original worker produced incomplete figure outputs");
                        try (var files=Files.list(work)) {
                            for (Path file:files.toList()) {
                                String name=file.getFileName().toString();
                                if (name.equals("figure.png") || name.equals("artists.json") || name.endsWith(".tsv")) Files.move(file,dir.resolve(name));
                            }
                        }
                    } else if (warnings.stream().noneMatch(s->s.startsWith("FAIL2.") || s.startsWith("SKIP3."))) {
                        warnings.add("FAIL2. Inspect diagnostics/external.log, verify the selected data columns and retry in a new --out.");
                    }
                } catch (NoSuchFileException e) { code[0]=3;warnings.add("SKIP3. "+e.getMessage()); }
                catch (Exception e) { code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Check the named input, runtime and options, then retry in a new --out."); }
                if (code[0]!=0) Files.move(work,dir.resolve("diagnostics"));
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);manifest.put("warnings",warnings);manifest.put("release",o.get("release"));
                Files.writeString(dir.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",code[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            if (code[0]==0) out.println("Wrote original seaborn figure and numerical exports to "+o.get("out"));
            return code[0];
        } catch (Exception e) {err.println("FAIL2. "+e.getMessage()+". See seaborn --help.");return 2;}
    }
}
