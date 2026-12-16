/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class Gepia2Cli {
    static final String HELP = """
            gepia2 correlate-original --genes-x GENE[,GENE...] --genes-y GENE[,GENE...] --datasets DATASET[,DATASET...] --out NEW
              [--method pearson|spearman|kendall] [--normalize-x GENE] [--normalize-y GENE] [--endpoint stock|published]
              [--replay PRIOR_ORIGINAL_RESULT] [--python EXECUTABLE --python-library DIR --timeout-seconds N]
            Use the official gepia 0.3 client with exact GEPIA2 TCGA/GTEx dataset names, e.g. SKCM_Tumor.
            One symbol specifies a gene. Multiple symbols specify a signature. Default method is Pearson.
            correlation.pdf is the server figure. service-response.json and source.json retain the raw reply,
            exact request and checksums. --replay verifies the saved response offline. Both public endpoints use HTTP.
            GEPIA2 limits requests. See docs/literature/gepia2/ORIGINAL.md.
            """;
    private static final Set<String> OPTS = Set.of("genes-x","genes-y","datasets","method","normalize-x","normalize-y",
            "endpoint","replay","python","python-library","timeout-seconds","out");
    private Gepia2Cli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);out.print(Gepia2Correlation.HELP);out.print(Gepia2SelectCli.HELP);out.print(Gepia2Report.HELP);return 0;
        }
        if (args[0].equals("correlate")) return Gepia2Correlation.run(args,out,err);
        if (args[0].equals("select")) return Gepia2SelectCli.run(args,out,err);
        if (args[0].equals("audit-report")) return Gepia2Report.run(args,out,err);
        if (!args[0].equals("correlate-original")) {err.println("FAIL2. Unknown operation. See gepia2 --help.");return 2;}
        if (args.length==1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTS);
            return VariantScoreAnalysis.execute("gepia2",args[0],opts,out,err,(w,m,a)->original(opts,w,m,a));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See gepia2 correlate-original --help.");return 2;}
    }
    private static void original(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        Map<String,Object> job = new LinkedHashMap<>();
        for (String key : List.of("genes-x","genes-y","datasets")) {
            String value = FollowupSupport.required(o,key);
            var ids = new LinkedHashSet<String>();
            for (String id : value.split(",",-1)) {
                if (!id.matches("[A-Za-z0-9][A-Za-z0-9_.-]*") || !ids.add(id))
                    throw new IOException("Supply distinct comma-separated identifiers in --" + key);
            }
            job.put(key,value);
        }
        String method=o.getOrDefault("method","pearson"), endpoint=o.getOrDefault("endpoint","stock");
        if (!Set.of("pearson","spearman","kendall").contains(method)) throw new IOException("Use pearson, spearman or kendall for --method");
        if (!Set.of("stock","published").contains(endpoint)) throw new IOException("Use stock or published for --endpoint");
        job.put("method",method); job.put("endpoint",endpoint);
        for (String key : List.of("normalize-x","normalize-y")) if (o.containsKey(key)) {
            String value=o.get(key);
            if (!value.matches("[A-Za-z0-9][A-Za-z0-9_.-]*")) throw new IOException("Supply one gene identifier for --" + key);
            job.put(key,value);
        }
        if (o.containsKey("replay")) {
            var previous=Path.of(o.get("replay")).toAbsolutePath().normalize();
            if (!Files.isDirectory(previous)) throw new VariantScoreAnalysis.Unavailable("Restore the completed correlate-original directory supplied to --replay");
            job.put("replay",previous.toString());
        }
        var lib=o.containsKey("python-library") ? Path.of(o.get("python-library")).toAbsolutePath().normalize()
                : Path.of(System.getProperty("user.home"),".local","share","omicsmatic","gepia2","0.3","python");
        if (o.containsKey("python-library") && !Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the installed gepia 0.3 --python-library");
        if (Files.isDirectory(lib)) job.put("python-library",lib.toString());
        job.put("request-timeout",FollowupSupport.integer(o,"timeout-seconds",90,1,3600));
        Path script=work.resolve("gepia2-original.py"), opts=work.resolve("selection.json");
        try (var in=Gepia2Cli.class.getResourceAsStream("/org/jlinalg/gepia2/original.py")) {
            if (in==null) throw new IOException("Rebuild OmicsMatic with the GEPIA2 Python adapter");
            Files.copy(in,script);
        }
        Files.writeString(opts,new Gson().toJson(job));
        runClient(o,work,script,opts,warnings);
        var source=JsonParser.parseString(Files.readString(work.resolve("source.json"))).getAsJsonObject();
        String figure=FollowupSupport.hash(work.resolve("correlation.pdf"));
        if (!source.get("version").getAsString().equals("0.3") || !source.get("plot_sha256").getAsString().equals(figure)
                || !source.get("response_sha256").getAsString().equals(FollowupSupport.hash(work.resolve("service-response.json"))))
            throw new IOException("Cannot verify the GEPIA2 figure or response digest");
        m.put("provider","GEPIA2 gepia 0.3");m.put("source_mode",source.get("mode").getAsString());
        m.put("endpoint",source.get("endpoint").getAsString());m.put("figure_sha256",figure);
        Files.delete(script);
    }
    private static void runClient(Map<String,String> o,Path work,Path script,Path opts,List<String> warnings) throws Exception {
        String py=FollowupSupport.executable(o.getOrDefault("python",System.getProperty("os.name").startsWith("Windows")?"python":"python3"));
        int timeout=FollowupSupport.integer(o,"timeout-seconds",90,1,3600);
        var log=work.getParent().resolve("upstream.log");
        var pb=new ProcessBuilder(py,"-B","-X","utf8",script.toAbsolutePath().toString(),opts.toAbsolutePath().toString());
        pb.environment().put("PYTHONIOENCODING","utf-8");
        Process proc;
        try {proc=pb.directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Cannot start Python. Set --python to a Python 3 executable");}
        try {
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new VariantScoreAnalysis.Unavailable("GEPIA2 call timed out. Retry later, choose --endpoint published, or restore a saved --replay");
        } finally {if (proc.isAlive()) {proc.descendants().forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly();proc.waitFor();}}
        String last="No original Python diagnostic";
        try (var reader=Files.newBufferedReader(log)) {
            for (String line;(line=reader.readLine())!=null;) {
                if (!line.isBlank()) last=line.strip();
                if (line.startsWith("WARNING. ")) warnings.add(line.substring(9));
            }
        }
        if (proc.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(last);
        if (proc.exitValue()!=0) throw new IOException(last+". Inspect upstream.log");
    }
}
