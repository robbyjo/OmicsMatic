/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class XenaCli {
    static final String HELP = """
            xena fetch-original --hub https://tcga.xenahubs.net --expression-dataset ID --genes FILE --out NEW
              [--samples FILE] [--phenotype-dataset ID --fields FILE] [--replay PRIOR_FETCH_ORIGINAL]
              [--python EXECUTABLE --python-library DIR --timeout-seconds N]
            Query official public UCSC hubs with xenaPython 1.0.14. Supply exact identifiers, one per line.
            --genes accepts dataset feature IDs, including probe IDs. Default includes all expression specimens.
            Returns expression.tsv (feature by specimen), optional phenotype.tsv (specimen by field),
            phenotype-raw.tsv, clinical-codes.json, full metadata and a checked original-response archive.
            Expression retains the source units. See docs/literature/xena/ORIGINAL.md.
            """;
    private static final Set<String> OPTS = Set.of("expression-dataset","genes","hub","phenotype-dataset","fields",
            "samples","out","python","python-library","timeout-seconds","replay");
    private XenaCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP); out.print(XenaFetchCli.HELP); out.print(XenaCompare.HELP); return 0;
        }
        if (args[0].equals("fetch")) return XenaFetchCli.run(args,out,err);
        if (args[0].equals("compare")) return XenaCompare.run(args,out,err);
        if (!args[0].equals("fetch-original")) {err.println("FAIL2. Unknown operation. See xena --help."); return 2;}
        if (args.length == 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTS);
            return VariantScoreAnalysis.execute("xena",args[0],opts,out,err,(w,m,a)->original(opts,w,m,a));
        } catch (IllegalArgumentException e) {err.println("FAIL2. "+e.getMessage()+". See xena fetch-original --help.");return 2;}
    }
    static List<String> identifiers(Path path) throws IOException {
        if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Restore the identifier list "+path);
        var values = new LinkedHashSet<String>();
        try (var reader = FollowupSupport.textReader(path)) {
            for (String line;(line=reader.readLine())!=null;) {
                if (line.isBlank() || line.chars().anyMatch(c -> c<32 || c=='"' || c=='\\'))
                    throw new IOException("Supply one exact identifier per line without quotes, backslashes or control characters in "+path);
                if (!values.add(line)) throw new IOException("Duplicate identifier "+line+" in "+path);
            }
        }
        if (values.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply at least one identifier in "+path);
        return List.copyOf(values);
    }
    private static void original(Map<String,String> o,Path work,Map<String,Object> m,List<String> warnings) throws Exception {
        if (o.containsKey("phenotype-dataset") != o.containsKey("fields")) throw new IOException("Provide --phenotype-dataset and --fields together");
        Map<String,Object> job=new LinkedHashMap<>();
        for (String k:List.of("hub","expression-dataset")) job.put(k,FollowupSupport.required(o,k));
        if (o.containsKey("phenotype-dataset")) job.put("phenotype-dataset",FollowupSupport.required(o,"phenotype-dataset"));
        FollowupSupport.required(o,"genes");
        for (String k:List.of("genes","fields","samples")) if (o.containsKey(k)) {
            var path=Path.of(o.get(k)).toAbsolutePath().normalize();job.put(k,identifiers(path));m.put(k+"_sha256",FollowupSupport.hash(path));
        }
        if (o.containsKey("replay")) {
            Path p=Path.of(o.get("replay")).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new VariantScoreAnalysis.Unavailable("Restore the completed fetch-original directory supplied to --replay");
            job.put("replay",p.toString());
        }
        var lib=o.containsKey("python-library") ? Path.of(o.get("python-library")).toAbsolutePath().normalize()
                : Path.of(System.getProperty("user.home"),".local","share","omicsmatic","xena","1.0.14","python");
        if (o.containsKey("python-library") && !Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the installed xenaPython 1.0.14 --python-library");
        if (Files.isDirectory(lib)) job.put("python-library",lib.toString());
        Path script=work.resolve("xena-original.py"),opts=work.resolve("selection.json");
        try (var in=XenaCli.class.getResourceAsStream("/org/jlinalg/xena/original.py")) {
            if (in==null) throw new IOException("Rebuild OmicsMatic with the Xena Python adapter");
            Files.copy(in,script);
        }
        Files.writeString(opts,new Gson().toJson(job));
        runClient(o,work,script,opts,warnings);
        var required=new ArrayList<>(List.of("source.json","expression.tsv","expression-metadata.json","responses.json.gz","responses.sha256"));
        if (o.containsKey("fields")) required.addAll(List.of("phenotype.tsv","phenotype-raw.tsv","sample-match.tsv","phenotype-metadata.json","clinical-codes.json"));
        for (String name:required) if (!Files.isRegularFile(work.resolve(name)) || Files.size(work.resolve(name))==0) throw new IOException("Missing Xena output "+name);
        String recorded=Files.readString(work.resolve("responses.sha256")).strip();
        if (!recorded.equals(FollowupSupport.hash(work.resolve("responses.json.gz")))) throw new IOException("Saved Xena response archive failed final checksum validation");
        var summary=JsonParser.parseString(Files.readString(work.resolve("source.json"))).getAsJsonObject();
        if (!summary.get("client").getAsString().equals("1.0.14") || summary.get("samples").getAsInt()<1 ||
                summary.get("expression_features").getAsInt()!=((List<?>)job.get("genes")).size()) throw new IOException("Unexpected source version or Xena dimensions");
        m.put("provider","UCSC xenaPython 1.0.14");m.put("source_mode",summary.get("mode").getAsString());
        m.put("specimens",summary.get("samples").getAsInt());m.put("response_archive_sha256",recorded);
        Files.delete(script);
    }
    private static void runClient(Map<String,String> o,Path work,Path script,Path opts,List<String> warnings) throws Exception {
        String py=FollowupSupport.executable(o.getOrDefault("python",System.getProperty("os.name").startsWith("Windows")?"python":"python3"));
        int timeout=FollowupSupport.integer(o,"timeout-seconds",1200,1,86400);
        var log=work.getParent().resolve("upstream.log");
        var pb=new ProcessBuilder(py,"-B","-X","utf8",script.toAbsolutePath().toString(),opts.toAbsolutePath().toString());
        pb.environment().put("PYTHONIOENCODING","utf-8");
        Process proc;
        try {proc=pb.directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();}
        catch (IOException e) {throw new VariantScoreAnalysis.Unavailable("Cannot start Python. Set --python to a Python 3 executable");}
        try {
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new VariantScoreAnalysis.Unavailable("Original Xena call timed out. Check hub availability or use --replay");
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
