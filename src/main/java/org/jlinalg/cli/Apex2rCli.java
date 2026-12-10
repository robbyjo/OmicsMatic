/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the original Apex2R all-but-one helper on APEX score and covariance stores. */
final class Apex2rCli {
    private Apex2rCli() {}
    static final String COMMIT="c8ff6b38b202919c34df41bc94809e96fee857ff";
    static final Map<String,String> PINS=Map.of(
        "Apex2R.r","2cba19b4cafe8562a8425544864b621a97e1ee0add48fadb7cc383e3bcfdd2f3",
        "cond_p.R","44fb8c7390d2f053d4ec33b2f90932b4f38ff5ecd064482eb7002048f84d2307",
        "xzReader.cpp","7eb60336e48fb19ae031492eba77e852fa2ea1e92e0aca690ec385cce1a04e4f");
    static final String SETUP="Install R, Rcpp, Matrix, data.table, R.utils, a C++ compiler and liblzma development files. Run tools/literature/apex/install_apex2r.py and supply --source-dir. See docs/literature/apex/APEX2R.md";
    static final String HELP="""
        apex2r isolate-original --studies FILE --signals FILE --model homogeneous|heterogeneous --source-dir DIR --out NEW
          The study/prefix TSV names complete APEX cohort stores, with paths relative to this TSV.
          The gene/variant TSV selects at least two distinct chromosome_position_ref_alt IDs per gene.
          For each held-out signal, all other selected signals are conditioning variables.
          --missing-covariance preserve|zero (default preserve), --rscript PATH, --timeout-seconds N.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        if (!args[0].equals("isolate-original")) {err.println("FAIL2. Unknown operation. See apex2r --help.");return 2;}
        if (args.length==2 && Set.of("help","-h","--help").contains(args[1])) {out.print(HELP);return 0;}
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("studies","signals","model","source-dir","rscript","missing-covariance","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("apex2r","isolate-original",opts,out,err,(dir,m,w)->execute(opts,dir,m,w));
        } catch (IllegalArgumentException ex) {err.println("FAIL2. "+ex.getMessage()+". See apex2r --help.");return 2;}
    }
    static void execute(Map<String,String> o,Path dir,Map<String,Object> m,List<String>w) throws Exception {
        String model=FollowupSupport.required(o,"model"), missing=o.getOrDefault("missing-covariance","preserve");
        if (!Set.of("homogeneous","heterogeneous").contains(model) || !Set.of("preserve","zero").contains(missing))
            throw new IOException("Select a documented --model and --missing-covariance policy");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",3600,1,604800);
        Path work=Files.createDirectory(dir.resolve("runtime")).toAbsolutePath();
        try {
            stageSource(o,work,m);
            Path studies=Path.of(FollowupSupport.required(o,"studies")).toRealPath();
            Path signals=Files.copy(Path.of(FollowupSupport.required(o,"signals")),work.resolve("signals.tsv"));
            Path prefixes=work.resolve("studies.tsv");
            normalizeStudies(studies,prefixes,m);
            validateSignals(signals);
            m.put("model",model);
            m.put("studies_sha256",FollowupSupport.hash(studies));m.put("signals_sha256",FollowupSupport.hash(signals));m.put("missing_covariance",missing);
            var runtime=prepareR(o,work,m,"apex2r-isolate.R",timeout);
            invoke(List.of(runtime.executable(),"--vanilla",runtime.driver().toString(),prefixes.toString(),signals.toString(),model,dir.toAbsolutePath().toString(),missing),work,timeout,false);
            if (Files.size(dir.resolve("isolated.tsv"))<64) throw new IOException("Original helper produced an empty result");
            w.addAll(Files.readAllLines(dir.resolve("warnings.txt"))); Files.delete(dir.resolve("warnings.txt"));
            if (missing.equals("zero")) w.add("The selected zero-fill policy treats missing long-range covariances as zero. Check upstream store coverage.");
        } finally { FollowupSupport.removeTree(work); }
    }
    static void stageSource(Map<String,String> o,Path work,Map<String,Object> m) throws IOException {
        String src=o.get("source-dir");
        if (src==null || !Files.isDirectory(Path.of(src))) throw new VariantScoreAnalysis.Unavailable("Missing original source. "+SETUP);
        for (var pin:PINS.entrySet()) {
            Path input=Path.of(src).resolve(pin.getKey()),staged=work.resolve(pin.getKey());
            if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Missing "+pin.getKey()+". "+SETUP);
            Files.copy(input,staged);
            if (!FollowupSupport.hash(staged).equals(pin.getValue())) throw new IOException("Unexpected source hash for "+pin.getKey()+". Restore the pinned source");
        }
        m.put("source_commit",COMMIT);m.put("source_sha256",new TreeMap<>(PINS));
    }
    record Runtime(String executable,Path driver) {}
    static Runtime prepareR(Map<String,String> o,Path work,Map<String,Object> m,String driverName,int timeout) throws Exception {
        String r=o.getOrDefault("rscript","Rscript");
        if (r.contains("/") || r.contains("\\")) r=Path.of(r).toAbsolutePath().normalize().toString();
        Path driver=work.resolve(driverName);
        try (var in=Apex2rCli.class.getResourceAsStream("/org/jlinalg/cli/"+driverName)) {
            if (in==null) throw new IOException("Missing packaged driver. Restore or rebuild the application JAR");
            Files.copy(in,driver);
        }
        m.put("driver_sha256",FollowupSupport.hash(driver));
        String packages="if(!all(vapply(c('Rcpp','Matrix','data.table','R.utils'),requireNamespace,logical(1),quietly=TRUE))) quit(status=3); cat(R.version.string)";
        String version=invoke(List.of(r,"--vanilla","-e",packages),work,Math.min(timeout,90),true);
        m.put("r_version",version.strip());
        return new Runtime(r,driver);
    }
    static List<String[]> table(Path input,String header) throws IOException {
        var rows=new ArrayList<String[]>();
        try (var reader=Files.newBufferedReader(input)) {
            if (!header.equals(reader.readLine())) throw new IOException("Expected tab-separated header "+header+" in "+input.getFileName());
            for (String line;(line=reader.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=2 || fields[0].isBlank() || fields[1].isBlank()) throw new IOException("Invalid two-column row in "+input.getFileName());
                rows.add(fields);
            }
        }
        if (rows.isEmpty()) throw new IOException("No rows in "+input.getFileName());
        return rows;
    }
    static void validateSignals(Path signals) throws IOException {
        var genes=new LinkedHashMap<String,Set<String>>();
        for (String[] row:table(signals,"gene\tvariant"))
            if(!genes.computeIfAbsent(row[0],k->new HashSet<>()).add(row[1])) throw new IOException("Repeated selected variant in "+row[0]);
        for(var gene:genes.entrySet()) if(gene.getValue().size()<2) throw new IOException("At least two distinct selected variants required for "+gene.getKey());
    }
    static void normalizeStudies(Path studies,Path target,Map<String,Object> m) throws IOException {
        var seen=new HashSet<String>(); var distinct=new HashSet<Path>(); var hashes=new LinkedHashMap<String,Object>();
        try(var out=Files.newBufferedWriter(target)) {
            out.write("study\tprefix\n");
            for(String[] row:table(studies,"study\tprefix")) {
                Path prefix=studies.toAbsolutePath().getParent().resolve(row[1]).normalize();
                if (!seen.add(row[0]) || !distinct.add(prefix)) throw new IOException("Duplicate study name or cohort prefix");
                var members=new LinkedHashMap<String,String>();
                for(String suffix:List.of(".vcov.bin",".vcov.idx.gz",".cis_gene_table.txt.gz",".cis_sumstats.txt.gz")) {
                    Path file=Path.of(prefix+suffix);
                    if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing APEX cohort file "+file);
                    members.put(suffix,FollowupSupport.hash(file));
                }
                hashes.put(row[0],members);out.write(row[0]+"\t"+prefix+"\n");
            }
        }
        m.put("cohort_files_sha256",hashes);
    }
    static String invoke(List<String> command,Path cwd,int timeout,boolean preflight) throws Exception {
        Path log=cwd.resolve("process.log");
        var pb=new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().merge("PKG_LIBS","-llzma",(a,b)->a+" "+b);
        Process process;
        try {process=pb.start();}
        catch(IOException ex){throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. "+SETUP);}
        try {
            if(!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Rscript exceeded --timeout-seconds");
        } finally {
            if(process.isAlive()) {process.descendants().forEach(ProcessHandle::destroyForcibly);process.destroyForcibly();process.waitFor();}
        }
        String output=Files.readString(log);
        if(process.exitValue()!=0) {
            String tail=output.substring(Math.max(0,output.length()-2000)).strip();
            if (preflight || tail.contains("lzma.h") || tail.contains("cannot find -llzma") || tail.contains("Error building shared library"))
                throw new VariantScoreAnalysis.Unavailable("R package or compiler prerequisites unavailable. "+SETUP+". "+tail);
            throw new IOException("Original Apex2R failed (exit "+process.exitValue()+"). "+tail);
        }
        return output;
    }
}
