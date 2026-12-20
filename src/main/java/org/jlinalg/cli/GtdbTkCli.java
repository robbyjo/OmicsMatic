/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

/** Runs original GTDB-Tk classification or tree inference on preassembled genomes. */
final class GtdbTkCli {
    static final String HELP = """
            gtdbtk classify-original --genomes DIR --runtime-version VERSION --data DB --out NEW
              [--extension fna] [--threads 1] [--pplacer-threads N] [--executable PATH]
              [--reference-release RELEASE] [--timeout-seconds 86400]
              The 2.x releases require one ANI choice: --mash-db EXISTING.msh,
              --build-mash-db true (retain reference.msh), or --skip-ani-screen true.
            gtdbtk denovo-original --genomes DIR --runtime-version VERSION --data DB --out NEW
              --domain archaea|bacteria --outgroup TAXON [--taxa-filter TAXA] [--custom-taxonomy FILE]
              [--skip-reference-genomes true] [--extension fna] [--threads 1]
              Supported program/reference pairs: 1.3.0/r95, 1.6.0/r202, 2.3.2/r214,
              2.3.2/r207 (v2 package), and 2.4.0/r220. Select r207 explicitly.
              --data also accepts GTDBTK_DATA_PATH or the private installation's release directory.
              Supply one DNA FASTA genome per file. See WARNINGS.md and upstream.log for omissions.
            """;
    private static final Set<String> COMMON = Set.of("genomes","runtime-version","data","reference-release",
            "extension","threads","out","executable","timeout-seconds");
    private static final Set<String> CLASSIFY = Set.of("pplacer-threads","mash-db","build-mash-db","skip-ani-screen");
    private static final Set<String> DENOVO = Set.of("domain","outgroup","taxa-filter","custom-taxonomy","skip-reference-genomes");
    private static final Map<String,String> RELEASE = Map.of("1.3.0","r95","1.6.0","r202","2.3.2","r214","2.4.0","r220");
    private GtdbTkCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP); out.print(GtdbTkSummary.HELP); return 0;
        }
        if (args[0].equals("summarize")) return GtdbTkSummary.run(args,out,err);
        boolean classify = args[0].equals("classify-original");
        if (!classify && !args[0].equals("denovo-original")) {
            err.println("FAIL2. Choose classify-original, denovo-original or summarize. See gtdbtk --help."); return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            var accepted = new HashSet<>(COMMON); accepted.addAll(classify ? CLASSIFY : DENOVO);
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),accepted);
            return VariantScoreAnalysis.execute("gtdbtk",args[0],opts,out,err,
                    (work, manifest, warnings) -> workflow(classify,opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gtdbtk --help."); return 2;
        }
    }

    static String release(String version, String requested) {
        String standard = RELEASE.get(version);
        if (standard == null) throw new IllegalArgumentException("Choose --runtime-version 1.3.0, 1.6.0, 2.3.2 or 2.4.0");
        String data = requested == null ? standard : requested;
        if (!standard.equals(data) && !(version.equals("2.3.2") && data.equals("r207")))
            throw new IllegalArgumentException("GTDB-Tk "+version+" cannot use "+data+"; select "+standard);
        return data;
    }

    private static Path program(Map<String,String> o,String version) throws IOException {
        if (o.containsKey("executable")) {
            Path p = Path.of(o.get("executable")).toAbsolutePath().normalize();
            if (Files.isRegularFile(p) && Files.isExecutable(p)) return p;
        } else {
            Path p = Path.of(System.getProperty("user.home"),".local","share","omicsmatic","gtdbtk",version,"bin","gtdbtk");
            if (Files.isRegularFile(p) && Files.isExecutable(p)) return p;
            for (String dir : System.getenv().getOrDefault("PATH","").split(java.io.File.pathSeparator)) {
                if (dir.isBlank()) continue;
                for (String name : List.of("gtdbtk","gtdbtk.exe")) {
                    Path e = Path.of(dir,name).toAbsolutePath().normalize();
                    if (Files.isRegularFile(e) && Files.isExecutable(e)) return e;
                }
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Install GTDB-Tk "+version+" and its scientific dependencies, then set --executable PATH");
    }

    private static int invoke(List<String> cmd,Path work,Path db,Path log,int timeout) throws Exception {
        var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("GTDBTK_DATA_PATH",db.toString());
        Process proc;
        try { proc = builder.start(); }
        catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Cannot launch "+cmd.get(0)+". Check the program, interpreter and permissions"); }
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("GTDB-Tk exceeded --timeout-seconds. Inspect upstream.log before retrying");
            return proc.exitValue();
        } finally {
            if (proc.isAlive()) {
                proc.descendants().forEach(ProcessHandle::destroyForcibly); proc.destroyForcibly(); proc.waitFor();
            }
        }
    }

    static List<String> scientificOptions(boolean classify,String version,Map<String,String> o,Path work) throws IOException {
        List<String> flags = new ArrayList<>();
        if (!classify) {
            String domain=FollowupSupport.required(o,"domain"), outgroup=FollowupSupport.required(o,"outgroup");
            if (!Set.of("bacteria","archaea").contains(domain)) throw new IllegalArgumentException("--domain must be bacteria or archaea");
            if (!outgroup.matches("[pcofgs]__[^;\\t\\r\\n]+"))
                throw new IllegalArgumentException("Supply an outgroup rank and name, e.g. p__Thermoproteota");
            flags.add("--"+domain); flags.addAll(List.of("--outgroup_taxon",outgroup));
            if (o.containsKey("taxa-filter")) flags.addAll(List.of("--taxa_filter",o.get("taxa-filter")));
            if (o.containsKey("custom-taxonomy")) flags.addAll(List.of("--custom_taxonomy_file",file(o.get("custom-taxonomy"),"custom taxonomy").toString()));
            if (FollowupSupport.bool(o,"skip-reference-genomes",false)) flags.add("--skip_gtdb_refs");
        } else {
            boolean skip=FollowupSupport.bool(o,"skip-ani-screen",false), build=FollowupSupport.bool(o,"build-mash-db",false);
            int modes=(skip?1:0)+(build?1:0)+(o.containsKey("mash-db")?1:0);
            if (version.startsWith("2.")) {
                if (modes!=1) throw new IllegalArgumentException("Choose exactly one of --mash-db existing.msh, --build-mash-db true or --skip-ani-screen true");
                if (skip) flags.add("--skip_ani_screen");
                else flags.addAll(List.of("--mash_db",build?work.resolve("reference.msh").toString():file(o.get("mash-db"),"existing Mash sketch").toString()));
            } else if (o.containsKey("skip-ani-screen") || o.containsKey("build-mash-db") || o.containsKey("mash-db"))
                throw new IllegalArgumentException("The 1.x classification workflow has no ANI prescreen options");
            int threads=FollowupSupport.integer(o,"pplacer-threads",1,1,128);
            if (o.containsKey("pplacer-threads")) flags.addAll(List.of("--pplacer_cpus",Integer.toString(threads)));
        }
        return flags;
    }

    private static Path file(String name,String role) throws IOException {
        Path p=Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p) || Files.size(p)==0)
            throw new VariantScoreAnalysis.Unavailable("Restore the readable nonempty "+role+" at "+p);
        return p;
    }

    private static void workflow(boolean classify,Map<String,String> o,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String version=FollowupSupport.required(o,"runtime-version"), release=release(version,o.get("reference-release"));
        List<String> options=scientificOptions(classify,version,o,work);
        int threads=FollowupSupport.integer(o,"threads",1,1,128), timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String suffix=o.getOrDefault("extension","fna");
        if (!suffix.matches("[a-zA-Z0-9][a-zA-Z0-9._-]*")) throw new IllegalArgumentException("Use a filename extension without a leading dot or path separator");
        Path genomes=Path.of(FollowupSupport.required(o,"genomes")).toAbsolutePath().normalize();
        Map<String,String> hashes=GtdbTkResults.genomes(genomes,suffix);
        Path db=Path.of(o.getOrDefault("data",System.getenv().getOrDefault("GTDBTK_DATA_PATH",
                Path.of(System.getProperty("user.home"),".local","share","omicsmatic","gtdbtk","data",release).toString()))).toAbsolutePath().normalize();
        Path metadata=file(db.resolve("metadata/metadata.txt").toString(),"GTDB release metadata for "+release+"; supply --data");
        try (var lines=Files.lines(metadata)) {
            if (!lines.map(String::trim).anyMatch(("VERSION_DATA="+release)::equals))
                throw new VariantScoreAnalysis.Unavailable("The reference metadata does not declare "+release+". Restore its data package and set --data");
        }
        Path exe=program(o,version), runtime=work.getParent().resolve("runtime.log");
        int check=invoke(List.of(exe.toString(),"--version"),work,db,runtime,Math.min(timeout,60));
        if (check!=0 || !Pattern.compile("(?i)(?:gtdb.?tk[^\\n]*?version|GTDB-Tk v?)\\s*"+Pattern.quote(version)+"(?![0-9.])")
                .matcher(Files.readString(runtime)).find()) throw new VariantScoreAnalysis.Unavailable("Expected GTDB-Tk "+version+
                ". Inspect runtime.log; restore the matching Python program, dependencies and application database");
        Path raw=work.resolve("upstream-work");
        List<String> cmd=new ArrayList<>(List.of(exe.toString(),classify?"classify_wf":"de_novo_wf","--genome_dir",
                genomes.toString(),"--out_dir",raw.toString(),"-x",suffix,"--cpus",Integer.toString(threads)));
        cmd.addAll(options);
        manifest.put("upstream_arguments",cmd); manifest.put("runtime_version",version); manifest.put("reference_release",release);
        manifest.put("reference_path",db.toString()); manifest.put("reference_metadata_sha256",FollowupSupport.hash(metadata));
        manifest.put("executable_sha256",FollowupSupport.hash(exe)); manifest.put("genome_sha256",hashes);
        Path log=work.getParent().resolve("upstream.log"); int code=invoke(cmd,work,db,log,timeout);
        boolean unavailable=false;
        try (var lines=Files.lines(log)) {
            for (String line:(Iterable<String>)lines::iterator) {
                String lower=line.toLowerCase(java.util.Locale.ROOT);
                if (lower.contains("warning") && warnings.size()<80) warnings.add(line);
                if (lower.contains("not on the system path") || lower.contains("not found on path")
                        || (lower.contains("no such file or directory") && lower.contains(db.toString().toLowerCase(java.util.Locale.ROOT)))) unavailable=true;
            }
        }
        if (code!=0) {
            if (unavailable) throw new VariantScoreAnalysis.Unavailable("Restore the missing reference file or executable named in upstream.log, then retry");
            throw new IOException("GTDB-Tk exited "+code+". Inspect upstream.log for gene prediction, placement, memory and taxonomy diagnostics");
        }
        GtdbTkResults.publish(classify,version,o.get("domain"),raw,work,hashes.keySet(),manifest,warnings);
        FollowupSupport.removeTree(raw);
    }
}
