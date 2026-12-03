/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class InterproscanCli {
    private InterproscanCli() {}
    private static final Set<String> COMMON=Set.of("method","out","fasta","wheat-selection");
    private static final Set<String> SCAN=Set.of("home","edition","java-home","applications","cpu","timeout","goterms","pathways");
    private static final Set<String> IMPORT=Set.of("matches","extra-column");
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String reason) { super(reason+" Install the matching EMBL-EBI release and reference data, run its initial_setup.py or setup.py as documented, and supply --home. See docs/interproscan.md."); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    interproscan --method scan --edition VERSION --home RELEASE_DIR --fasta PROTEINS.fa --out NEW_DIR
                      [--applications Pfam,ProSiteProfiles] [--cpu 2] [--java-home JDK] [--goterms true --pathways true]
                    interproscan --method summarize --matches MATCHES.tsv[.gz] --out NEW_DIR [--fasta PROTEINS.fa[.gz]]
                      [--extra-column auto|go|pathways] [--wheat-selection true]
                    Scan runs locally with precomputed network lookup disabled. The optional wheat selection reproduces the authors' score-string rule.
                    """);
            return 0;
        }
        try {
            Set<String> allowed=new HashSet<>(COMMON);
            allowed.addAll(SCAN); allowed.addAll(IMPORT);
            var opts=options(args,allowed);
            String method=required(opts,"method");
            boolean scan=method.equals("scan");
            if (!scan && !method.equals("summarize")) throw new IOException("Choose scan or summarize");
            for (String k:opts.keySet()) if (!COMMON.contains(k) && !(scan?SCAN:IMPORT).contains(k))
                throw new IOException("--"+k+" is inapplicable to "+method);
            int[] status={0};
            externalTransaction(opts,"interproscan-"+method,(dir,manifest)-> {
                Path staging=Files.createDirectory(dir.resolve("collecting"));
                try {
                    boolean wheat=bool(opts,"wheat-selection",false);
                    String extra=opts.getOrDefault("extra-column","auto");
                    if (!Set.of("auto","go","pathways").contains(extra)) throw new IOException("Unknown --extra-column");
                    Map<Path,String> hashes=new LinkedHashMap<>();
                    Path fasta=opts.containsKey("fasta") ? input(opts,"fasta",hashes):null;
                    Path tsv;
                    if (scan) {
                        tsv=staging.resolve("matches.tsv");
                        scan(opts,fasta,tsv,dir,manifest,hashes);
                        extra=bool(opts,"goterms",true)?"go":"pathways";
                    } else tsv=input(opts,"matches",hashes);
                    var counts=InterproMatches.summarize(tsv,fasta,staging,wheat,extra);
                    RegenieRuntime.verify(hashes);
                    Map<String,String> sources=new TreeMap<>();
                    hashes.forEach((path,digest)->sources.put(path.toString(),digest));
                    manifest.put("source_sha256",sources);
                    manifest.put("match_records",counts.matches());
                    manifest.put("protein_count",counts.proteins());
                    manifest.put("zero_match_proteins",fasta==null?"unknown without FASTA":counts.unmatched());
                    manifest.put("protein_go_pairs",counts.goPairs());
                    manifest.put("pfam_hits",counts.pfamHits());
                    List<String> notes=new ArrayList<>();
                    if (scan) {
                        try (var lines=Files.lines(dir.resolve("scan.log"))) {
                            var diagnostics=lines.filter(s->s.matches(".*\\b(?:WARN(?:ING)?|ERROR)\\b.*"))
                                    .map(String::strip).filter(s->!s.isBlank()).distinct().limit(6).toList();
                            if (!diagnostics.isEmpty()) notes.add("Upstream diagnostics were emitted. Inspect scan.log before using the annotations.\n\n"+String.join("\n",diagnostics));
                        }
                    }
                    if (fasta==null) notes.add("The match TSV lists only proteins with hits. Supply the original FASTA to count all queries and verify sequence identities.");
                    if (counts.matches()==0) notes.add("No signature records were reported. Verify the selected databases, input sequences and upstream run logs before interpretation.");
                    if (wheat) notes.add("The wheat example compares score strings across applications and retains the first row on a tie. See protein-go.tsv for the union of observed terms.");
                    if (!notes.isEmpty()) {
                        Files.writeString(dir.resolve("WARNINGS.md"),"# InterProScan interpretation\n\n"+String.join("\n\n",notes)+"\n");
                        err.println("INTERPROSCAN WARNING. Read "+Path.of(opts.get("out")).resolve("WARNINGS.md"));
                    }
                    Files.move(staging,dir.resolve("results"));
                    manifest.put("analysis_status",notes.isEmpty()?"completed":"completed-with-warnings");
                } catch (Exception e) {
                    status[0]=e instanceof Unavailable?3:2;
                    String state=status[0]==3?"skipped-dependency-unavailable":"failed";
                    manifest.put("analysis_status",state);
                    String reason="INTERPROSCAN "+state.toUpperCase(Locale.ROOT)+". "+e.getMessage();
                    Files.writeString(dir.resolve("WARNINGS.md"),"# "+reason+"\n\nCheck the selected release, reference installation, input names and named logs. Retry in a fresh output directory.\n");
                    err.println(reason+" See "+Path.of(opts.get("out")).resolve("WARNINGS.md"));
                } finally {
                    removeOwned(staging);
                }
            });
            return status[0];
        } catch (Exception e) { err.println("INTERPROSCAN FAILED. "+e.getMessage()); return 2; }
    }

    private static Path input(Map<String,String> o,String key,Map<Path,String> hashes) throws IOException {
        Path p=Path.of(required(o,key)).toRealPath();
        if (!Files.isRegularFile(p)) throw new IOException("Expected a regular "+key+" file: "+p);
        hashes.put(p,hash(p));
        return p;
    }
    private static void removeOwned(Path dir) throws IOException {
        if (Files.exists(dir)) try (var files=Files.walk(dir)) {
            for (Path f:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(f);
        }
    }
    private static void execute(List<String> args,Path work,Path log,Path javaHome,int timeout) throws Exception {
        var pb=new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        pb.environment().remove("INTERPROSCAN_CONF");
        if (javaHome!=null) {
            pb.environment().put("JAVA_HOME",javaHome.toString());
            pb.environment().put("PATH",javaHome.resolve("bin")+File.pathSeparator+pb.environment().getOrDefault("PATH",""));
        }
        Process p=pb.start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timed out after "+timeout+" seconds. Inspect "+log.getFileName());
            if (p.exitValue()!=0) throw new IOException("Upstream exit "+p.exitValue()+". Inspect "+log.getFileName());
        } finally {
            if (p.isAlive()) {
                OwnedProcesses.descendants(p).forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
            }
        }
    }

    private static void scan(Map<String,String> o,Path fasta,Path tsv,Path dir,Map<String,Object> manifest,
                             Map<Path,String> hashes) throws Exception {
        String edition=required(o,"edition");
        if (!Set.of("5.52-86.0","5.59-91.0","5.73-104.0").contains(edition)) throw new IOException("Select a documented InterProScan release");
        if (!o.containsKey("home")) throw new Unavailable("Missing release directory.");
        Path home=Path.of(required(o,"home")).toAbsolutePath().normalize();
        Path script=home.resolve("interproscan.sh");
        if (!Files.isExecutable(script) || !Files.isRegularFile(script)) throw new Unavailable("Missing upstream launcher.");
        for (Path p:List.of(script,home.resolve("interproscan-5.jar"),home.resolve("interproscan.properties"))) {
            if (!Files.isRegularFile(p)) throw new Unavailable("Missing "+p.getFileName()+".");
            hashes.put(p,hash(p));
        }
        if (!Files.isDirectory(home.resolve("data"))) throw new Unavailable("Missing signature database directory.");
        Path javaHome=o.containsKey("java-home")?Path.of(o.get("java-home")).toAbsolutePath().normalize():null;
        if (javaHome!=null && !Files.isExecutable(javaHome.resolve("bin/java"))) throw new Unavailable("Missing Java executable in --java-home.");
        if (fasta==null) throw new IOException("Supply the query proteins with --fasta");
        int timeout=integer(o,"timeout",86400,1,Integer.MAX_VALUE);
        Path work=Files.createTempDirectory("omicsmatic-interpro-").toRealPath();
        try {
            if (!work.toString().matches("[/A-Za-z0-9._+\\-]+")) throw new IOException("Select a simple Linux temporary directory using -Djava.io.tmpdir");
            Path v=dir.resolve("version.log");
            try { execute(List.of(script.toString(),"-version"),work,v,javaHome,120); }
            catch (IOException e) { throw new Unavailable(e.getMessage()); }
            if (!Files.readAllLines(v).contains("InterProScan version "+edition)) throw new Unavailable("Release mismatch. Inspect version.log.");
            Path query=work.resolve("queries.faa"), matches=work.resolve("matches.tsv");
            try (var in=MajiqIntrons.reader(fasta); var out=Files.newBufferedWriter(query)) { in.transferTo(out); }
            var cmd=new ArrayList<>(List.of(script.toString(),"-i",query.toString(),"-t","p","-f","TSV","-o",matches.toString(),
                    "-T",work.resolve("tmp").toString(),"-cpu",""+integer(o,"cpu",2,1,512),"-dp","-iprlookup"));
            if (bool(o,"goterms",true)) cmd.add("-goterms");
            if (bool(o,"pathways",true)) cmd.add("-pa");
            if (o.containsKey("applications")) {
                String apps=required(o,"applications");
                if (!apps.matches("[A-Za-z][A-Za-z0-9_-]*(,[A-Za-z][A-Za-z0-9_-]*)*")) throw new IOException("Supply comma-separated application names");
                cmd.addAll(List.of("-appl",apps));
            }
            manifest.put("argv",cmd);
            manifest.put("release",edition);
            execute(cmd,work,dir.resolve("scan.log"),javaHome,timeout);
            if (!Files.isRegularFile(matches)) throw new IOException("Missing original match TSV; inspect scan.log");
            Files.copy(matches,tsv);
        } finally { removeOwned(work); }
    }
}
