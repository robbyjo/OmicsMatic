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

/** Retrospective positional enrichment using supplied motifs and observed sequences. */
final class CentrimoCli {
    private CentrimoCli() { }

    static final String VERSION = "5.5.9";
    private static final String HELP = """
            centrimo analyze-original --sequences PEAKS.fa --motifs SUPPLIED.meme --out NEW
                [--control CONTROL.fa] [--background MODEL] [--motif-ids IDS.txt]
                [--local true|false] [--score BITS] [--ethresh EVALUE] [--sequence-length N]
                [--min-region N] [--max-region N] [--flip true|false] [--norc true|false]
                [--motif-pseudo N] [--exe PATH] [--timeout-seconds N]
            Invoke the original MEME Suite 5.5.9 CentriMo on observed FASTA regions with
            supplied motifs. The default tests central enrichment; --local true also tests
            off-center regions. Control FASTA adds relative-enrichment tests. See
            docs/literature/centrimo/ORIGINAL.md for inputs, edition and report conventions.
            Produces centrimo.tsv, site_counts.txt and the complete original centrimo.html.
            """;
    private static final Set<String> OPTIONS = Set.of("out","sequences","motifs","control","background","motif-ids",
            "local","score","ethresh","sequence-length","min-region","max-region","flip","norc","motif-pseudo","exe","timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return CentrimoSites.run(new String[]{"enrich-sites","--help"},out,err);
        }
        if (args[0].equals("enrich-sites")) return CentrimoSites.run(args,out,err);
        if (!args[0].equals("analyze-original")) {
            err.println("FAIL2. Unknown operation. See centrimo --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("centrimo",args[0],options,out,err,
                    (work,manifest,warnings) -> original(options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See centrimo --help.");
            return 2;
        }
    }

    private static Path file(String key, Map<String,String> o, Map<String,Object> manifest) throws IOException {
        Path p = Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new VariantScoreAnalysis.Unavailable("Restore the readable --"+key+" input "+p);
        if (Files.size(p) == 0) throw new IOException("Empty --"+key+" input "+p);
        manifest.put(key+"_sha256",FollowupSupport.hash(p));
        return p;
    }

    static List<String> flags(Map<String,String> o) throws IOException {
        var args = new ArrayList<String>();
        for (String key : List.of("local","flip","norc")) {
            String val = o.getOrDefault(key,"false");
            if (!Set.of("true","false").contains(val)) throw new IOException("--"+key+" expects true or false");
            if (val.equals("true")) args.add("--"+key);
        }
        for (String key : List.of("score","ethresh","motif-pseudo")) {
            if (!o.containsKey(key)) continue;
            String val = o.get(key);
            double x;
            try { x = Double.parseDouble(val); } catch (NumberFormatException ex) { throw new IOException("Expected a decimal for --"+key); }
            if (!Double.isFinite(x) || !val.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")
                    || (!key.equals("score") && x < 0)) throw new IOException("Invalid number for --"+key);
            args.addAll(List.of("--"+key,val));
        }
        var names = Map.of("sequence-length","--seqlen","min-region","--minreg","max-region","--maxreg");
        for (String key : List.of("sequence-length","min-region","max-region")) {
            if (o.containsKey(key)) args.addAll(List.of(names.get(key),Integer.toString(FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE))));
        }
        if (o.containsKey("min-region") && o.containsKey("max-region")
                && Integer.parseInt(o.get("min-region")) > Integer.parseInt(o.get("max-region")))
            throw new IOException("--min-region exceeds --max-region");
        return args;
    }

    private static void original(Map<String,String> o, Path work, Map<String,Object> m, List<String> warnings) throws Exception {
        String exe = FollowupSupport.executable(o.getOrDefault("exe","centrimo"));
        var args = new ArrayList<>(List.of(exe,"--oc",work.toAbsolutePath().toString()));
        args.addAll(flags(o));
        int timeout = FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var seq = file("sequences",o,m);
        var motif = file("motifs",o,m);
        for (String key : List.of("control","background")) {
            if (o.containsKey(key)) args.addAll(List.of(key.equals("control") ? "--neg" : "--bfile",file(key,o,m).toString()));
        }
        if (o.containsKey("motif-ids")) {
            var selects = new HashSet<String>();
            for (String id : Files.readAllLines(file("motif-ids",o,m))) {
                if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(c -> Character.isWhitespace(c) || "*?[]\\".indexOf(c)>=0)
                        || !selects.add(id)) throw new IOException("Supply one distinct literal motif ID per line in --motif-ids");
                args.addAll(List.of("--inc",id));
            }
        }
        args.addAll(List.of(seq.toString(),motif.toString()));
        Path root = work.getParent();
        Path probe = root.resolve("runtime-probe.log");
        int status = execute(List.of(exe,"--version"),root,probe,30);
        if (status != 0 || !Files.readString(probe).strip().equals(VERSION))
            throw new IOException("Expected CentriMo "+VERSION+"; inspect runtime-probe.log and verify --exe");
        m.put("provider","Original MEME Suite CentriMo "+VERSION);
        if (Files.isRegularFile(Path.of(exe))) m.put("executable_sha256",FollowupSupport.hash(Path.of(exe)));
        Path log = root.resolve("upstream.log");
        status = execute(args,root,log,timeout);
        if (status != 0) throw new IOException("CentriMo exited "+status+". Inspect upstream.log for the original error");
        CentrimoReport.check(work,o.containsKey("control"),m,warnings);
        try (var reader = Files.newBufferedReader(log)) {
            int n = 0;
            for (String line; (line=reader.readLine()) != null;) {
                String lower = line.stripLeading().toLowerCase(java.util.Locale.ROOT);
                if (lower.startsWith("warning") && ++n <= 6) warnings.add(line.strip());
            }
            if (n > 6) warnings.add("See upstream.log for "+(n-6)+" additional warnings.");
        }
    }

    private static int execute(List<String> command, Path cwd, Path log, int seconds) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start CentriMo. Install MEME Suite "+VERSION+" and supply --exe /path/to/bin/centrimo");
        }
        try {
            if (!child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("CentriMo timed out. Inspect upstream.log and --timeout-seconds");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                child.descendants().forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
            }
        }
    }
}
