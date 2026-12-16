/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Original PSMC inference on a single individual's diploid observations. */
final class PsmcCli {
    private PsmcCli() { }

    static final String VERSION = "0.6.5-r67";
    private static final String HELP = """
            psmc infer-original --input OBSERVED.psmcfa[.gz] --out NEW [--exe /path/to/psmc]
                [--iterations N] [--max-time T] [--theta-rho R] [--pattern STRING] [--timeout-seconds N]
            Fit the original PSMC to binned diploid observations. Defaults: -N30 -t15 -r4 -p '4+5*3+4'.
            P025 used -N25 -t15 -r5 -p '4+25*2+4+6' and interpreted round 20.
            result.psmc retains every round; intervals.tsv contains the unscaled RS estimates.
            See docs/literature/psmc/ORIGINAL.md for runtime setup.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            out.print(PsmcTrajectory.HELP);
            return 0;
        }
        if (Set.of("trajectory","history","scrm-history").contains(args[0])) return PsmcTrajectory.run(args,out,err);
        if (!args[0].equals("infer-original")) {
            err.println("FAIL2. Unknown PSMC operation. See psmc --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","out","exe","iterations","max-time","theta-rho","pattern","timeout-seconds"));
            return VariantScoreAnalysis.execute("psmc",args[0],options,out,err,
                    (work,manifest,warnings) -> fit(options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See psmc --help.");
            return 2;
        }
    }

    static int intervals(String pattern) throws IOException {
        if (!pattern.matches("[1-9][0-9]*(?:\\*[1-9][0-9]*)?(?:\\+[1-9][0-9]*(?:\\*[1-9][0-9]*)?)*"))
            throw new IOException("Supply a PSMC interval pattern such as 4+25*2+4+6");
        int groups = 0;
        long total = 0;
        try {
            for (String term : pattern.split("\\+")) {
                String[] parts = term.split("\\*");
                int repeat = parts.length == 2 ? Integer.parseInt(parts[0]) : 1;
                int width = Integer.parseInt(parts[parts.length-1]);
                if (repeat > 255-groups) throw new IOException("PSMC permits at most 255 free groups");
                groups += repeat;
                total += (long) repeat * width;
            }
        } catch (NumberFormatException e) {
            throw new IOException("Out-of-range PSMC pattern integer");
        }
        if (total < 2 || total > Integer.MAX_VALUE)
            throw new IOException("PSMC requires at least two intervals representable by a signed integer");
        return (int) total;
    }

    private static String positive(Map<String,String> o,String key,String fallback) throws IOException {
        String s = o.getOrDefault(key,fallback);
        if (!s.matches("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?")
                || !(Double.parseDouble(s)>0) || !Double.isFinite(Double.parseDouble(s)))
            throw new IOException("Supply a positive finite decimal for --"+key);
        return s;
    }

    static long[] observations(Path input) throws IOException {
        long contigs = 0, homo = 0, hetero = 0, missing = 0;
        boolean hasData = false;
        try (var in = FollowupSupport.textReader(input)) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.startsWith(">")) {
                    if (line.substring(1).isBlank() || (contigs > 0 && !hasData))
                        throw new IOException("Empty PSMCFA header or record");
                    contigs++;
                    hasData = false;
                } else if (!line.isEmpty()) {
                    if (contigs == 0) throw new IOException("Expected a PSMCFA >contig header");
                    for (int i=0; i<line.length(); i++) {
                        switch (line.charAt(i)) {
                            case '0','A','a','C','c','G','g','T','t' -> homo++;
                            case '1','K','k','M','m','R','r','S','s','W','w','Y','y' -> hetero++;
                            case '2','N','n','B','b','D','d','H','h','V','v','.' -> missing++;
                            default -> throw new IOException("Unknown PSMCFA observation at column "+(i+1)+". Supply diploid bins such as K/T/N");
                        }
                    }
                    hasData = true;
                }
            }
        }
        if (!hasData || homo == 0 || hetero == 0)
            throw new IOException("A PSMC fit needs nonempty records with both homozygous and heterozygous observations");
        return new long[]{contigs,homo,hetero,missing};
    }

    private static void fit(Map<String,String> o, Path work, Map<String,Object> m, List<String> warnings) throws Exception {
        String pattern = o.getOrDefault("pattern","4+5*3+4");
        int states = intervals(pattern);
        int iterations = FollowupSupport.integer(o,"iterations",30,1,Integer.MAX_VALUE);
        String maxTime = positive(o,"max-time","15");
        String ratio = positive(o,"theta-rho","4");
        int timeout = FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path input = Path.of(FollowupSupport.required(o,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input)) throw new VariantScoreAnalysis.Unavailable("Restore the readable PSMCFA file "+input);
        long[] counts = observations(input);
        String exe = FollowupSupport.executable(o.getOrDefault("exe","psmc"));
        Path root = work.getParent();
        Path probe = root.resolve("runtime-probe.log");
        if (execute(List.of(exe),root,probe,30) != 1 || !Files.readAllLines(probe).contains("Version: "+VERSION))
            throw new IOException("Expected PSMC "+VERSION+". Verify --exe and inspect runtime-probe.log");
        m.put("provider","lh3/psmc "+VERSION);
        m.put("input_sha256",FollowupSupport.hash(input));
        if (Files.isRegularFile(Path.of(exe))) m.put("executable_sha256",FollowupSupport.hash(Path.of(exe)));
        m.put("contigs",counts[0]); m.put("homozygous_bins",counts[1]);
        m.put("heterozygous_bins",counts[2]); m.put("missing_bins",counts[3]);
        m.put("pattern",pattern); m.put("iterations",iterations);
        m.put("max_time",Double.parseDouble(maxTime)); m.put("initial_theta_rho",Double.parseDouble(ratio));
        Path result = work.resolve("result.psmc").toAbsolutePath();
        var cmd = List.of(exe,"-N",Integer.toString(iterations),"-t",maxTime,"-r",ratio,"-p",pattern,"-o",result.toString(),input.toString());
        int status = execute(cmd,root,root.resolve("upstream.log"),timeout);
        if (status != 0) throw new IOException("PSMC exited "+status+". Inspect upstream.log");
        PsmcReport.check(result,work.resolve("intervals.tsv"),iterations,states,counts,m,warnings);
    }
    private static int execute(List<String> command, Path cwd, Path log, int seconds) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(command).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start PSMC. Install "+VERSION+" and supply --exe /path/to/bin/psmc");
        }
        try {
            if (!child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("PSMC timed out. Inspect upstream.log and --timeout-seconds");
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
