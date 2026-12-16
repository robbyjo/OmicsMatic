/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Original Shi/Burch PESCA fits and posterior sampling for two GWAS populations. */
final class PescaCli {
    private PescaCli() { }

    static final String NEW = "version0.3-beta";
    static final String OLD = "v0.3-beta";
    static final Map<String,String> COMMITS = Map.of(NEW,"98e4d5e9c634052c6be1555e16f323d67b00ab5c",
            OLD,"c7a6f31d393a93ee7896046e6a4cce175d5f7cb6");
    static final List<String> LISTS = List.of("zscore1","zscore2","ld1","ld2");
    private static final List<String> PARAMETERS = List.of("sigmasq1","sigmasq2","totnsnp","nchain","nburn","nsample",
            "templ","temph","lambda","max-iter-fit","max-iter-post","f00","f01","f10","f11","p00","p01","p10","p11");
    private static final Set<String> OPTIONS;
    static {
        var keys = new java.util.HashSet<>(PARAMETERS);
        keys.addAll(LISTS);
        keys.addAll(List.of("out","exe","runtime-version","timeout-seconds"));
        OPTIONS = Set.copyOf(keys);
    }
    private static final String HELP = """
            pesca fit-original|posterior-original --zscore1 LIST --zscore2 LIST --ld1 LIST --ld2 LIST
                --sigmasq1 N*h2 --sigmasq2 N*h2 --totnsnp COUNT --exe PATH --out NEW
                [--runtime-version version0.3-beta|v0.3-beta] [--nburn N] [--nsample N]
                [--nchain N] [--templ X] [--temph X] [--lambda X] [--timeout-seconds N]
                [--max-iter-fit N | --max-iter-post N]
                [--f00 X --f01 X --f10 X --f11 X | --p00 X --p01 X --p10 X --p11 X]
            Lists contain one locus file per line, resolved relative to the list. Each population
            supplies the same variant IDs/positions/order and its own allele-coded Z scores and LD.
            Fit writes result.log with per-iteration class counts and MVB parameters. Posterior
            writes result.txt with probabilities for population 1 only, population 2 only and both.
            Use tools/literature/pesca_original_install.py for the external Linux executable.
            The default release tag is version0.3-beta. Probability-form priors require that tag.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            PescaNative.run(new String[]{"posterior-exact","--help"},out,err);
            return PescaSummary.run(new String[]{"summarize","--help"},out,err);
        }
        if (args[0].equals("posterior-exact")) return PescaNative.run(args,out,err);
        if (args[0].equals("summarize")) return PescaSummary.run(args,out,err);
        if (!Set.of("fit-original","posterior-original").contains(args[0])) {
            err.println("FAIL2. Unknown operation. See pesca --help.");
            return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            boolean fit = args[0].equals("fit-original");
            return VariantScoreAnalysis.execute("pesca",args[0],options,out,err,
                    (work, manifest, warnings) -> runOriginal(fit,options,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See pesca --help.");
            return 2;
        }
    }

    static List<String> parameters(boolean fit, String tag, Map<String,String> o) throws IOException {
        if (!COMMITS.containsKey(tag)) throw new IOException("Choose an exact --runtime-version listed in pesca --help");
        for (String key : List.of("sigmasq1","sigmasq2","totnsnp")) FollowupSupport.required(o,key);
        List<String> p = List.of("p00","p01","p10","p11");
        List<String> f = List.of("f00","f01","f10","f11");
        long np = p.stream().filter(o::containsKey).count();
        long nf = f.stream().filter(o::containsKey).count();
        if ((np != 0 && np != 4) || (nf != 0 && nf != 4) || (np != 0 && nf != 0))
            throw new IOException("Supply either four p parameters or four f parameters, or omit both groups for tag defaults");
        if (np == 4 && !tag.equals(NEW)) throw new IOException("Probability-form parameters require version0.3-beta");
        var result = new ArrayList<String>();
        double total = 0;
        for (String key : PARAMETERS) {
            if (!o.containsKey(key)) continue;
            String value = o.get(key);
            double x = numeric(value,"--"+key);
            if (Set.of("totnsnp","nchain","nburn","nsample","max-iter-fit","max-iter-post").contains(key)) {
                FollowupSupport.integer(o,key,1,key.equals("nburn") ? 0 : 1,Integer.MAX_VALUE);
            } else if (p.contains(key)) {
                if (!(x > 0 && x < 1)) throw new IOException("Class probabilities must lie strictly between zero and one");
                total += x;
            } else if (!f.contains(key) && (key.equals("lambda") ? x < 0 || x > 1 : x <= 0))
                throw new IOException("Invalid range for --"+key);
            result.add("--"+key.replace('-','_'));
            result.add(value);
        }
        if (np == 4 && Math.abs(total-1) > 1e-6) throw new IOException("Class probabilities must sum to one");
        if (nf == 4 && tag.equals(NEW)) result.addAll(List.of("--dist","mvb"));
        if (o.containsKey(fit ? "max-iter-post" : "max-iter-fit")) throw new IOException("Choose the iteration option matching this operation");
        if (numeric(o.getOrDefault("temph","1"),"--temph") < numeric(o.getOrDefault("templ","1"),"--templ"))
            throw new IOException("--temph must be at least --templ");
        return result;
    }

    private static final java.util.regex.Pattern NUMBER = java.util.regex.Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static double numeric(String text, String context) throws IOException {
        try {
            double x = Double.parseDouble(text);
            if (Double.isFinite(x) && NUMBER.matcher(text).matches()) return x;
        } catch (NumberFormatException ignored) { /* Report the offending value with context. */ }
        throw new IOException("Expected a finite decimal in "+context+": "+text);
    }

    private static void runOriginal(boolean fit, Map<String,String> o, Path work, Map<String,Object> manifest,
                                    List<String> warnings) throws Exception {
        String tag = o.getOrDefault("runtime-version",NEW);
        var params = parameters(fit,tag,o);
        var cmd = new ArrayList<>(List.of(FollowupSupport.executable(o.getOrDefault("exe","pesca")),
                "--mode",fit ? "fit" : "post","--out","result"));
        int seconds = FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var inputs = PescaLoci.load(o);
        inputs.stage(work,cmd,manifest);
        Path probe = work.getParent().resolve("runtime-probe.log");
        int status = execute(List.of(cmd.get(0)),work,probe,30);
        String usage = Files.readString(probe);
        if (status == 127 && usage.contains("shared libraries"))
            throw new VariantScoreAnalysis.Unavailable("PESCA cannot load its historical shared libraries. Build the selected release with pesca_original_install.py and supply that --exe");
        if (status != 1 || !usage.contains("--max_iter_post") || !usage.contains("--zscore1") || !usage.contains("--sigmasq2")
                || usage.contains("--p01") != tag.equals(NEW))
            throw new IOException("Executable did not report the expected "+tag+" option signature. Verify --exe and --runtime-version");
        manifest.put("provider","PESCA "+tag);
        manifest.put("corresponding_source_commit",COMMITS.get(tag));
        manifest.put("edition_check","original option signature");
        if (Files.isRegularFile(Path.of(cmd.get(0)))) manifest.put("executable_sha256",FollowupSupport.hash(Path.of(cmd.get(0))));
        cmd.addAll(params);
        Path log = work.getParent().resolve("upstream.log");
        int code = execute(cmd,work,log,seconds);
        if (code != 0) throw new IOException("PESCA exited "+code+". Inspect upstream.log; confirm ordered loci, LD and the model parameters");
        int rows = inputs.verifyOutput(work,fit,o);
        manifest.put("loci",inputs.regions());
        manifest.put("input_variants",inputs.sites());
        manifest.put("result_rows",rows);
        if (fit) warnings.add("Fit finished for the supplied regions. Check the trace in result.log before choosing genome-wide priors.");
        for (String key : LISTS) Files.delete(work.resolve(key+".list"));
    }

    private static int execute(List<String> args, Path work, Path log, int seconds) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(args).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start PESCA. Install the selected tag with pesca_original_install.py and supply --exe PATH");
        }
        try {
            if (!child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("PESCA timed out. Inspect upstream.log and adjust --timeout-seconds");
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
