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

/** Runs the separately installed Oxford simulator in an isolated output directory. */
final class Hapgen2Original {
    private static final String VERSION = "Welcome to HAPGEN_v2.2.0 (01/04/2011)";
    static final String HELP = """
            hapgen2 simulate-original --haps HAPS --legend LEGEND --map MAP --risk-loci FILE --out NEW
              [--controls N --cases N --ne N --theta X --start BP --end BP --tags FILE]
              [--no-haps-output true|false --no-gens-output true|false --gzip true|false]
              [--snp-summary true|false --exe FILE --timeout-seconds N]
            Risk file header: position risk_allele heterozygote_rr homozygote_rr.
            For controls alone specify --cases 0 and an explicit segregating dummy locus, as in P076.
            Original Oxford 2.2.0 sets its own seed. Runs begun in the same second can coincide.
            Configure an authorized private executable via --exe or HAPGEN2_BINARY; see docs/literature/hapgen2/ORIGINAL.md.
            """;
    private static final Set<String> OPTIONS = Set.of("haps","legend","map","risk-loci","out","controls","cases",
            "ne","theta","start","end","tags","no-haps-output","no-gens-output","gzip","snp-summary","exe","timeout-seconds");

    private Hapgen2Original() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP); out.print(Hapgen2Native.HELP); out.print(Hapgen2Traits.HELP); return 0;
        }
        if (args[0].equals("prepare") || args[0].equals("audit")) return Hapgen2Native.run(args,out,err);
        if (args[0].equals("traits")) return Hapgen2Traits.run(args,out,err);
        if (!args[0].equals("simulate-original")) { err.println("FAIL2. See hapgen2 --help for supported operations."); return 2; }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) { out.print(HELP); return 0; }
        try {
            Map<String,String> options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            return VariantScoreAnalysis.execute("hapgen2",args[0],options,out,err,
                    (work,manifest,warnings) -> simulate(options,work,manifest,warnings));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See hapgen2 simulate-original --help."); return 2; }
    }

    private static Path input(Map<String,String> options, String key) throws IOException {
        Path file = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable "+key+" file "+file);
        return file;
    }

    private static Path executable(Map<String,String> options) throws IOException {
        String configured = options.getOrDefault("exe",System.getenv("HAPGEN2_BINARY"));
        if (configured != null && !configured.isBlank()) {
            Path path = Path.of(configured).toAbsolutePath().normalize();
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
        } else {
            String search = System.getenv("PATH");
            if (search != null) for (String dir : search.split(java.util.regex.Pattern.quote(java.io.File.pathSeparator))) {
                if (dir.isBlank()) continue;
                Path path = Path.of(dir,"hapgen2").toAbsolutePath().normalize();
                if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Supply an authorized Oxford HAPGEN2 2.2.0 executable with --exe FILE or HAPGEN2_BINARY; the published binaries target Linux x86-64 and Intel macOS");
    }

    private static int launch(List<String> command, Path work, Path log, int seconds) throws IOException, InterruptedException {
        Process process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if (!process.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException("HAPGEN2 timed out after "+seconds+" seconds; inspect "+log.getFileName());
            return process.exitValue();
        } finally {
            if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
        }
    }

    private static void simulate(Map<String,String> o, Path work, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path exe = executable(o);
        Path version = work.getParent().resolve("version.log");
        if (launch(List.of(exe.toString()),work,version,20) != 0 || !Files.readString(version).contains(VERSION))
            throw new IOException("Expected Oxford HAPGEN2 2.2.0. Inspect version.log and supply its original executable");
        manifest.put("original_version","2.2.0"); manifest.put("original_executable_sha256",FollowupSupport.hash(exe));
        Path haps = input(o,"haps"), legend = input(o,"legend"), map = input(o,"map"), risk = input(o,"risk-loci");
        int controls = FollowupSupport.integer(o,"controls",1,0,Integer.MAX_VALUE/3);
        int cases = FollowupSupport.integer(o,"cases",1,0,Integer.MAX_VALUE/3);
        if (controls == 0 && cases == 0) throw new IOException("Request at least one simulated case or control");
        int start = FollowupSupport.integer(o,"start",0,0,Integer.MAX_VALUE);
        int end = FollowupSupport.integer(o,"end",500000000,1,Integer.MAX_VALUE);
        if (end <= start) throw new IOException("The upper interval endpoint must exceed the lower endpoint");
        boolean noHaps = FollowupSupport.bool(o,"no-haps-output",false), noGens = FollowupSupport.bool(o,"no-gens-output",false);
        if (noHaps && noGens && !o.containsKey("tags")) throw new IOException("Enable haplotype or genotype output, or supply --tags");
        boolean gzip = FollowupSupport.bool(o,"gzip",false);
        String suffix = gzip ? ".gz" : "";
        var command = new ArrayList<>(List.of(exe.toString(),"-h",haps.toString(),"-l",legend.toString(),"-m",map.toString(),
                "-o","result"+suffix,"-n",Integer.toString(controls),Integer.toString(cases),"-dl"));
        var positions = new HashSet<Integer>();
        try (var in = FollowupSupport.textReader(risk)) {
            String first = in.readLine();
            if (first == null || !first.strip().replaceAll("\\s+"," ").equals("position risk_allele heterozygote_rr homozygote_rr"))
                throw new IOException("Expected risk-loci header: position risk_allele heterozygote_rr homozygote_rr");
            for (String line; (line=in.readLine())!=null;) {
                String[] f = line.strip().split("\\s+");
                if (f.length!=4) throw new IOException("Each risk locus needs position, 0/1 allele and two finite relative risks");
                int bp=Integer.parseInt(f[0]);
                if (bp<1 || bp<start || bp>end || !positions.add(bp)) throw new IOException("Repeated or out-of-interval risk position "+bp);
                if (!f[1].equals("0") && !f[1].equals("1")) throw new IOException("Risk allele must be encoded as 0 or 1");
                for (int i=2;i<4;i++) if (!Double.isFinite(Double.parseDouble(f[i])) || Double.parseDouble(f[i])<0)
                    throw new IOException("Risk allele effects must be finite and nonnegative");
                command.addAll(List.of(f));
            }
        }
        if (positions.isEmpty()) throw new IOException("No risk locus supplied. For a controls-only benchmark specify an explicit dummy locus from the selected interval");
        Map<String,Object> reference = Hapgen2Tables.reference(haps,legend,map,start,end,positions);
        manifest.put("reference",reference);
        var hashes = new java.util.LinkedHashMap<String,String>();
        for (String key : List.of("haps","legend","map","risk-loci","tags")) {
            if (o.containsKey(key)) hashes.put(key,FollowupSupport.hash(input(o,key)));
        }
        manifest.put("input_sha256",hashes);
        if (o.containsKey("start") || o.containsKey("end")) command.addAll(List.of("-int",Integer.toString(start),Integer.toString(end)));
        if (o.containsKey("ne")) command.addAll(List.of("-Ne",Integer.toString(FollowupSupport.integer(o,"ne",11418,1,Integer.MAX_VALUE))));
        if (o.containsKey("theta")) {
            double theta = FollowupSupport.number(o,"theta",0);
            if (theta<0) throw new IOException("Supply a nonnegative theta or omit --theta for the original estimated value");
            command.addAll(List.of("-theta",Double.toString(theta)));
        }
        int tagCount=-1;
        if (o.containsKey("tags")) {
            Path tags=input(o,"tags"); tagCount=Hapgen2Tables.tags(tags,legend,start,end);
            command.addAll(List.of("-t",tags.toString()));
        }
        if (noGens) command.add("-no_gens_output");
        if (noHaps) command.add("-no_haps_output");
        if (FollowupSupport.bool(o,"snp-summary",false)) command.add("-output_snp_summary");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path log=work.getParent().resolve("upstream.log");
        manifest.put("command",List.copyOf(command));
        if (launch(command,work,log,timeout)!=0) throw new IOException("Original HAPGEN2 did not finish successfully. Inspect upstream.log for the original diagnostic and check selected loci and reference haplotypes");
        int markers=(Integer)reference.get("interval_markers");
        Hapgen2Tables.outputs(work,suffix,noHaps,noGens,markers,controls,cases,tagCount);
        Path summary=work.resolve("result"+suffix+".summary");
        if (!Files.isRegularFile(summary)) throw new IOException("Missing original summary; inspect upstream.log");
        String reported=Files.readString(summary);
        if (!reported.contains(VERSION) || !reported.contains("Have a nice day!")) throw new IOException("Original summary is incomplete; inspect upstream.log");
        var seed=reported.lines().filter(s->s.contains("Random seed set to ")).map(String::strip).findFirst();
        if (seed.isPresent()) manifest.put("original_reported_seed",seed.get());
        warnings.add("HAPGEN2 2.2.0 selects its own seed by wall-clock second. Independent replicates started in the same second can coincide. Check the seed in "+summary.getFileName()+".");
    }
}
