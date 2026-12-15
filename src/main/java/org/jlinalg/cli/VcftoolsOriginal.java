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
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class VcftoolsOriginal {
    private VcftoolsOriginal() {}
    private static final Set<String> VERSIONS = Set.of("0.1.13", "0.1.15", "0.1.16", "0.1.17");
    static final String HELP = """
            vcftools fst-original --input FILE --pop1 GROUP1 --pop2 GROUP2 [--window BP [--step BP]]
            vcftools pi-original --input FILE [--keep GROUP] [--window BP [--step BP]]
            vcftools filter-original --input FILE [--maf F] [--max-missing F]
            vcftools ld-original --input FILE --mode genotype|haplotype [--keep GROUP]
                       [--min-r2 F] [--ld-window N] [--ld-window-bp BP]
            Every operation requires --out NEW_DIR, --executable FILE and --runtime-version 0.1.13|0.1.15|0.1.16|0.1.17.
            Input is a plain or gzip-compressed VCF. Each group file contains one literal sample ID per line.
            With no window the FST and pi commands report individual sites. Window bounds are inclusive.
            --max-missing is the minimum fraction of called chromosome copies. --min-r2 is the original LD output threshold.
            Supply the users' own VCFtools installation; --timeout-seconds defaults to 86400.
            A completed analysis retains the original result.* table, upstream log and software provenance.
            See WARNINGS.md for unavailable prerequisites (exit 3) or a failed analysis (exit 2).
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.stream(args).anyMatch(a -> a.equals("--help") || a.equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            String operation = args[0];
            var allowed = new HashSet<>(Set.of("input","out","executable","runtime-version","timeout-seconds"));
            allowed.addAll(switch (operation) {
                case "fst-original" -> Set.of("pop1","pop2","window","step");
                case "pi-original" -> Set.of("keep","window","step");
                case "filter-original" -> Set.of("maf","max-missing");
                case "ld-original" -> Set.of("keep","mode","min-r2","ld-window","ld-window-bp");
                default -> throw new IllegalArgumentException("Choose fst-original, pi-original, filter-original or ld-original");
            });
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("VCFtools", operation, opts, out, err,
                    (stage, manifest, warnings) -> execute(operation, opts, stage, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See vcftools --help.");
            return 2;
        }
    }

    private static Path file(Map<String,String> opts, String option) throws IOException {
        String value = opts.get(option);
        if (value != null) {
            Path p = Path.of(value).toAbsolutePath().normalize();
            if (Files.isRegularFile(p) && Files.isReadable(p)) return p;
        }
        throw new VariantScoreAnalysis.Unavailable("Supply a readable file with --" + option);
    }

    private static void includeFile(List<String> command, Map<String,String> opts, Map<String,Object> manifest,
                                    String key, String upstream) throws IOException {
        Path p = file(opts,key);
        manifest.put(key + "_sha256", FollowupSupport.hash(p));
        command.addAll(List.of(upstream,p.toString()));
    }

    private static void fraction(List<String> command, Map<String,String> opts, String key) {
        if (!opts.containsKey(key)) return;
        String text = opts.get(key);
        double number = Double.parseDouble(text);
        if (!Double.isFinite(number) || number < 0 || number > 1 || !text.matches("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
            throw new IllegalArgumentException("--" + key + " requires a decimal fraction from 0 to 1");
        }
        command.addAll(List.of("--"+key,text));
    }

    private static void integer(List<String> command, Map<String,String> opts, String key, String flag) {
        if (opts.containsKey(key)) {
            int n = FollowupSupport.integer(opts,key,1,1,Integer.MAX_VALUE);
            command.addAll(List.of(flag,Integer.toString(n)));
        }
    }

    private static String operationArgs(String op, Map<String,String> opts, List<String> cmd,
                                        Map<String,Object> manifest) throws IOException {
        if (opts.containsKey("keep")) includeFile(cmd,opts,manifest,"keep","--keep");
        if (op.equals("filter-original")) {
            if (!opts.containsKey("maf") && !opts.containsKey("max-missing")) throw new IOException("Select --maf or --max-missing");
            fraction(cmd,opts,"maf");
            fraction(cmd,opts,"max-missing");
            cmd.addAll(List.of("--recode","--recode-INFO-all"));
            return "recode.vcf";
        }
        if (op.equals("ld-original")) {
            String mode = FollowupSupport.required(opts,"mode");
            boolean genotype = mode.equals("genotype");
            if (!genotype && !mode.equals("haplotype")) throw new IOException("Select --mode genotype or haplotype");
            cmd.add(genotype ? "--geno-r2" : "--hap-r2");
            integer(cmd,opts,"ld-window","--ld-window");
            integer(cmd,opts,"ld-window-bp","--ld-window-bp");
            fraction(cmd,opts,"min-r2");
            return genotype ? "geno.ld" : "hap.ld";
        }
        boolean fst = op.equals("fst-original");
        if (fst) {
            includeFile(cmd,opts,manifest,"pop1","--weir-fst-pop");
            includeFile(cmd,opts,manifest,"pop2","--weir-fst-pop");
        }
        if (!opts.containsKey("window")) {
            if (opts.containsKey("step")) throw new IOException("Supply --window when specifying --step");
            if (!fst) cmd.add("--site-pi");
            return fst ? "weir.fst" : "sites.pi";
        }
        integer(cmd,opts,"window",fst ? "--fst-window-size" : "--window-pi");
        integer(cmd,opts,"step",fst ? "--fst-window-step" : "--window-pi-step");
        return fst ? "windowed.weir.fst" : "windowed.pi";
    }

    private static int process(List<String> cmd, Path stage, Path log, int timeout) throws Exception {
        ProcessBuilder builder = new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("LC_ALL","C");
        Process child;
        try {
            child = builder.start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Unable to start --executable. Restore a compatible VCFtools installation");
        }
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("VCFtools timed out. Increase --timeout-seconds or provide more resources");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                child.destroyForcibly();
                child.waitFor();
            }
        }
    }

    private static void execute(String operation, Map<String,String> opts, Path stage, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Path input = file(opts,"input");
        String version = FollowupSupport.required(opts,"runtime-version");
        if (!VERSIONS.contains(version)) throw new IOException("Select an admitted --runtime-version from 0.1.13, 0.1.15, 0.1.16 or 0.1.17");
        var command = new ArrayList<String>();
        Path executable = file(opts,"executable").toRealPath();
        if (!Files.isExecutable(executable)) throw new VariantScoreAnalysis.Unavailable("Supply an executable VCFtools binary with --executable");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        command.add(executable.toString());
        try (var stream = Files.newInputStream(input)) {
            command.add(stream.read() == 0x1f && stream.read() == 0x8b ? "--gzvcf" : "--vcf");
        }
        command.add(input.toString());
        String extension = operationArgs(operation,opts,command,manifest);
        command.addAll(List.of("--out","result"));
        manifest.put("input_sha256",FollowupSupport.hash(input));
        manifest.put("executable_sha256",FollowupSupport.hash(executable));
        manifest.put("requested_release",version);
        manifest.put("executable_path",executable.toString());
        String versionFlag = version.equals("0.1.13") ? "--help" : "--version";
        Path versionLog = stage.resolve("version.log");
        int versionExit = process(List.of(executable.toString(),versionFlag),stage,versionLog,Math.min(timeout,30));
        String banner;
        try (var lines = Files.lines(versionLog)) {
            banner = lines.map(String::strip).filter(line -> !line.isEmpty()).findFirst().orElse("");
        }
        if (versionExit != 0 || !(banner.equals("VCFtools ("+version+")") || banner.equals("VCFtools (v"+version+")"))) {
            throw new VariantScoreAnalysis.Unavailable("Select VCFtools "+version+" with --executable. First banner line was '"+banner+"'");
        }
        manifest.put("runtime_banner",banner);
        manifest.put("command",command);
        Path console = stage.resolve("upstream.log");
        int exit = process(command,stage,console,timeout);
        String problem = null;
        try (var lines = Files.newBufferedReader(console)) {
            for (String line; (line=lines.readLine())!=null;) {
                String trimmed = line.strip();
                if (trimmed.startsWith("Error:") || trimmed.contains("terminated")) problem = trimmed;
                if (trimmed.startsWith("Warning:") || trimmed.contains("Only using ")) warnings.add(trimmed);
            }
        }
        if (exit != 0 || problem != null) {
            throw new IOException("Original VCFtools exited "+exit+(problem == null ? "" : ". "+problem)
                    +". Check the named input and runtime; for failed LD use a verified LD-capable installation");
        }
        Path table = stage.resolve("result."+extension);
        if (!Files.isRegularFile(table)) throw new IOException("Original VCFtools did not produce "+table.getFileName());
        long count = 0, undefined = 0;
        try (var reader = Files.newBufferedReader(table)) {
            String header;
            do { header=reader.readLine(); } while (header != null && header.startsWith("##"));
            String first = extension.equals("recode.vcf") ? "#CHROM\tPOS\t" :
                    extension.endsWith(".ld") ? "CHR\tPOS1\tPOS2\t" : "CHROM\t";
            if (header == null || !header.startsWith(first)) throw new IOException("Unexpected header in original "+table.getFileName());
            int columns = header.split("\t",-1).length;
            for (String line; (line=reader.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if (fields.length != columns) throw new IOException("Incomplete row in original "+table.getFileName());
                count++;
                if (!extension.equals("recode.vcf")) {
                    for (int i=1;i<fields.length;i++) {
                        String field=fields[i].toLowerCase(Locale.ROOT);
                        if (field.equals("nan") || field.equals("-nan") || field.equals("inf") || field.equals("-inf")) {
                            undefined++; break;
                        }
                    }
                }
            }
        }
        manifest.put("result_file",table.getFileName().toString());
        manifest.put("result_rows",count);
        manifest.put("rows_with_nonfinite_values",undefined);
        manifest.put("result_sha256",FollowupSupport.hash(table));
        if (count==0) warnings.add("Original VCFtools returned an empty table. Review retained loci, sample groups, filters and window settings.");
        if (undefined>0) warnings.add("Original VCFtools returned nonfinite estimates in "+undefined+" rows. Review missing alleles and population variation before interpreting these values.");
    }
}
