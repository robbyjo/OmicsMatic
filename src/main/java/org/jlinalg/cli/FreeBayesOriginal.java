/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.TimeUnit;

/** Upstream diploid, haploid and pooled FreeBayes calls on coordinate-sorted BAMs. */
final class FreeBayesOriginal {
    private FreeBayesOriginal() {}

    private static final List<String> SWITCHES = List.of("only-use-input-alleles", "report-monomorphic",
            "standard-filters", "pooled-discrete", "pooled-continuous");
    private static final List<String> COUNTS = List.of("min-alternate-count", "min-coverage", "min-mapping-quality",
            "min-base-quality", "haplotype-length");
    private static final String BIOCONDA_132 = "181f29a7c485f54176559469a5a53a9765e4013562dfbc2f84afb7e2f618ab0d";
    private static final String INSTALL = "Use tools/literature/freebayes_original_setup.py to install the selected release privately, then supply --executable";
    static final String HELP = """
        freebayes call-original --runtime-version 1.3.2|1.3.4 --executable PATH --reference ref.fa
          --bam alignment.bam [--bam second.bam ...] --out NEW_DIRECTORY
          [--bam-list FILE] [--region CONTIG:START-END | --targets intervals.bed]
          [--variant-input known.vcf.gz] [--only-use-input-alleles] [--report-monomorphic]
          [--ploidy N] [--pooled-discrete | --pooled-continuous] [--standard-filters]
          [--min-alternate-fraction N] [--min-alternate-count N] [--min-coverage N]
          [--min-mapping-quality N] [--min-base-quality N] [--haplotype-length N] [--timeout-seconds N]
        FreeBayes uses zero-based, half-open regions and BED targets. Provide a FASTA .fai and indexed regional BAMs.
        Known variants require bgzip VCF and a .tbi index. --variant-input allows additional de novo calls.
        --only-use-input-alleles restricts candidate alleles. --standard-filters passes the upstream -0 switch.
        A BAM list has one path per line, relative to that list. Read groups and sample names remain in the BAM.
        Calls retain genuine REF, ALT, GT and allele depths. Inspect calls.vcf, upstream.log, WARNINGS.md when present.
        Exit 3 signals unavailable prerequisites or no output records. Exit 2 identifies invalid inputs or caller failure.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            List<String> bams = new ArrayList<>();
            Map<String,String> options = parse(args, bams);
            return VariantScoreAnalysis.execute("FreeBayes", "call-original", options, out, err,
                    (work, manifest, warnings) -> call(options, bams, work, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See freebayes call-original --help.");
            return 2;
        }
    }

    static Map<String,String> parse(String[] args, List<String> bams) {
        Set<String> keys = new HashSet<>(List.of("out", "runtime-version", "executable", "reference", "bam-list",
                "region", "targets", "variant-input", "ploidy", "min-alternate-fraction", "timeout-seconds"));
        keys.addAll(COUNTS);
        keys.addAll(SWITCHES);
        List<String> single = new ArrayList<>();
        for (int i = 0; i < args.length; i++) {
            String flag = args[i];
            if (!flag.startsWith("--")) throw new IllegalArgumentException("Expected an option, received " + flag);
            String key = flag.substring(2);
            boolean hasValue = i+1 < args.length && !args[i+1].startsWith("--");
            if (key.equals("bam")) {
                if (!hasValue || args[i+1].isBlank()) throw new IllegalArgumentException("--bam requires a path");
                bams.add(args[++i]);
            } else {
                single.add(flag);
                if (hasValue) single.add(args[++i]);
                else if (SWITCHES.contains(key)) single.add("true");
            }
        }
        return FollowupSupport.options(single.toArray(String[]::new), keys);
    }

    private static Path file(String value) throws IOException {
        Path path = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new VariantScoreAnalysis.Unavailable("Restore the readable file " + path);
        return path;
    }

    static List<String> settings(Map<String,String> o) throws IOException {
        List<String> args = new ArrayList<>();
        if (o.containsKey("region") && o.containsKey("targets"))
            throw new IOException("Select one region or a BED targets file");
        if (FollowupSupport.bool(o, "only-use-input-alleles", false) && !o.containsKey("variant-input"))
            throw new IOException("--only-use-input-alleles requires --variant-input");
        if (FollowupSupport.bool(o, "pooled-discrete", false) && FollowupSupport.bool(o, "pooled-continuous", false))
            throw new IOException("Choose a single pooled calling model");
        for (String key : SWITCHES) if (FollowupSupport.bool(o, key, false)) args.add("--" + key);
        if (o.containsKey("ploidy"))
            args.addAll(List.of("--ploidy", Integer.toString(FollowupSupport.integer(o,"ploidy",2,1,Integer.MAX_VALUE))));
        for (String key : COUNTS) if (o.containsKey(key))
            args.addAll(List.of("--" + key, Integer.toString(FollowupSupport.integer(o,key,0,0,Integer.MAX_VALUE))));
        if (o.containsKey("min-alternate-fraction")) {
            double fraction = FollowupSupport.number(o,"min-alternate-fraction",0);
            if (fraction < 0 || fraction > 1) throw new IOException("--min-alternate-fraction must be in [0,1]");
            args.addAll(List.of("--min-alternate-fraction",o.get("min-alternate-fraction")));
        }
        if (o.containsKey("region")) args.addAll(List.of("--region", FollowupSupport.required(o,"region")));
        return args;
    }

    private static void execute(List<String> args, Path working, Path stdout, Path stderr, int timeout)
            throws IOException, InterruptedException {
        Process process = new ProcessBuilder(args).directory(working.toFile())
                .redirectOutput(stdout.toFile()).redirectError(stderr.toFile()).start();
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("FreeBayes timed out. Inspect upstream.log and increase --timeout-seconds if needed");
            if (process.exitValue() != 0)
                throw new IOException("FreeBayes exited " + process.exitValue() + ". Inspect " + stderr.getFileName());
        } finally {
            if (process.isAlive()) {
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    private static List<Path> alignments(List<String> values, Map<String,String> o, Map<String,String> hashes)
            throws IOException {
        List<Path> inputs = new ArrayList<>();
        for (String value : values) inputs.add(file(value));
        if (o.containsKey("bam-list")) {
            Path list = file(o.get("bam-list"));
            hashes.put(list.toString(),FollowupSupport.hash(list));
            for (String line : Files.readAllLines(list)) {
                if (!line.isBlank()) inputs.add(file(list.getParent().resolve(line).toString()));
            }
        }
        if (inputs.isEmpty()) throw new IOException("Provide a coordinate-sorted BAM with --bam or --bam-list");
        Set<Path> seen = new HashSet<>();
        boolean indexedAccess = o.containsKey("region") || o.containsKey("targets");
        for (Path bam : inputs) {
            if (!seen.add(bam.toRealPath())) throw new IOException("BAM was supplied more than once: " + bam);
            hashes.put(bam.toString(),FollowupSupport.hash(bam));
            if (indexedAccess) {
                String path = bam.toString();
                int suffix = path.toLowerCase(java.util.Locale.ROOT).endsWith(".bam") ? path.length()-4 : path.length();
                Path index = List.of(Path.of(path+".bai"),Path.of(path.substring(0,suffix)+".bai"),Path.of(path+".csi"),
                                Path.of(path.substring(0,suffix)+".csi")).stream().filter(Files::isRegularFile).findFirst()
                        .orElseThrow(() -> new VariantScoreAnalysis.Unavailable("Run samtools index on " + bam + " for regional calling"));
                hashes.put(index.toString(), FollowupSupport.hash(index));
            }
        }
        return inputs;
    }

    private static void call(Map<String,String> o, List<String> bams, Path w, Map<String,Object> manifest,
                             List<String> warnings) throws Exception {
        String version = FollowupSupport.required(o,"runtime-version");
        if (!Set.of("1.3.2","1.3.4").contains(version)) throw new IOException("Select FreeBayes 1.3.2 or 1.3.4");
        List<String> args = settings(o);
        if (!o.containsKey("executable")) throw new VariantScoreAnalysis.Unavailable(INSTALL);
        Path exe = file(o.get("executable"));
        if (!Files.isExecutable(exe)) throw new VariantScoreAnalysis.Unavailable(INSTALL);
        Path log = w.getParent().resolve("upstream.log");
        Path banner = w.getParent().resolve("version.log");
        execute(List.of(exe.toString(),"--version"), w, banner, log, 30);
        String identity = Files.readString(banner).strip().replaceAll("\\s+", " ");
        boolean packagedPatch = version.equals("1.3.2") && identity.equals("version: v1.3.2-dirty")
                && FollowupSupport.hash(exe).equals(BIOCONDA_132);
        if (!identity.equals("version: v"+version) && !packagedPatch)
            throw new VariantScoreAnalysis.Unavailable("Selected " + version + " but the program reported " + identity + ". " + INSTALL);
        manifest.put("reported_version", identity);
        if (packagedPatch) warnings.add("The selected Bioconda 1.3.2 build carries its documented qcfail.diff change. Reads marked as failing quality checks can differ from the unpatched tag. See ORIGINAL.md.");
        Map<String,String> hashes = new LinkedHashMap<>();
        Path reference = file(FollowupSupport.required(o,"reference"));
        Path fai = file(reference+".fai");
        hashes.put(reference.toString(),FollowupSupport.hash(reference));
        hashes.put(fai.toString(),FollowupSupport.hash(fai));
        List<String> command = new ArrayList<>(List.of(exe.toString(),"--fasta-reference",reference.toString()));
        command.addAll(args);
        for (String key : List.of("targets","variant-input")) if (o.containsKey(key)) {
            Path source = file(o.get(key));
            hashes.put(source.toString(), FollowupSupport.hash(source));
            if (key.equals("variant-input")) {
                Path index = file(source+".tbi");
                hashes.put(index.toString(), FollowupSupport.hash(index));
            }
            command.addAll(List.of("--"+key,source.toString()));
        }
        for (Path input : alignments(bams,o,hashes)) command.addAll(List.of("--bam",input.toString()));
        manifest.put("caller_input_sha256", hashes);
        manifest.put("upstream_command", command);
        Path vcf = w.resolve("calls.vcf");
        execute(command, w, vcf, log, FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE));
        if (Files.size(log)>0) warnings.add("FreeBayes wrote diagnostics to upstream.log. Inspect them before interpreting calls.");
        inspectVcf(vcf, identity.substring("version: ".length()), manifest);
    }

    static void inspectVcf(Path vcf, String reportedVersion, Map<String,Object> m) throws IOException {
        long rows = 0, alternate = 0, counts = 0;
        int columns = 0;
        boolean source = false;
        Map<String,Long> types = new TreeMap<>();
        try (var reader = Files.newBufferedReader(vcf)) {
            for (String line; (line=reader.readLine()) != null;) {
                if (line.startsWith("##")) {
                    if (line.equals("##source=freeBayes " + reportedVersion)) source=true;
                    continue;
                }
                String[] fields = line.split("\t",-1);
                if (line.startsWith("#CHROM\t")) {
                    if (columns!=0 || fields.length<10 || !fields[8].equals("FORMAT"))
                        throw new IOException("Invalid FreeBayes VCF sample header");
                    columns=fields.length;
                    m.put("samples",Arrays.asList(fields).subList(9,columns));
                    continue;
                }
                if (columns==0 || fields.length!=columns || fields[3].isEmpty() || fields[4].isEmpty())
                    throw new IOException("Invalid FreeBayes VCF record layout at record " + (rows+1));
                if (Long.parseLong(fields[1])<1) throw new IOException("Invalid VCF position");
                rows++;
                if (!fields[4].equals(".")) alternate++;
                for (String info : fields[7].split(";"))
                    if (info.startsWith("TYPE=")) for (String kind : info.substring(5).split(",")) types.merge(kind,1L,Long::sum);
                List<String> format=Arrays.asList(fields[8].split(":"));
                if (format.containsAll(List.of("AD","RO","AO"))) counts++;
            }
        }
        if (!source || columns==0) throw new IOException("Incomplete or mismatched FreeBayes VCF header");
        m.put("vcf_records",rows);
        m.put("records_with_alt",alternate);
        m.put("records_with_ad_ro_ao_format",counts);
        m.put("alternate_allele_types",types);
        if (rows==0) throw new VariantScoreAnalysis.Unavailable("FreeBayes emitted a VCF header and zero records. Check coverage, contig names, intervals and calling thresholds");
    }
}
