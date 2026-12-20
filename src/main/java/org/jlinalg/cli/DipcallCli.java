/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

import static org.jlinalg.cli.FollowupSupport.*;

/** Autosomal calls for paired human haplotype assemblies with the original Dipcall 0.1 kit. */
public final class DipcallCli {
    private DipcallCli() {}
    private static final String HELP = """
            dipcall --kit DIR --reference ref.fa --paternal pat.fa --maternal mat.fa --out NEW
            Supply the original Dipcall 0.1 x64 Linux dipcall.kit and three distinct uncompressed
            human FASTA files. Use autosomes only. Paternal then maternal determines phase order.
            Requires GNU make, Bash, Perl, gzip and core utilities. Runs one make job at a time.
            Check calls.dip.bed before using calls.dip.vcf.gz. Intervals are 0-based half-open.
            See WARNINGS.md and analysis-status.json. SKIP3 means unavailable prerequisites.
            FAIL2 means invalid inputs, failed execution or unusable output. Use a fresh directory.
            R047 lists version 0.1. Its original command and inputs remain unidentified.
            """;
    private static final Map<String,String> KIT = Map.of(
            "run-dipcall","a17175332653d9f05eae3e92736dbd4b278bbc6b062ad93419d12867e85b42bb",
            "samtools","13fc1a17c539c1b87b3b7f949b177d22548d4452d8d252c411b0c0b526493dc3",
            "k8","a46551337c60d2549b0c169b73ebda7d20cffe9ab69ceed223a14026e1a09ca7",
            "bedtk","5e7a15bcaa704e48f903ecb94c42d8b8701b6c5d074ed2dda5e858462dba9541",
            "minimap2","7761af6d73d94ee80d652d3592e502f49b86a5275d3fc6b9348e1b2092b9e688",
            "dipcall-aux.js","1649f6d6da2a178d93cebe15e33f2fddbb51c29cc3b3aad80dd382b855efd6ab",
            "htsbox","fa96a777dec43cd818ea1419ef604e8aa580e50b8a2a0ba769550be5de43f909",
            "paftools.js","c30a8e78e898dd5ed9755de8f7581494f7de8efdad3f418329b57cf473d9418b"
    );
    private static final List<String> FASTA = List.of("reference","paternal","maternal");

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("kit","reference","paternal","maternal","out"));
            int[] code = {0};
            var messages = new ArrayList<String>();
            transaction(opts, "dipcall", (dir, manifest) -> {
                manifest.put("release", "0.1");
                try {
                    execute(opts, dir, manifest, messages);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    messages.add("SKIP3. ANALYSIS SKIPPED. " + missing.getFile());
                } catch (IllegalArgumentException problem) {
                    code[0] = 2;
                    messages.add("FAIL2. ANALYSIS FAILED. " + problem.getMessage());
                } catch (Exception problem) {
                    code[0] = 2;
                    messages.add("FAIL2. ANALYSIS FAILED. Check file format, free space and runtime permissions.");
                    if (problem instanceof InterruptedException) Thread.currentThread().interrupt();
                }
                if (code[0] != 0) {
                    Files.deleteIfExists(dir.resolve("calls.dip.bed"));
                    Files.deleteIfExists(dir.resolve("calls.dip.vcf.gz"));
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed"
                        : Long.valueOf(0).equals(manifest.get("vcf_records")) ? "no_result" : "completed";
                manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"), "# Dipcall 0.1 — " + status + "\n\n"
                        + String.join("\n\n",messages) + "\n");
            });
            messages.forEach(err::println);
            out.println("Read WARNINGS.md and analysis-status.json before using the results.");
            return code[0];
        } catch (Exception problem) {
            err.println("FAIL2. Check dipcall --help and select a new, writable output directory.");
            return 2;
        }
    }

    private static Path kit(Map<String,String> opts) throws IOException {
        if (!opts.containsKey("kit") || Files.notExists(Path.of(opts.get("kit"))))
            throw new NoSuchFileException("Supply --kit pointing to the unpacked Dipcall 0.1 dipcall.kit directory when permitted.");
        Path root = Path.of(required(opts,"kit")).toRealPath();
        for (var entry : KIT.entrySet()) {
            Path file = root.resolve(entry.getKey());
            if (!Files.isRegularFile(file) || !hash(file).equals(entry.getValue()))
                throw new IllegalArgumentException("Wrong or incomplete kit. Restore " + entry.getKey()
                        + " from the original Dipcall 0.1 Linux release.");
            if (!entry.getKey().endsWith(".js") && !Files.isExecutable(file))
                throw new NoSuchFileException("Restore executable permissions on " + entry.getKey() + " if permitted.");
        }
        return root;
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> messages) throws Exception {
        Map<String,Path> inputs = new LinkedHashMap<>();
        for (String name : FASTA) {
            if (!opts.containsKey(name) || !Files.isRegularFile(Path.of(opts.get(name))))
                throw new NoSuchFileException("Supply a readable --" + name + " FASTA file.");
            Path path = Path.of(required(opts,name)).toRealPath();
            for (Path previous : inputs.values())
                if (Files.isSameFile(path,previous))
                    throw new IllegalArgumentException("Use separate files for the reference and each haplotype.");
            inputs.put(name,path);
        }
        Path kit = kit(opts);
        if (!System.getProperty("os.name").equals("Linux") ||
                !Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new NoSuchFileException("Use an authorized x86-64 Linux host for the original kit.");
        for (String cmd : List.of("bash","make","perl","gzip","sort","grep","cut","env"))
            if (!Files.isExecutable(Path.of("/usr/bin",cmd)))
                throw new NoSuchFileException("Supply /usr/bin/" + cmd + " or skip this analysis.");

        Map<String,String> before = new LinkedHashMap<>();
        for (var input : inputs.entrySet()) before.put(input.getKey(), hash(input.getValue()));
        manifest.put("input_sha256",before);
        manifest.put("kit_sha256",new TreeMap<>(KIT));
        manifest.put("haplotype_order",List.of("paternal","maternal"));
        Path scratch = Files.createTempDirectory(dir,"work-");
        try {
            // Make sees only fixed relative names, never a user-supplied filename or environment.
            Files.createSymbolicLink(scratch.resolve("kit"),kit);
            for (String name : FASTA) {
                Path input = inputs.get(name);
                checkFasta(input, name);
                Files.createSymbolicLink(scratch.resolve(name.substring(0,3)+".fa"),input);
            }
            Path log = dir.resolve("dipcall.log");
            step(scratch, log, null, "index", "kit/samtools","faidx","ref.fa");
            Path makefile = scratch.resolve("workflow.mk");
            step(scratch, log, makefile, "workflow generation", "kit/run-dipcall","-t","1",
                    "calls","ref.fa","pat.fa","mat.fa");
            if (Files.size(makefile) == 0) throw new IllegalArgumentException("Empty workflow. Verify the installed kit.");
            manifest.put("makefile_sha256",hash(makefile));
            step(scratch, log, null, "calling", "/usr/bin/make","-j1","-f","workflow.mk",
                    "SHELL=/usr/bin/bash",".SHELLFLAGS=-o pipefail -c");
            for (var input : inputs.entrySet())
                if (!before.get(input.getKey()).equals(hash(input.getValue())))
                    throw new IllegalArgumentException("Input changed during execution. Use stable FASTA files.");
            kit(opts);
            Path bed = scratch.resolve("calls.dip.bed"), vcf = scratch.resolve("calls.dip.vcf.gz");
            inspect(scratch.resolve("ref.fa.fai"),bed,vcf,manifest,messages);
            Files.move(bed,dir.resolve(bed.getFileName()));
            Files.move(vcf,dir.resolve(vcf.getFileName()));
            messages.add("CAUTION. Dipcall 0.1 assigns QUAL 30 to every call. Do not interpret it as measured confidence. "
                    + "Inspect GAP and HET filters and missing haplotype alleles.");
            messages.add("Review the diploid intervals in calls.dip.bed before using the phased VCF. "
                    + "No PAR or sex chromosome handling. The specific R047 analysis remains unverified.");
        } finally {
            // Files.walk does not follow the private input and runtime links.
            try (var files = Files.walk(scratch)) {
                for (Path f : files.sorted(Comparator.reverseOrder()).toList()) Files.deleteIfExists(f);
            }
        }
    }

    private static void step(Path dir, Path log, Path output, String label, String... args) throws Exception {
        var builder = new ProcessBuilder(args).directory(dir.toFile());
        var env = builder.environment();
        env.clear();
        env.put("PATH","/usr/bin:/bin");
        env.put("LC_ALL","C");
        env.put("TMPDIR",".");
        builder.redirectError(ProcessBuilder.Redirect.appendTo(log.toFile()));
        builder.redirectOutput(output == null ? ProcessBuilder.Redirect.appendTo(log.toFile())
                : ProcessBuilder.Redirect.to(output.toFile()));
        Process process = builder.start();
        try {
            process.getOutputStream().close();
            if (process.waitFor() != 0) throw new IllegalArgumentException("Dipcall " + label
                    + " failed. Review dipcall.log, assembly quality, alignment coverage and disk space.");
        } finally {
            if (process.isAlive()) {
                process.descendants().forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    static void checkFasta(Path path, String role) throws IOException {
        Set<String> names = new HashSet<>();
        boolean bases = false;
        try (BufferedReader reader = Files.newBufferedReader(path)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith(">")) {
                    String name = line.substring(1).split("\\s+",2)[0];
                    if (name.isBlank() || (!names.isEmpty() && !bases) || !names.add(name))
                        throw new IllegalArgumentException("Use unique, nonempty FASTA records for --" + role + ".");
                    if (role.equals("reference") && !name.matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])"))
                        throw new IllegalArgumentException("Supply autosomal reference sequences named 1 to 22 or chr1 to chr22.");
                    bases = false;
                } else {
                    if (names.isEmpty() || line.isEmpty())
                        throw new IllegalArgumentException("Check FASTA headers and blank lines for --" + role + ".");
                    for (int i = 0; i < line.length(); ++i)
                        if ("ACGTNacgtn".indexOf(line.charAt(i)) < 0)
                            throw new IllegalArgumentException("Use uncompressed A/C/G/T/N FASTA for --" + role + ".");
                    bases = true;
                }
            }
        }
        if (!bases) throw new IllegalArgumentException("Missing sequence for --" + role + ".");
    }

    static void inspect(Path fai, Path bed, Path vcf, Map<String,Object> manifest, List<String> messages)
            throws IOException {
        for (Path generated : List.of(fai, bed, vcf))
            if (!Files.isRegularFile(generated))
                throw new IllegalArgumentException("Missing generated " + generated.getFileName() + ". Review dipcall.log.");
        Map<String,Long> lengths = new HashMap<>(), ends = new HashMap<>();
        for (String line : Files.readAllLines(fai)) {
            String[] row = line.split("\t");
            lengths.put(row[0],Long.parseLong(row[1]));
        }
        long covered = 0, intervals = 0, variants = 0;
        try (var reader = Files.newBufferedReader(bed)) {
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t");
                long start = Long.parseLong(row[1]), end = Long.parseLong(row[2]);
                if (start < ends.getOrDefault(row[0],0L) || end <= start || end > lengths.getOrDefault(row[0],0L))
                    throw new IllegalArgumentException("Invalid diploid intervals. Check reference and kit.");
                ends.put(row[0],end);
                covered += end - start;
                ++intervals;
            }
        }
        if (covered == 0) throw new IllegalArgumentException("No diploid coverage. Check alignment lengths and reference.");
        boolean header = false;
        try (var reader = new BufferedReader(new InputStreamReader(new GZIPInputStream(Files.newInputStream(vcf)),
                java.nio.charset.StandardCharsets.UTF_8))) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith("##") && !header) continue;
                if (!header && line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")) {
                    String[] columns = line.split("\t",-1);
                    if (columns.length != 10 || columns[9].isBlank())
                        throw new IllegalArgumentException("Expected one VCF sample. Check dipcall.log.");
                    header = true;
                    continue;
                }
                String[] row = line.split("\t",-1);
                if (!header || row.length != 10 || !row[8].startsWith("GT:") || row[9].isEmpty())
                    throw new IllegalArgumentException("Unexpected VCF layout. Verify the runtime and reference.");
                long start = Long.parseLong(row[1]) - 1;
                if (start < 0 || start > lengths.getOrDefault(row[0],0L) - row[3].length()
                        || row[3].isEmpty() || row[4].isEmpty())
                    throw new IllegalArgumentException("Unexpected VCF coordinate or allele. Check the reference.");
                String[] sample = row[9].split(":",-1);
                String[] alleles = sample[0].split("\\|",-1);
                int alternatives = row[4].split(",",-1).length;
                if (sample.length != 2 || !row[8].equals("GT:AD") || alleles.length != 2 || sample[1].isEmpty())
                    throw new IllegalArgumentException("Invalid phased genotype. Check dipcall.log.");
                for (String allele : alleles)
                    if (!allele.equals(".") && (!allele.matches("[0-9]+") || Integer.parseInt(allele) > alternatives))
                        throw new IllegalArgumentException("Invalid genotype allele. Check dipcall.log.");
                ++variants;
            }
        }
        if (!header) throw new IllegalArgumentException("Missing VCF header. Check dipcall.log.");
        manifest.put("diploid_intervals",intervals);
        manifest.put("diploid_bases",covered);
        manifest.put("vcf_records",variants);
        if (variants == 0) messages.add("NO_RESULT. No VCF records. Review coverage and verify that the inputs are distinct assemblies.");
    }
}
