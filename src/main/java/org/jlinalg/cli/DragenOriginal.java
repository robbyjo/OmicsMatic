/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import htsjdk.variant.vcf.VCFFileReader;
import htsjdk.variant.vcf.VCFHeader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

/** Local DRAGEN Bio-IT orchestration using the documented 3.7 germline and pedigree protocols. */
final class DragenOriginal {
    private DragenOriginal() {}
    private static final String HELP = """
            dragen align-call-original --sample ID --reference HASH_DIRECTORY --assembly BUILD --out NEW
              (--read1 FQ --read2 FQ --read-group RG | --fastq-list CSV) [--emit gvcf|vcf|both]
            dragen joint-trio-original --mother GVCF --father GVCF --child GVCF --pedigree TRIO.ped
              --reference HASH_DIRECTORY --assembly BUILD --out NEW
            Both take --executable PATH (or DRAGEN_EXECUTABLE), --require-version VERSION (default 3.7.5),
            --prefix NAME and --timeout-seconds SECONDS. The commands invoke a local DRAGEN installation.
            Use the reference hash table matching the intended build and installed edition. Multifile FASTQ
            lists select --sample by RGSM and require full paths to both mates. Supply one family of three
            people in the tab-delimited pedigree, with IDs matching the three single-sample gVCFs.
            Read WARNINGS.md, version.log and original.log. Missing software, hardware, entitlements or study
            inputs skip the analysis. Successful paired-end runs return a BAM and the requested calls.
            """;
    private static final String RUNTIME = "Supply your own licensed local DRAGEN executable with --executable "
            + "or DRAGEN_EXECUTABLE on its supported system. The 3.7 protocol requires the compatible DRAGEN processor and entitlement";
    private static final String REFERENCE = "Supply the prebuilt human DRAGEN hash-table directory matching "
            + "--assembly and your installed edition with --reference";
    record Request(List<String> arguments, Set<String> samples, boolean joint, String emit, String prefix) {}

    static int run(String operation, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean joint = operation.equals("joint-trio-original");
            var keys = new HashSet<>(Set.of("reference","assembly","out","executable","require-version","prefix","timeout-seconds"));
            keys.addAll(joint ? List.of("mother","father","child","pedigree") :
                    List.of("sample","read1","read2","read-group","fastq-list","emit"));
            var opts = FollowupSupport.options(args, keys);
            return VariantScoreAnalysis.execute("DRAGEN", operation, opts, out, err,
                    (work, record, warnings) -> execute(joint, opts, work, record, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See dragen " + operation + " --help.");
            return 2;
        }
    }

    private static void execute(boolean joint, Map<String,String> opts, Path work, Map<String,Object> record,
                                List<String> warnings) throws Exception {
        String edition = opts.getOrDefault("require-version", "3.7.5");
        if (!edition.matches("[0-9]+(?:\\.[0-9]+){2}"))
            throw new IllegalArgumentException("Use major.minor.patch for --require-version");
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        String executable = opts.getOrDefault("executable", System.getenv("DRAGEN_EXECUTABLE"));
        if (executable == null || executable.isBlank()) throw new VariantScoreAnalysis.Unavailable(RUNTIME);
        Path exe = file(executable, RUNTIME);
        Path root = work.getParent();
        record.put("requested_runtime_version", edition);
        Path version = root.resolve("version.log");
        int versionExit = invoke(List.of(exe.toString(), "--version"), work, version, Math.min(timeout, 90));
        String banner = new String(Files.readAllBytes(version), StandardCharsets.UTF_8);
        if (versionExit != 0 || !hasVersion(banner, edition))
            throw new VariantScoreAnalysis.Unavailable("DRAGEN --version did not identify the requested release " + edition
                    + ". Inspect version.log and set --executable to the matching installation");
        record.put("runtime_version_output", banner.strip());
        record.put("executable_sha256", FollowupSupport.hash(exe));
        Path results = Files.createDirectory(work.resolve("results"));
        Request request = prepare(joint, opts, results, record);
        var command = new ArrayList<>(List.of(exe.toString()));
        command.addAll(request.arguments());
        record.put("arguments", command);
        record.put("expected_samples", request.samples().stream().sorted().toList());
        Path log = root.resolve("original.log");
        try {
            int exit = invoke(command, results, log, timeout);
            record.put("original_exit_code", exit);
            if (exit != 0) {
                if (missingPlatform(log))
                    throw new VariantScoreAnalysis.Unavailable("DRAGEN reported a missing license, entitlement or processor. "
                            + "Inspect original.log and configure the approved platform for this release");
                throw new IOException("DRAGEN exited " + exit + ". Inspect original.log and any incomplete-results");
            }
            verifyProducts(results, request, record, warnings);
        } catch (Exception e) {
            boolean partial;
            try (var entries = Files.list(results)) { partial = entries.findAny().isPresent(); }
            if (partial) Files.move(results, root.resolve("incomplete-results"));
            throw e;
        }
    }

    static boolean hasVersion(String text, String edition) {
        var version = Pattern.compile("(?<![A-Za-z0-9])" + Pattern.quote(edition) + "(?![.A-Za-z0-9])");
        return text.lines().anyMatch(s -> (s.toLowerCase(Locale.ROOT).contains("dragen") || s.strip().equals(edition))
                && version.matcher(s).find());
    }

    static Request prepare(boolean joint, Map<String,String> opts, Path results, Map<String,Object> record) throws Exception {
        String assembly = FollowupSupport.required(opts, "assembly");
        Path reference = Path.of(FollowupSupport.required(opts, "reference")).toAbsolutePath().normalize();
        if (!Files.isDirectory(reference)) throw new VariantScoreAnalysis.Unavailable(REFERENCE);
        Path config = file(reference.resolve("hash_table.cfg").toString(), REFERENCE);
        file(reference.resolve("reference.bin").toString(), REFERENCE);
        record.put("reference_assembly_declared", assembly);
        record.put("hash_table_config_sha256", FollowupSupport.hash(config));
        String prefix = opts.getOrDefault("prefix", joint ? "trio" : "sample");
        if (!prefix.matches("[A-Za-z0-9][A-Za-z0-9._-]*"))
            throw new IllegalArgumentException("Use a filename prefix beginning with a letter or number and containing letters, numbers, ., _ or -");
        var command = new ArrayList<>(List.of("-r", reference.toString(), "--output-directory",
                results.toString(), "--output-file-prefix", prefix));
        if (joint) {
            var members = new LinkedHashMap<String,String>();
            command.addAll(List.of("--enable-joint-genotyping", "true"));
            for (String role : List.of("mother", "father", "child")) {
                Path path = input(opts, role);
                try (var reader = new VCFFileReader(path, false)) {
                    var header = reader.getFileHeader();
                    if (header.getGenotypeSamples().size() != 1 || !hasGvcfMarker(header))
                        throw new IOException("Expected one sample and a reference-confidence header in --" + role + ": " + path);
                    try (var rows = reader.iterator()) {
                        if (!rows.hasNext()) throw new IOException("Empty single-sample gVCF in --" + role);
                    }
                    members.put(role, header.getGenotypeSamples().get(0));
                }
                command.addAll(List.of("--variant", path.toString()));
                record.put(role + "_sha256", FollowupSupport.hash(path));
            }
            if (new HashSet<>(members.values()).size() != 3) throw new IOException("Supply gVCFs for three distinct trio members");
            Path pedigree = input(opts, "pedigree");
            checkPedigree(pedigree, members);
            command.addAll(List.of("--pedigree-file", pedigree.toString()));
            record.put("pedigree_sha256", FollowupSupport.hash(pedigree));
            record.put("sample_roles", members);
            return new Request(command, Set.copyOf(members.values()), true, "vcf", prefix);
        }
        String sample = identifier(FollowupSupport.required(opts, "sample"), "sample");
        if (opts.containsKey("fastq-list")) {
            if (opts.containsKey("read1") || opts.containsKey("read2") || opts.containsKey("read-group"))
                throw new IllegalArgumentException("Choose a FASTQ list or a single read pair plus its read group");
            Path list = input(opts, "fastq-list");
            record.put("selected_read_groups", checkFastqList(list, sample));
            record.put("fastq_list_sha256", FollowupSupport.hash(list));
            command.addAll(List.of("--fastq-list", list.toString(), "--fastq-list-sample-id", sample));
        } else {
            Path r1 = input(opts, "read1"), r2 = input(opts, "read2");
            if (Files.isSameFile(r1, r2)) throw new IOException("The two FASTQ mates name the same file");
            String group = identifier(FollowupSupport.required(opts, "read-group"), "read-group");
            record.put("read1_sha256", FollowupSupport.hash(r1));
            record.put("read2_sha256", FollowupSupport.hash(r2));
            command.addAll(List.of("-1", r1.toString(), "-2", r2.toString(), "--RGID", group, "--RGSM", sample));
        }
        String emit = opts.getOrDefault("emit", "gvcf");
        if (!Set.of("vcf", "gvcf", "both").contains(emit)) throw new IllegalArgumentException("Choose --emit vcf, gvcf or both");
        command.addAll(List.of("--enable-map-align", "true", "--enable-map-align-output", "true",
                "--output-format", "bam", "--enable-variant-caller", "true"));
        if (!emit.equals("vcf")) command.addAll(List.of("--vc-emit-ref-confidence", "GVCF"));
        if (emit.equals("both")) command.addAll(List.of("--vc-enable-vcf-output", "true"));
        return new Request(command, Set.of(sample), false, emit, prefix);
    }

    private static String identifier(String value, String label) {
        if (value.startsWith("-") || value.chars().anyMatch(Character::isWhitespace))
            throw new IllegalArgumentException("Supply a single non-option identifier for --" + label);
        return value;
    }

    private static Path file(String value, String action) throws IOException {
        Path path = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path) || Files.size(path) == 0)
            throw new VariantScoreAnalysis.Unavailable(action + ": " + path);
        return path;
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        return file(FollowupSupport.required(opts, key), "Supply a readable, nonempty --" + key + " input");
    }

    private static int checkFastqList(Path list, String sample) throws IOException {
        int selected = 0;
        try (var reader = Files.newBufferedReader(list);
             var records = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            if (!records.getHeaderNames().containsAll(List.of("RGID","RGSM","Read1File","Read2File")))
                throw new IOException("FASTQ CSV requires RGID, RGSM, Read1File and Read2File headers");
            for (var row : records) {
                if (!row.get("RGSM").equals(sample)) continue;
                if (row.get("RGID").isBlank()) throw new IOException("Missing RGID in FASTQ list for " + sample);
                var mates = new ArrayList<Path>();
                for (String key : List.of("Read1File","Read2File")) {
                    Path raw = Path.of(row.get(key));
                    if (!raw.isAbsolute()) throw new IOException("Use full paths in the " + key + " column of --fastq-list");
                    mates.add(file(raw.toString(), "Restore the FASTQ mate listed in " + key));
                }
                if (Files.isSameFile(mates.get(0), mates.get(1))) throw new IOException("A FASTQ list row names the same file for both mates");
                selected++;
            }
        }
        if (selected == 0) throw new IOException("No FASTQ list rows match --sample " + sample);
        return selected;
    }

    static void checkPedigree(Path path, Map<String,String> members) throws IOException {
        if (!path.getFileName().toString().endsWith(".ped")) throw new IOException("Supply a tab-delimited pedigree ending in .ped");
        Map<String,String[]> rows = new LinkedHashMap<>();
        Set<String> families = new HashSet<>();
        for (String line : Files.readAllLines(path)) {
            if (line.isBlank() || line.startsWith("#")) continue;
            String[] f = line.split("\t", -1);
            if (f.length != 6 || java.util.Arrays.stream(f).anyMatch(String::isBlank) || rows.putIfAbsent(f[1], f) != null)
                throw new IOException("Invalid or repeated six-column pedigree row");
            if (!Set.of("0", "1", "2").contains(f[4])) throw new IOException("Use PED sex 0, 1 or 2");
            families.add(f[0]);
        }
        if (families.size() != 1 || !rows.keySet().equals(Set.copyOf(members.values())))
            throw new IOException("The pedigree must name exactly the three input gVCF samples in one family");
        String[] child = rows.get(members.get("child")), mother = rows.get(members.get("mother")), father = rows.get(members.get("father"));
        if (!child[2].equals(father[1]) || !child[3].equals(mother[1]) || !father[2].equals("0") || !father[3].equals("0")
                || !mother[2].equals("0") || !mother[3].equals("0") || father[4].equals("2") || mother[4].equals("1"))
            throw new IOException("PED parental relationships or sex codes disagree with the mother, father and child gVCFs");
    }

    private static boolean hasGvcfMarker(VCFHeader header) {
        return header.getMetaDataInInputOrder().stream().anyMatch(line -> line.getKey().startsWith("GVCFBlock")
                || line.toString().startsWith("ALT=<ID=NON_REF,") || line.toString().startsWith("ALT=<ID=*,"));
    }

    static void verifyProducts(Path dir, Request request, Map<String,Object> record, List<String> warnings) throws IOException {
        var summaries = new LinkedHashMap<String,Object>();
        var types = request.emit().equals("both") ? List.of("gvcf", "vcf") : List.of(request.emit());
        for (String type : types) {
            Path path = output(dir, request.prefix(), type);
            long sites = 0;
            try (var reader = new VCFFileReader(path, false)) {
                var hdr = reader.getFileHeader();
                if (!new HashSet<>(hdr.getGenotypeSamples()).equals(request.samples()) ||
                        hdr.getGenotypeSamples().size() != request.samples().size() || hdr.getFormatHeaderLine("GT") == null)
                    throw new IOException("Unexpected sample IDs or missing GT in the newly generated " + path.getFileName());
                if (type.equals("gvcf") && !hasGvcfMarker(hdr)) throw new IOException("Output lacks gVCF reference-confidence metadata");
                if (request.joint() && (hdr.getFormatHeaderLine("DN") == null || hdr.getFormatHeaderLine("DQ") == null))
                    throw new IOException("The trio VCF lacks DRAGEN pedigree FORMAT/DN or FORMAT/DQ. Inspect the pedigree and original.log");
                try (var iterator = reader.iterator()) {
                    while (iterator.hasNext()) {
                        var variant = iterator.next();
                        if (variant.getNSamples() != request.samples().size())
                            throw new IOException("Wrong genotype count at " + variant.getContig() + ":" + variant.getStart());
                        for (String sample : request.samples()) variant.getGenotype(sample).getAlleles();
                        sites++;
                    }
                }
            }
            if (sites == 0 && type.equals("gvcf")) throw new IOException("The gVCF contains no reference-confidence or variant records");
            if (sites == 0) warnings.add(path.getFileName() + " contains a valid header and zero variant records. Review coverage and input quality.");
            summaries.put(type, Map.of("file", path.getFileName().toString(), "records", sites,
                    "samples", request.samples().stream().sorted().toList()));
        }
        if (!request.joint()) {
            Path alignment = dir.resolve(request.prefix() + ".bam");
            if (!Files.isRegularFile(alignment, java.nio.file.LinkOption.NOFOLLOW_LINKS))
                throw new IOException("The germline run did not produce its requested alignment BAM");
            long reads = 0;
            long mapped = 0;
            try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(alignment)) {
                if (reader.type() != SamReader.Type.BAM_TYPE && reader.type() != SamReader.Type.BAM_CSI_TYPE)
                    throw new IOException("The alignment is not a BAM file");
                var groups = reader.getFileHeader().getReadGroups();
                if (groups.isEmpty() || groups.stream().anyMatch(group -> !request.samples().contains(group.getSample())))
                    throw new IOException("BAM read group sample IDs do not match the requested sample");
                try (var records = reader.iterator()) {
                    while (records.hasNext()) {
                        if (!records.next().getReadUnmappedFlag()) mapped++;
                        reads++;
                    }
                }
            }
            if (reads == 0) throw new IOException("The generated BAM contains zero read records");
            if (mapped == 0) warnings.add("The generated BAM contains zero mapped read records. Review coverage and the reference build.");
            summaries.put("alignment_bam", Map.of("file", alignment.getFileName().toString(),
                    "read_records", reads, "mapped_read_records", mapped));
        }
        record.put("verified_outputs", summaries);
    }

    private static Path output(Path dir, String prefix, String type) throws IOException {
        // DRAGEN can emit both historical unfiltered and hard-filtered versions. Prefer the latter.
        for (String stem : List.of(".hard-filtered." + type, "." + type))
            for (String compression : List.of(".gz", "")) {
                Path possible = dir.resolve(prefix + stem + compression);
                if (Files.isRegularFile(possible, java.nio.file.LinkOption.NOFOLLOW_LINKS) && Files.size(possible) > 0) return possible;
            }
        throw new IOException("The completed process did not produce a readable " + type + " for " + prefix + ". Inspect original.log");
    }

    private static boolean missingPlatform(Path log) throws IOException {
        try (var reader = Files.newBufferedReader(log)) {
            return reader.lines().map(s -> s.toLowerCase(Locale.ROOT)).anyMatch(s ->
                    ((s.contains("license") || s.contains("entitlement") || s.contains("fpga") || s.contains("dragen board"))
                    && (s.contains("unavailable") || s.contains("not found") || s.contains("no license") || s.contains("expired")
                        || s.contains("no fpga") || s.contains("not licensed") || s.contains("not available")
                        || s.contains("could not open") || s.contains("unable to connect") || s.contains("cannot connect"))));
        }
    }

    private static int invoke(List<String> command, Path work, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable(RUNTIME + ". Launch failed: " + e.getMessage());
        }
        try {
            if (process.waitFor(timeout, TimeUnit.SECONDS)) return process.exitValue();
            throw new IOException("DRAGEN exceeded --timeout-seconds " + timeout + ". Inspect the log and use a suitable timeout");
        } finally {
            if (process.isAlive()) {
                var owned = OwnedProcesses.descendants(process);
                owned.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor(10, TimeUnit.SECONDS);
            }
        }
    }
}
