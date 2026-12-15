/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.CloseableIterator;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class Impute5Original {
    static final Set<String> OPTIONS = Set.of("out", "reference", "target", "region", "buffer-region", "map",
            "executable", "expected-version", "threads", "timeout", "out-ap-field", "out-gp-field", "bcftools");
    private static final Set<String> VERSIONS = Set.of("1.1.4", "1.1.5", "1.2.0", "1.2.1");
    private static final Pattern RELEASE = Pattern.compile("(?i)\\bIMPUTE5\\s+(?:version\\s*[:=]?\\s*)?v?(\\d+\\.\\d+\\.\\d+)(?=\\s|$)");
    private static final Pattern INTERVAL = Pattern.compile("([^\\s:,]+)(?::([1-9][0-9]*)-([1-9][0-9]*))?");
    private Impute5Original() { }

    record Region(String contig, int start, int end, String text) {
        static Region parse(String text) throws IOException {
            var m = INTERVAL.matcher(text);
            if (!m.matches() || text.startsWith("-")) throw new IOException("Use CHR or a one-based CHR:START-END region");
            int start = m.group(2) == null ? 1 : Integer.parseInt(m.group(2));
            int end = m.group(3) == null ? Integer.MAX_VALUE : Integer.parseInt(m.group(3));
            if (end < start) throw new IOException("Region end precedes its start");
            return new Region(m.group(1), start, end, text);
        }
        boolean contains(String chrom, int pos) { return contig.equals(chrom) && pos >= start && pos <= end; }
    }
    record Pin(Path path, BasicFileAttributes initial, String sha256) {
        static Pin read(Path p) throws IOException {
            if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore the required local file " + p);
            var a = Files.readAttributes(p, BasicFileAttributes.class);
            if (a.size() == 0) throw new IOException("Empty file: " + p);
            var pin = new Pin(p, a, FollowupSupport.hash(p));
            pin.check();
            return pin;
        }
        void check() throws IOException {
            var b = Files.readAttributes(path, BasicFileAttributes.class);
            if (b.size() != initial.size() || !b.lastModifiedTime().equals(initial.lastModifiedTime())
                    || !Objects.equals(b.fileKey(), initial.fileKey())) throw new IOException("Input changed during analysis: " + path);
        }
    }

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String executable = opts.get("executable");
        if (executable == null || executable.isBlank()) throw new VariantScoreAnalysis.Unavailable(
                "Supply --executable PATH to an independently authorized local IMPUTE5 installation");
        Path binary = Path.of(executable).toAbsolutePath().normalize();
        if (!Files.isRegularFile(binary) || !Files.isExecutable(binary)) throw new VariantScoreAnalysis.Unavailable(
                "Restore an authorized executable and set --executable to its path");
        execute(opts, out, manifest, warnings, List.of(binary.toString()));
    }

    static void execute(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings,
                        List<String> launcher) throws Exception {
        Region core = Region.parse(FollowupSupport.required(opts, "region"));
        if (!opts.containsKey("buffer-region") && !core.text().equals(core.contig()))
            throw new IOException("Supply the enclosing --buffer-region for a bounded output interval");
        Region buffer = Region.parse(opts.getOrDefault("buffer-region", core.text()));
        if (!buffer.contains(core.contig(), core.start()) || !buffer.contains(core.contig(), core.end()))
            throw new IOException("The input buffer must contain the output region on the same contig");
        String version = opts.getOrDefault("expected-version", "1.2.1");
        if (!VERSIONS.contains(version)) throw new IOException("Supported exact IMPUTE5 versions: 1.1.4, 1.1.5, 1.2.0, 1.2.1");
        boolean ap = FollowupSupport.bool(opts, "out-ap-field", false);
        boolean gp = FollowupSupport.bool(opts, "out-gp-field", false);
        int timeout = FollowupSupport.integer(opts, "timeout", 86400, 1, 604800);
        int threads = FollowupSupport.integer(opts, "threads", 1, 1, 4096);
        String bcftools = FollowupSupport.executable(opts.getOrDefault("bcftools", "bcftools"));
        Path panel = Path.of(FollowupSupport.required(opts,"reference")).toAbsolutePath().normalize();
        Path target = Path.of(FollowupSupport.required(opts,"target")).toAbsolutePath().normalize();
        probe(launcher, version, out, timeout);
        var pins = new LinkedHashMap<String,Pin>();
        pins.put("reference", Pin.read(panel));
        pins.put("target", Pin.read(target));
        if (Files.isSameFile(panel, target)) throw new IOException("Reference and target resolve to the same file");
        if (opts.containsKey("map")) pins.put("map", Pin.read(Path.of(opts.get("map")).toAbsolutePath()));
        boolean legacy = panel.toString().endsWith(".imp5");
        if (legacy && !version.startsWith("1.1.")) throw new IOException("Use an XCF or VCF/BCF reference for IMPUTE5 1.2.x");
        pins.put("target_index", Pin.read(index(target)));
        pins.put("reference_index", Pin.read(legacy ? Path.of(panel + ".idx") : index(panel)));
        if (panel.toString().endsWith(".bcf")) {
            String stem = panel.toString().substring(0, panel.toString().length() - 4);
            Path bin = Path.of(stem + ".bin"), fam = Path.of(stem + ".fam");
            if (Files.exists(bin) || Files.exists(fam) || stem.endsWith(".xcf") || stem.endsWith("_xcf")) {
                pins.put("xcf_haplotypes", Pin.read(bin));
                pins.put("xcf_samples", Pin.read(fam));
            }
        }
        Path scratch = Files.createDirectory(out.resolve("validation"));
        try {
            List<String> samples;
            try (var input = selection(target, pins.get("target_index").path(), buffer, bcftools, scratch, "target", timeout);
                 var reference = legacy ? null : selection(panel, pins.get("reference_index").path(), buffer,
                         bcftools, scratch, "reference-buffer", timeout)) {
                samples = List.copyOf(input.reader().getFileHeader().getGenotypeSamples());
                manifest.put("phased_target_markers", checkTarget(input, buffer, reference, manifest));
            }
            var args = new ArrayList<>(launcher);
            Path product = out.resolve("imputed.vcf.gz").toAbsolutePath();
            args.addAll(List.of("--h", panel.toString(), "--g", target.toString(), "--r", core.text(), "--o", product.toString()));
            if (opts.containsKey("buffer-region")) args.addAll(List.of("--buffer-region", buffer.text()));
            if (opts.containsKey("map")) args.addAll(List.of("--m", pins.get("map").path().toString()));
            if (opts.containsKey("threads")) args.addAll(List.of("--threads", Integer.toString(threads)));
            if (ap) args.add("--out-ap-field");
            if (gp) args.add("--out-gp-field");
            if (version.equals("1.1.5")) args.addAll(List.of("--l", out.resolve("impute5.log").toAbsolutePath().toString()));
            Path log = out.resolve("original.log");
            int status = process(args, log, out, timeout);
            if (status != 0) throw new IOException("IMPUTE5 exited " + status + ": " + diagnostic(log)
                    + ". Verify panel format, map, index and matching genome assembly");
            try (var reference = legacy ? null : selection(panel, pins.get("reference_index").path(), core,
                    bcftools, scratch, "reference", timeout)) {
                inspect(product, samples, core, reference, ap, gp, manifest);
            }
            if (Files.exists(Path.of(product + ".tbi")) || Files.exists(Path.of(product + ".csi"))) {
                try (var selected = selection(product, index(product), core, bcftools, scratch, "output-index", timeout)) {
                    var indexed = digest();
                    while (selected.records().hasNext()) addSite(indexed, selected.records().next());
                    if (!java.util.HexFormat.of().formatHex(indexed.digest()).equals(manifest.get("output_sites_sha256")))
                        throw new IOException("The returned index does not recover every emitted allele in order");
                }
                manifest.put("original_output_index", "verified by indexed region retrieval");
            } else manifest.put("original_output_index", "not emitted");
            if (legacy) manifest.put("reference_allele_validation", "Opaque IMP5 binary; membership not independently decoded");
            for (Pin pin : pins.values()) pin.check();
            Map<String,Object> inputs = new LinkedHashMap<>();
            pins.forEach((key,pin) -> inputs.put(key, Map.of("bytes", pin.initial().size(), "sha256", pin.sha256())));
            manifest.put("source_files", inputs);
            manifest.put("impute5_version", version);
            manifest.put("target_samples", samples.size());
            manifest.put("command_arguments", args.subList(launcher.size(), args.size()));
            try (var lines = Files.lines(log)) {
                var notices = lines.filter(s -> s.toLowerCase(java.util.Locale.ROOT).contains("warning")).limit(10).toList();
                if (!notices.isEmpty()) warnings.add("Original IMPUTE5 warnings: " + String.join(" | ", notices)
                        + ". Inspect original.log for the complete run.");
            }
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }
    static Path index(Path p) throws IOException {
        if (!p.toString().endsWith(".bcf") && !p.toString().endsWith(".vcf.gz"))
            throw new IOException("Use indexed .bcf or BGZF .vcf.gz for " + p);
        Path csi = Path.of(p + ".csi"), tbi = Path.of(p + ".tbi");
        if (Files.isRegularFile(csi)) return csi;
        if (!p.toString().endsWith(".bcf") && Files.isRegularFile(tbi)) return tbi;
        throw new VariantScoreAnalysis.Unavailable("Restore the matching reference/target index or run bcftools index " + p);
    }

    private static void probe(List<String> launcher, String expected, Path work, int timeout) throws Exception {
        Path log = work.resolve("version.log");
        var help = new ArrayList<>(launcher);
        help.add("--help");
        for (List<String> cmd : List.of(help, launcher)) {
            process(cmd, log, work, Math.min(30, timeout));
            try (var lines = Files.lines(log)) {
                var version = lines.map(RELEASE::matcher).filter(m -> m.find()).map(m -> m.group(1)).findFirst();
                if (version.isPresent()) {
                    if (!expected.equals(version.get())) throw new VariantScoreAnalysis.Unavailable(
                            "Found IMPUTE5 " + version.get() + ", requested " + expected + ". Supply the matching authorized release");
                    return;
                }
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Could not establish the exact IMPUTE5 release from its banner; verify --executable");
    }

    static int process(List<String> cmd, Path log, Path cwd, int seconds) throws Exception {
        Process proc;
        try {
            proc = new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start " + cmd.get(0) + ". Supply an installed executable");
        }
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(seconds, TimeUnit.SECONDS)) throw new IOException("Process exceeded the configured timeout; rerun with --timeout SECONDS");
            return proc.exitValue();
        } finally {
            if (proc.isAlive()) {
                OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly().waitFor();
            }
        }
    }

    static String diagnostic(Path log) throws IOException {
        var tail = new java.util.ArrayDeque<String>();
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                if (tail.size() == 4) tail.removeFirst();
                tail.addLast(line.substring(0, Math.min(300, line.length())));
            }
        }
        return String.join(" | ", tail);
    }

    record Selection(VCFFileReader reader, CloseableIterator<VariantContext> records) implements AutoCloseable {
        @Override public void close() { try { records.close(); } finally { reader.close(); } }
    }

    private static Selection selection(Path file, Path index, Region region, String bcftools, Path work,
                                       String role, int timeout) throws Exception {
        return selection(file,index,region,bcftools,work,role,timeout,role.equals("target"));
    }

    static Selection selection(Path file, Path index, Region region, String bcftools, Path work,
                               String role, int timeout, boolean withGenotypes) throws Exception {
        // HTSJDK reads TBI-indexed VCF directly. HTSlib handles current BCF 2.2 and CSI selection.
        boolean direct = index.toString().endsWith(".tbi");
        Path selected = file;
        if (!direct) {
            selected = work.resolve(role + ".vcf.gz").toAbsolutePath();
            var cmd = new ArrayList<>(List.of(bcftools, "view", "-r", region.text(), "-Oz", "-o", selected.toString()));
            if (!withGenotypes) cmd.add("-G");
            cmd.add(file.toString());
            Path log = work.resolve(role + "-selection.log");
            if (process(cmd, log, work, timeout) != 0) throw new IOException("bcftools could not inspect the indexed "
                    + role + ": " + diagnostic(log));
        }
        var reader = direct ? new VCFFileReader(file, index, true) : new VCFFileReader(selected, false);
        try {
            var iter = direct ? reader.query(region.contig(), region.start(), region.end()) : reader.iterator();
            return new Selection(reader, iter);
        } catch (RuntimeException ex) {
            reader.close();
            throw ex;
        }
    }

    private static long checkTarget(Selection input, Region region, Selection reference, Map<String,Object> manifest) throws IOException {
        if (input.reader().getFileHeader().getNGenotypeSamples() == 0) throw new IOException("Target has no genotype samples");
        long count = 0;
        boolean observed = false;
        long shared = 0;
        var sites = reference == null ? null : new ReferenceSites(reference);
        while (input.records().hasNext()) {
            var v = input.records().next();
            if (!region.contains(v.getContig(), v.getStart())) continue;
            for (Genotype g : v.getGenotypes()) {
                if (!g.isAvailable()) throw new IOException("Target requires FORMAT/GT");
                if (g.getPloidy() > 2 || (g.isHet() || g.isMixed()) && !g.isPhased())
                    throw new IOException("Target requires phased haploid/diploid GT at " + v.getContig() + ":" + v.getStart());
                observed |= g.isCalled();
            }
            if (sites != null && sites.contains(v)) shared++;
            count++;
        }
        if (!observed) throw new IOException("No called phased-target genotypes in the requested buffer; check contig, assembly and indexes");
        if (sites != null) {
            if (shared == 0) throw new IOException("No exact target/reference allele overlap in the buffer; harmonize assembly and alleles");
            manifest.put("shared_buffer_markers_exact_alleles", shared);
        }
        return count;
    }
    private static final class ReferenceSites {
        private final CloseableIterator<VariantContext> records;
        private VariantContext next;
        private final Set<String> alleles = new HashSet<>();
        private int position;

        ReferenceSites(Selection selection) {
            records = selection.records();
            next = records.hasNext() ? records.next() : null;
        }
        boolean contains(VariantContext query) {
            if (position != query.getStart()) {
                position = query.getStart();
                alleles.clear();
                while (next != null && next.getStart() <= position) {
                    if (next.getStart() == position) alleles.add(key(next));
                    next = records.hasNext() ? records.next() : null;
                }
            }
            return alleles.contains(key(query));
        }
    }

    private static String key(VariantContext row) {
        return row.getContig() + "\t" + row.getReference().getDisplayString() + "\t" + row.getAlternateAlleles();
    }

    private static java.security.MessageDigest digest() {
        try { return java.security.MessageDigest.getInstance("SHA-256"); }
        catch (java.security.NoSuchAlgorithmException impossible) { throw new IllegalStateException(impossible); }
    }

    private static void addSite(java.security.MessageDigest digest, VariantContext row) {
        String site = row.getStart() + "\t" + key(row) + "\n";
        digest.update(site.getBytes(java.nio.charset.StandardCharsets.UTF_8));
    }

    static void inspect(Path product, List<String> samples, Region core, Selection reference,
                        boolean ap, boolean gp, Map<String,Object> manifest) throws IOException {
        if (!Files.isRegularFile(product) || Files.size(product) == 0) throw new IOException("Original produced no imputed VCF");
        if (BlockCompressedInputStream.checkTermination(product) != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Original output lacks the complete BGZF terminator");
        long variants = 0, dosages = 0, haplotypeCells = 0, genotypeProbabilities = 0;
        int last = 0;
        var seen = new HashSet<String>();
        var sites = reference == null ? null : new ReferenceSites(reference);
        var outputSites = digest();
        try (var reader = new VCFFileReader(product, false); var rows = reader.iterator()) {
            var header = reader.getFileHeader();
            if (!header.getGenotypeSamples().equals(samples)) throw new IOException("Output samples or sample order differ from the phased target");
            if (!header.hasFormatLine("GT") || (ap && !header.hasFormatLine("AP")) || (gp && !header.hasFormatLine("GP")))
                throw new IOException("Output lacks FORMAT/GT or requested FORMAT/AP or GP");
            while (rows.hasNext()) {
                var row = rows.next();
                if (!core.contains(row.getContig(), row.getStart()) || row.getStart() < last)
                    throw new IOException("Output variants are unsorted or outside the requested output interval");
                if (row.getStart() != last) seen.clear();
                last = row.getStart();
                if (!row.isBiallelic()) throw new IOException("Output validation expects split, biallelic records; normalize the input panel");
                if (!seen.add(key(row))) throw new IOException("Duplicate output variant at position " + last);
                if (sites != null && !sites.contains(row)) throw new IOException("Output REF/ALT absent from the reference panel at position " + last);
                addSite(outputSites, row);
                for (Genotype g : row.getGenotypes()) {
                    int ploidy = g.getPloidy();
                    if (ploidy < 1 || ploidy > 2 || (ap && g.isHet() && !g.isPhased()))
                        throw new IOException("Invalid ploidy or unphased GT with requested haplotype probabilities at position " + last);
                    if (values(g, "DS", 1, ploidy) != null) dosages++;
                    if (values(g, "AP", ploidy, 1) != null) haplotypeCells++;
                    double[] probs = values(g, "GP", ploidy + 1, 1);
                    if (probs != null) {
                        if (Math.abs(Arrays.stream(probs).sum() - 1) > 0.015)
                            throw new IOException("Output genotype probabilities do not sum to one at position " + last);
                        genotypeProbabilities++;
                    }
                }
                variants++;
            }
        }
        if (variants == 0 || dosages + haplotypeCells + genotypeProbabilities == 0
                || ap && haplotypeCells == 0 || gp && genotypeProbabilities == 0)
            throw new IOException("Empty output interval or no measured values for a requested posterior field");
        manifest.put("variants", variants);
        manifest.put("output_sites_sha256", java.util.HexFormat.of().formatHex(outputSites.digest()));
        manifest.put("defined_DS_cells", dosages);
        manifest.put("defined_AP_cells", haplotypeCells);
        manifest.put("defined_GP_cells", genotypeProbabilities);
        if (sites != null) manifest.put("reference_allele_validation", "All output positions and alleles matched the indexed reference");
    }

    private static double[] values(Genotype g, String field, int length, int max) throws IOException {
        Object raw = g.getExtendedAttribute(field);
        if (raw == null || raw.equals(".")) return null;
        List<?> parts = raw instanceof List<?> list ? list : Arrays.asList(raw.toString().split(",", -1));
        if (parts.size() != length) throw new IOException("Incorrect cardinality of FORMAT/" + field);
        double[] result = new double[length];
        boolean missing = false;
        for (int i = 0; i < length; i++) {
            String value = parts.get(i).toString();
            if (value.equals(".")) { missing = true; continue; }
            try {
                result[i] = Double.parseDouble(value);
            } catch (NumberFormatException e) { throw new IOException("Invalid FORMAT/" + field + " number", e); }
            if (!Double.isFinite(result[i]) || result[i] < 0 || result[i] > max)
                throw new IOException("FORMAT/" + field + " is outside its probability or dosage range");
        }
        return missing ? null : result;
    }
}
