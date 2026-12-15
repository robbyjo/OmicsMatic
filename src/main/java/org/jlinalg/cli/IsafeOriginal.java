/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** Runs the unchanged iSAFE 1.1.1 scoring program on a phased target population. */
final class IsafeOriginal {
    static final String HELP = """
            isafe original --hap FILE | --vcf FILE --region CHR:START-END --ancestral FASTA
              --isafe-dir CHECKOUT --python PYTHON3 --out NEW [--mode isafe|safe]
              [--region CHR:START-END] [--window N] [--step N] [--top-k N] [--max-rank N]
              [--max-frequency F] [--min-region-sites N] [--min-region-bp N]
              [--max-region-bp N] [--max-gap-bp N] [--ignore-gaps true] [--timeout-seconds N]
            Supply the iSAFE v1.1.1 checkout and a Python environment with NumPy and pandas.
            HAP is tab-delimited position plus phased, polarized 0/1 haplotypes; gzip is supported.
            Indexed bgzipped VCF or BCF additionally requires Unix bcftools and tr; use a single-contig ancestral FASTA.
            The original result is scores.iSAFE.out or scores.SAFE.out. Missing prerequisites return SKIP3.
            """;
    private static final Set<String> OPTIONS = Set.of("hap","vcf","region","ancestral","isafe-dir","python","out",
            "mode","window","step","top-k","max-rank","max-frequency","min-region-sites","min-region-bp",
            "max-region-bp","max-gap-bp","ignore-gaps","timeout-seconds");
    private static final Map<String,String> MODULES = Map.of(
            "__init__.py","82f55f75c09b9622deeb8ddb4721de70eacfe24fa027faf60cf58f609f4f3d83",
            "isafe.py","d9b24b2a6b927c5f681a7458dd002b63c6eb81625de994c429c31728bfd15573",
            "isafeclass.py","403b45914acc375f561a3d321108057a035288ffad9fcaaa7b9f8a533bc94e92",
            "safeclass.py","b34d8f12231ce88a4cd15d6a3c83f635492436e13b74c7f143421a73f0f9dd6c",
            "bcftools.py","a831c38d517b9fd5350169e5a673e033b73455e1b593669ed101d2d6f17cff8b",
            "utils.py","db65bb7e2072f3705a1dad53487a09a1d09d21c0666698e64e361cf68b2ee221");
    private static final Map<String,String> INTEGER_ARGS = Map.of("window","--window","step","--step",
            "top-k","--topk","max-rank","--MaxRank","min-region-sites","--MinRegionSize-ps",
            "min-region-bp","--MinRegionSize-bp","max-region-bp","--MaxRegionSize","max-gap-bp","--MaxGapSize");
    private static final Pattern REGION = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.-]*:([0-9]+)-([0-9]+)");
    private static final String LAUNCH = "import sys;sys.path.insert(0,sys.argv.pop(1));from isafe.isafe import run;run()";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Map<String,String> opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("isafe","original",opts,out,err,
                    (dir,manifest,warnings) -> execute(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See isafe original --help.");
            return 2;
        }
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        boolean hap = opts.containsKey("hap");
        if (hap == opts.containsKey("vcf")) throw new IllegalArgumentException("Supply exactly one of --hap and --vcf");
        if (hap && opts.containsKey("ancestral")) throw new IllegalArgumentException("--ancestral applies to VCF input");
        String mode = opts.getOrDefault("mode","isafe");
        if (!mode.equals("isafe") && !mode.equals("safe")) throw new IllegalArgumentException("--mode expects isafe or safe");
        boolean safe = mode.equals("safe");
        String region = opts.getOrDefault("region","").replace(",","");
        long lo = 1, hi = Long.MAX_VALUE;
        if (!region.isEmpty() || !hap) {
            var match = REGION.matcher(region);
            if (!match.matches()) throw new IllegalArgumentException("--region expects CHR:START-END");
            lo = Long.parseLong(match.group(1)); hi = Long.parseLong(match.group(2));
            if (lo < 1 || lo > hi) throw new IllegalArgumentException("Invalid region coordinates");
        }
        double maxFrequency = FollowupSupport.number(opts,"max-frequency",0.95);
        if (!(maxFrequency > 0 && maxFrequency <= 1)) throw new IllegalArgumentException("--max-frequency must be in (0,1]");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String type = hap ? "hap" : "vcf";
        Path input = file(opts.get(type));
        Path checkout = opts.containsKey("isafe-dir") ? Path.of(opts.get("isafe-dir")).toAbsolutePath().normalize() : null;
        if (checkout == null) throw new NoSuchFileException("Provide the iSAFE v1.1.1 checkout with --isafe-dir");
        for (var module : MODULES.entrySet()) {
            Path f = file(checkout.resolve("isafe").resolve(module.getKey()).toString());
            if (!FollowupSupport.hash(f).equals(module.getValue()))
                throw new NoSuchFileException("Restore the unmodified iSAFE v1.1.1 module " + module.getKey());
        }
        String python = FollowupSupport.executable(opts.getOrDefault("python","python3"));
        List<String> launch = List.of(python,"-B","-I","-c",LAUNCH,checkout.toString());
        List<String> probe = new ArrayList<>(launch);
        probe.add("--version");
        try {
            FollowupSupport.process(probe,dir,Math.min(30,timeout));
        } catch (IOException missing) {
            throw new NoSuchFileException("Restore a Python 3 environment with NumPy and pandas: " + missing.getMessage());
        }
        if (!Files.readString(dir.resolve("external.log")).contains("iSAFE v1.1.1"))
            throw new NoSuchFileException("The configured iSAFE runtime did not identify version 1.1.1");
        var command = new ArrayList<>(launch);
        var hashes = new LinkedHashMap<String,String>();
        hashes.put(type,FollowupSupport.hash(input));
        manifest.put("original_release","iSAFE v1.1.1 (1df65e20ec6be0a53cc121f1bbebd7d4ccd204c7)");
        manifest.put("input_sha256",hashes);
        manifest.put("original_module_sha256",MODULES);
        manifest.put("mode",mode);
        manifest.put("target_format",type);
        command.addAll(List.of("--format",type,"--output","scores"));
        if (!region.isEmpty()) command.addAll(List.of("--region",region));
        if (safe) command.add("--SAFE");
        if (FollowupSupport.bool(opts,"ignore-gaps",false)) command.add("--IgnoreGaps");
        for (var arg : INTEGER_ARGS.entrySet()) {
            if (opts.containsKey(arg.getKey())) command.addAll(List.of(arg.getValue(),Integer.toString(
                    FollowupSupport.integer(opts,arg.getKey(),1,1,Integer.MAX_VALUE))));
        }
        if (opts.containsKey("max-frequency")) command.addAll(List.of("--MaxFreq",Double.toString(maxFrequency)));
        Map<Long,Double> expected = null;
        List<Path> links = new ArrayList<>();
        try {
            if (hap) {
                expected = hapFrequencies(input,lo,hi,safe,maxFrequency);
                command.addAll(List.of("--input",input.toString()));
            } else {
                stageVcf(opts,input,dir,command,links,hashes,timeout);
            }
            FollowupSupport.process(command,dir,timeout);
            Path result = dir.resolve(safe ? "scores.SAFE.out" : "scores.iSAFE.out");
            // bcftools region selection also returns records starting left of the interval whose span overlaps it.
            verifyOutput(result,safe,hap ? lo : 1,hi,expected,manifest,warnings);
            manifest.put("score_sha256",FollowupSupport.hash(result));
        } finally {
            for (Path link : links) Files.deleteIfExists(link);
        }
    }

    private static Path file(String name) throws IOException {
        Path path = Path.of(name).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException(path.toString());
        return path;
    }

    private static void stageVcf(Map<String,String> opts, Path input, Path dir, List<String> command,
                                 List<Path> links, Map<String,String> hashes, int timeout) throws Exception {
        if (System.getProperty("os.name").startsWith("Windows"))
            throw new NoSuchFileException("Use a Unix host for the original bcftools VCF workflow");
        if (!opts.containsKey("ancestral")) throw new NoSuchFileException("Provide the assay-matched single-contig ancestral FASTA with --ancestral");
        Path ancestral = file(opts.get("ancestral"));
        validateAncestral(ancestral);
        String name = input.getFileName().toString();
        String staged = name.endsWith(".vcf.gz") ? "target.vcf.gz" : name.endsWith(".bcf") ? "target.bcf" : "";
        if (staged.isEmpty()) throw new IllegalArgumentException("VCF input must end in .vcf.gz or .bcf");
        String suffix = Files.isRegularFile(Path.of(input + ".csi")) ? ".csi" : ".tbi";
        Path index = file(input + suffix);
        try {
            FollowupSupport.process(List.of("bcftools","--version"),dir,Math.min(30,timeout));
            FollowupSupport.process(List.of("bcftools","plugin","-l"),dir,Math.min(30,timeout));
            if (!Files.readAllLines(dir.resolve("external.log")).contains("check-ploidy"))
                throw new IOException("bcftools check-ploidy plugin missing");
            FollowupSupport.process(List.of("sh","-c","command -v tr"),dir,Math.min(5,timeout));
        } catch (IOException e) {
            throw new NoSuchFileException("Restore bcftools, its check-ploidy plugin, and tr on PATH: " + e.getMessage());
        }
        hashes.put("variant_index",FollowupSupport.hash(index));
        hashes.put("ancestral",FollowupSupport.hash(ancestral));
        // The original VCF reader invokes a shell internally. Pass only fixed safe filenames.
        for (var entry : Map.of(staged,input,staged+suffix,index,"ancestral.fa",ancestral).entrySet()) {
            Path link = dir.resolve(entry.getKey());
            Files.createSymbolicLink(link,entry.getValue());
            links.add(link);
        }
        command.addAll(List.of("--input",staged,"--AA","ancestral.fa"));
    }

    static void validateAncestral(Path fasta) throws IOException {
        try (var reader = Files.newBufferedReader(fasta)) {
            String first = reader.readLine();
            if (first == null || !first.startsWith(">")) throw new IOException("Ancestral input must be a single-contig FASTA");
            long bases = 0;
            for (String line; (line=reader.readLine()) != null;) {
                if (line.startsWith(">")) throw new IOException("Supply a FASTA for the selected contig only");
                for (int i=0; i<line.length(); i++) {
                    char c = Character.toUpperCase(line.charAt(i));
                    if ("ACGTNRYSWKMBDHV.-".indexOf(c) < 0) throw new IOException("Invalid ancestral FASTA sequence");
                }
                bases += line.length();
            }
            if (bases==0) throw new IOException("The ancestral FASTA is empty");
        }
    }

    static Map<Long,Double> hapFrequencies(Path input, long lo, long hi, boolean safe, double maxFrequency) throws IOException {
        var expected = new LinkedHashMap<Long,Double>();
        boolean gzip = input.getFileName().toString().endsWith(".gz");
        int width = 0, lineNumber = 0;
        long last = 0;
        try (var bytes = Files.newInputStream(input);
             var reader = new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(bytes) : bytes,StandardCharsets.UTF_8))) {
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                int comment = line.indexOf('#');
                if (comment >= 0) line = line.substring(0,comment);
                if (line.isBlank()) continue;
                String[] fields = line.split("\t",-1);
                if (width == 0) width = fields.length;
                if (fields.length != width || width < 3) throw new IOException("Inconsistent HAP dimensions at line " + lineNumber);
                long pos;
                try { pos = Long.parseLong(fields[0]); } catch (NumberFormatException e) { throw new IOException("Invalid HAP position at line " + lineNumber); }
                if (pos <= last) throw new IOException("HAP positions must be positive and strictly increasing at line " + lineNumber);
                last = pos;
                int ones = 0;
                for (int k=1; k<width; k++) {
                    if (fields[k].equals("1")) ones++;
                    else if (!fields[k].equals("0")) throw new IOException("HAP alleles must be polarized 0 or 1 at line " + lineNumber);
                }
                double frequency = (double)ones/(width-1);
                if (pos >= lo && pos <= hi && frequency > 0 && frequency < 1 && (safe || frequency < maxFrequency))
                    expected.put(pos,frequency);
            }
        }
        return expected;
    }

    static void verifyOutput(Path result, boolean safe, long lo, long hi, Map<Long,Double> expected,
                             Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (!Files.isRegularFile(result)) throw new IOException("The original program did not produce its score table");
        String header = safe ? "POS\tSAFE\tDAF\tphi\tkappa" : "POS\tiSAFE\tDAF";
        long count = 0, nonfinite = 0, previous = 0;
        try (BufferedReader reader = Files.newBufferedReader(result)) {
            if (!header.equals(reader.readLine())) throw new IOException("Unexpected iSAFE score header");
            for (String line; (line=reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != (safe ? 5 : 3)) throw new IOException("Incomplete original score record");
                try {
                    long position = Long.parseLong(fields[0]);
                    double frequency = Double.parseDouble(fields[2]);
                    if (position < lo || position > hi || position <= previous || !(frequency > 0 && frequency < 1))
                        throw new IOException("Invalid sorted position or derived allele frequency in original output");
                    if (expected != null && (!expected.containsKey(position) || Math.abs(expected.get(position)-frequency)>1e-12))
                        throw new IOException("Original score position or frequency differs from HAP input at " + position);
                    previous = position;
                    for (int k=1; k<fields.length; k++) {
                        if (k!=2 && (fields[k].isEmpty() || !Double.isFinite(Double.parseDouble(fields[k])))) nonfinite++;
                    }
                } catch (NumberFormatException e) { throw new IOException("Invalid numeric field in original score output",e); }
                count++;
            }
        }
        // Sliding-window iSAFE reports its candidate ranks; whole-region SAFE covers every polymorphic HAP site.
        if (expected != null) {
            if (safe && count != expected.size()) throw new IOException("Incomplete original SAFE scores for polymorphic HAP variants");
            manifest.put("input_sites_passing_frequency_filter",expected.size());
        }
        if (count==0) warnings.add("The original score table contains no reported variants after site and candidate filtering.");
        if (nonfinite>0) warnings.add("The original output contains " + nonfinite + " undefined or nonfinite numeric fields.");
        manifest.put("reported_variants",count);
        manifest.put("original_nonfinite_fields",nonfinite);
    }
}
