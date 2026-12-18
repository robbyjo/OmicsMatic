/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Stream the documented P248 per-caller filters, retaining original VCF rows and an audit of every decision. */
final class CropSvFilter {
    private CropSvFilter() {}

    record Summary(long records, long retained, long missing) {}
    private record Decision(boolean keep, boolean missing) {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String AUDIT = "chrom\tpos\tid\tsvtype\tlength\tqual\tre\tdp\tdecision\treason\n";
    private static final Set<String> TYPES = Set.of("INS","DEL","INV","DUP","DUP:TANDEM","DUP:INT","BND");
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([^,<>\\s]+),length=([0-9]+)(?:,[^<>]+)?>");
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.-]*");
    private static final Pattern GT = Pattern.compile("[01.](?:[/|][01.])?");
    private static final Pattern NUMBER = Pattern.compile("[0-9]+");
    private static final Pattern QUALITY = Pattern.compile("(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static Summary apply(Path raw, Path filtered, Path decisions, String caller, String sample) throws IOException {
        boolean cute = "cutesv".equals(caller);
        require(cute || "svim".equals(caller), "Choose cutesv or svim");
        require(sample != null && token(sample), "Invalid expected sample");
        require(Files.isRegularFile(raw, LinkOption.NOFOLLOW_LINKS), "Missing original VCF");
        try (var file = new RandomAccessFile(raw.toFile(),"r")) {
            require(file.length() > 0, "Empty original VCF");
            file.seek(file.length()-1);
            require(file.read() == '\n', "Truncated original VCF. Check the caller log");
        }
        long records = 0, retained = 0, missing = 0;
        boolean createdVcf = false, createdAudit = false, complete = false;
        try {
            try (var reader = Files.newBufferedReader(raw);
                 var vcf = Files.newBufferedWriter(filtered, StandardOpenOption.CREATE_NEW)) {
                createdVcf = true;
                try (var audit = Files.newBufferedWriter(decisions, StandardOpenOption.CREATE_NEW)) {
                    createdAudit = true;
                    var contigs = header(reader, vcf, cute ? "cuteSV-2.1.1" : "SVIM-v2.0.0", sample);
                    audit.write(AUDIT);
                    for (String line; (line = reader.readLine()) != null;) {
                        records++;
                        try {
                            Decision result = decide(line, contigs, cute, audit);
                            if (result.missing()) missing++;
                            if (result.keep()) {
                                vcf.write(line);
                                vcf.write('\n');
                                retained++;
                            }
                        } catch (IOException e) {
                            throw new IOException(caller + " VCF record " + records + ". " + e.getMessage(),e);
                        }
                    }
                }
            }
            complete = true;
            return new Summary(records, retained, missing);
        } finally {
            if (!complete) {
                if (createdVcf) Files.deleteIfExists(filtered);
                if (createdAudit) Files.deleteIfExists(decisions);
            }
        }
    }

    private static Map<String,Long> header(BufferedReader reader, BufferedWriter vcf, String release,
                                           String sample) throws IOException {
        String line = reader.readLine();
        require("##fileformat=VCFv4.2".equals(line), "Expected VCFv4.2");
        vcf.write(line + "\n");
        boolean source = false;
        var contigs = new HashMap<String,Long>();
        while ((line = reader.readLine()) != null && line.startsWith("##")) {
            require(line.indexOf('=') > 2 && !line.startsWith("##fileformat=")
                    && line.chars().noneMatch(Character::isISOControl), "Malformed VCF header");
            if (line.startsWith("##source=")) {
                require(!source && line.equals("##source=" + release), "Expected one " + release + " source line");
                source = true;
            } else if (line.startsWith("##contig=")) {
                var m = CONTIG.matcher(line);
                require(m.matches(), "Invalid contig declaration");
                long length = unsigned(m.group(2),"contig length");
                require(length > 0 && contigs.putIfAbsent(m.group(1),length) == null, "Invalid or repeated contig");
            }
            vcf.write(line + "\n");
        }
        require(source && !contigs.isEmpty(), "Missing source or contig metadata");
        require((COLUMNS + sample).equals(line), "Expected ten VCF columns and matching sample");
        vcf.write(line + "\n");
        return contigs;
    }

    private static Decision decide(String line, Map<String,Long> contigs, boolean cute, BufferedWriter audit)
            throws IOException {
        String[] f = line.split("\t",-1);
        require(f.length == 10 && !line.startsWith("#"), "Expected exactly ten VCF columns");
        for (String field : f) require(token(field), "Empty field, whitespace or control character");
        long pos = unsigned(f[1],"POS");
        long limit = contigs.getOrDefault(f[0],0L);
        require(pos > 0 && pos <= limit, "Invalid contig or POS");
        require(!f[3].equals(".") && !f[4].equals(".") && !f[4].contains(","), "Expected REF and one ALT");
        double qual = -1;
        if (!f[5].equals(".")) {
            require(QUALITY.matcher(f[5]).matches(), "Invalid QUAL");
            qual = Double.parseDouble(f[5]);
            require(Double.isFinite(qual), "Nonfinite QUAL");
        }
        var info = new HashMap<String,String>();
        for (String item : f[7].split(";",-1)) {
            int eq = item.indexOf('=');
            String key = eq < 0 ? item : item.substring(0,eq);
            String value = eq < 0 ? "" : item.substring(eq+1);
            require(KEY.matcher(key).matches() && eq != item.length()-1 && info.putIfAbsent(key,value) == null,
                    "Invalid or duplicate INFO field");
        }
        String type = info.getOrDefault("SVTYPE",".");
        require(TYPES.contains(type), "Missing or unsupported SVTYPE");
        String[] keys = f[8].split(":",-1), values = f[9].split(":",-1);
        require(keys.length == values.length && keys[0].equals("GT") && GT.matcher(values[0]).matches(),
                "Expected biallelic GT and complete FORMAT fields");
        var format = new HashMap<String,String>();
        for (int i = 0; i < keys.length; i++)
            require(KEY.matcher(keys[i]).matches() && !values[i].isEmpty()
                    && format.putIfAbsent(keys[i],values[i]) == null, "Invalid or duplicate FORMAT field");

        String re = info.getOrDefault("RE","."), dp = format.getOrDefault("DP",".");
        long reads = re.equals(".") ? -1 : unsigned(re,"INFO/RE");
        long depth = dp.equals(".") ? -1 : unsigned(dp,"FORMAT/DP");
        String span = info.getOrDefault("SVLEN","."), endpoint = info.getOrDefault("END",".");
        long length = -1;
        if (!span.equals("."))
            length = unsigned(span.startsWith("-") || span.startsWith("+") ? span.substring(1) : span,"SVLEN");
        long end = endpoint.equals(".") ? -1 : unsigned(endpoint,"END");
        if (end >= 0) require(end > 0 && end <= limit, "END outside contig");
        // SVIM inversions use the guide's difference of endpoints, with no inclusive adjustment.
        boolean inversion = !cute && type.equals("INV");
        if (inversion) length = end < 0 ? -1 : Math.abs(end-pos);

        var reasons = new StringJoiner(",");
        boolean missing = false;
        if (!f[6].equals("PASS")) reasons.add("NOT_PASS");
        if (type.equals("BND")) {
            // Breakends lack a local span and are always excluded, independent of depth.
            reasons.add("BND");
        } else {
            if (length < 0) {
                missing = true;
                reasons.add(inversion ? "MISSING_END" : "MISSING_SVLEN");
            } else if (length == 0) reasons.add("ZERO_LENGTH");
            else if (length >= 20_000) reasons.add("LENGTH_GE_20000");
            if (cute) {
                if (reads < 0) {
                    missing = true;
                    reasons.add("MISSING_RE");
                } else if (reads < 4) reasons.add("RE_LT_4");
            } else {
                if (qual < 0) {
                    missing = true;
                    reasons.add("MISSING_QUAL");
                } else if (qual < 10) reasons.add("QUAL_LT_10");
                if (depth < 0) {
                    missing = true;
                    reasons.add("MISSING_DP");
                } else if (depth < 4) reasons.add("DP_LT_4");
            }
        }
        boolean keep = reasons.length() == 0;
        audit.write(String.join("\t",f[0],f[1],f[2],type,length < 0 ? "." : Long.toString(length),
                f[5],re,dp,keep ? "KEEP" : "EXCLUDE",keep ? "PASS" : reasons.toString()) + "\n");
        return new Decision(keep,missing);
    }

    private static long unsigned(String value, String name) throws IOException {
        require(NUMBER.matcher(value).matches(), "Invalid " + name);
        try {
            return Long.parseLong(value);
        } catch (NumberFormatException e) {
            throw new IOException("Out-of-range " + name,e);
        }
    }

    private static boolean token(String s) {
        return !s.isEmpty() && s.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c));
    }

    private static void require(boolean valid, String detail) throws IOException {
        if (!valid) throw new IOException(detail);
    }
}
