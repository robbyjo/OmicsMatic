/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Validate SVIM-asm 1.0.2/1.0.3 sequence-resolved VCFs without dropping or normalizing calls. */
final class SvimAsmVcf {
    private SvimAsmVcf() {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String HEADER = "chrom\tpos\tid\tsvtype\tend\tsvlen\tfilter\tgt\tcn\tcutpaste\treads\n";
    private static final Pattern CONTIG = Pattern.compile("##contig=<ID=([^,<>\\s]+),length=([0-9]+)>");
    private static final Pattern INFO = Pattern.compile(
            "SVTYPE=(DEL|INS|INV|DUP:TANDEM|DUP:INT|BND)(;CUTPASTE)?(?:;END=([0-9]+))?(?:;SVLEN=(-?[0-9]+))?");
    private static final Pattern DNA = Pattern.compile("[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+");
    private static final Pattern BREAKEND = Pattern.compile("(N?)([\\[\\]])([^\\[\\]\\s]+):([0-9]+)\\2(N?)");
    private static final Set<String> GT = Set.of("1/1", "1/0", "0/1");

    private record Header(Map<String,Long> contigs, boolean reads) {}
    // The caller writes two independently numbered records per breakend event, with no MATEID.
    private record Side(String chrom, long pos, boolean after) {}
    private record Junction(Side local, Side remote, String gt) {}

    static long summarize(Path vcf, Path table, String sample, String version) throws IOException {
        require(sample != null && !sample.isBlank() && clean(sample), "Invalid expected sample");
        require("1.0.2".equals(version) || "1.0.3".equals(version), "Expected SVIM-asm 1.0.2 or 1.0.3");
        require(Files.isRegularFile(vcf, LinkOption.NOFOLLOW_LINKS), "Missing original variants.vcf");
        try (var file = new RandomAccessFile(vcf.toFile(), "r")) {
            require(file.length() > 0, "Empty variants.vcf");
            file.seek(file.length() - 1);
            require(file.read() == '\n', "Truncated variants.vcf. Check the SVIM-asm log");
        }
        long records = 0;
        var counts = new HashMap<String,Long>();
        var pending = new HashMap<Junction,Integer>();
        boolean created = false, complete = false;
        try {
            try (var reader = Files.newBufferedReader(vcf);
                 var writer = Files.newBufferedWriter(table, StandardOpenOption.CREATE_NEW)) {
                created = true;
                Header header = header(reader, sample, version);
                writer.write(HEADER);
                for (String line; (line = reader.readLine()) != null;) {
                    records++;
                    try {
                        writer.write(row(line, header, counts, pending));
                    } catch (IOException e) {
                        throw new IOException("SVIM-asm VCF record " + records + ". " + e.getMessage(), e);
                    }
                }
                require(pending.isEmpty(), "Unpaired SVIM-asm breakend. Check for a truncated VCF");
            }
            complete = true;
            return records;
        } finally {
            if (created && !complete) Files.deleteIfExists(table);
        }
    }

    private static Header header(BufferedReader reader, String sample, String version) throws IOException {
        require("##fileformat=VCFv4.2".equals(reader.readLine()), "Expected VCFv4.2");
        var contigs = new HashMap<String,Long>();
        boolean source = false, reads = false;
        String line;
        while ((line = reader.readLine()) != null && line.startsWith("##")) {
            require(line.indexOf('=') > 2 && !line.endsWith("=") && !line.startsWith("##fileformat=")
                    && line.chars().noneMatch(Character::isISOControl), "Malformed VCF metadata");
            if (line.startsWith("##source=")) {
                require(!source && line.equals("##source=SVIM-asm-v" + version),
                        "Expected one SVIM-asm-v" + version + " source line");
                source = true;
            } else if (line.startsWith("##contig=")) {
                var match = CONTIG.matcher(line);
                require(match.matches(), "Invalid VCF contig declaration");
                long length = number(match.group(2), "contig length");
                require(length > 0 && contigs.putIfAbsent(match.group(1), length) == null,
                        "Invalid or duplicate contig");
            } else if (line.startsWith("##INFO=<ID=READS,")) {
                require(!reads, "Duplicate READS metadata");
                reads = true;
            }
        }
        require(source && !contigs.isEmpty(), "Missing SVIM-asm source or contig metadata");
        require((COLUMNS + sample).equals(line), "Expected ten VCF columns and matching sample");
        return new Header(contigs, reads);
    }

    private static String row(String line, Header header, Map<String,Long> counts,
                              Map<Junction,Integer> pending) throws IOException {
        String[] f = line.split("\t", -1);
        require(f.length == 10 && !line.startsWith("#"), "Expected ten VCF columns");
        for (String field : f) require(clean(field), "Unexpected whitespace in VCF field");
        // --query_names appends READS verbatim, including punctuation in the assembly identifiers.
        int names = f[7].indexOf(";READS=");
        require(header.reads == (names >= 0), "READS field disagrees with header");
        String reads = names < 0 ? "." : f[7].substring(names + 7);
        require(!reads.isEmpty(), "Empty READS field");
        var info = INFO.matcher(names < 0 ? f[7] : f[7].substring(0, names));
        require(info.matches(), "Expected original SVIM-asm INFO fields");
        String type = info.group(1);
        boolean cut = info.group(2) != null;
        String endText = info.group(3), lenText = info.group(4);
        boolean bnd = type.equals("BND"), tandem = type.equals("DUP:TANDEM"), inv = type.equals("INV");
        require(!cut || type.equals("DUP:INT") || type.equals("INS"), "Unexpected CUTPASTE");
        require((endText == null) == bnd && (lenText == null) == (bnd || inv), "Wrong END or SVLEN fields");
        String id = "svim_asm." + type.replace(':', '_') + "." + counts.merge(type, 1L, Long::sum);
        require(f[2].equals(id), "Unexpected variant ID or record order");
        require(f[5].equals(".") && (f[6].equals("PASS") || inv && f[6].equals("incomplete_inversion")
                || tandem && f[6].equals("not_fully_covered")), "Unexpected QUAL or FILTER");
        String[] values = f[9].split(":", -1);
        require((tandem ? "GT:CN" : "GT").equals(f[8]) && values.length == (tandem ? 2 : 1)
                && GT.contains(values[0]), "Unexpected FORMAT or genotype");
        if (tandem) require(number(values[1], "CN") >= 2, "Expected a tandem copy number of at least two");
        long limit = header.contigs.getOrDefault(f[0], 0L), pos = number(f[1], "POS");
        require(limit > 0 && pos > 0 && pos - (bnd ? 1 : 0) <= limit, "Invalid contig or POS");
        if (bnd) {
            checkBreakend(f, pos, header.contigs, pending);
        } else {
            long end = number(endText, "END");
            require(end >= 0 && end <= limit, "END outside the contig");
            checkAlleles(type, f[3], f[4], pos, end, inv ? 0 : number(lenText, "SVLEN"), limit);
        }
        return String.join("\t", f[0], f[1], f[2], type, bnd ? "." : endText, bnd || inv ? "." : lenText,
                f[6], values[0], tandem ? values[1] : ".", Boolean.toString(cut), reads) + "\n";
    }

    private static void checkAlleles(String type, String ref, String alt, long pos, long end, long len, long limit)
            throws IOException {
        // The caller clamps POS to one for an indel starting at zero. Its preceding base is empty.
        switch (type) {
            case "DEL" -> {
                long start = alt.isEmpty() ? 0 : pos;
                require(pos == Math.max(1, start) && end > start && len == start - end
                        && DNA.matcher(ref).matches() && alt.length() <= 1 && ref.startsWith(alt)
                        && ref.length() - alt.length() == -len, "Invalid sequence deletion");
            }
            case "INS" -> {
                // Near a contig end SVLEN is capped at the remaining reference length, even for a longer ALT.
                require(pos == Math.max(1, end) && len >= 0 && len <= limit - end
                        && ref.length() == (end == 0 ? 0 : 1) && alt.startsWith(ref)
                        && DNA.matcher(alt).matches(), "Invalid sequence insertion");
            }
            case "INV" -> require(end >= pos && ref.length() == end - pos + 1 && ref.length() == alt.length()
                    && DNA.matcher(ref).matches() && DNA.matcher(alt).matches(), "Invalid sequence inversion");
            case "DUP:TANDEM", "DUP:INT" -> require(end >= pos && len == end - pos + 1
                    && ref.equals("N") && alt.equals("<" + type + ">"), "Invalid duplication");
            default -> throw new IOException("Unexpected SVTYPE");
        }
    }

    private static void checkBreakend(String[] f, long pos, Map<String,Long> contigs, Map<Junction,Integer> pending)
            throws IOException {
        var m = BREAKEND.matcher(f[4]);
        require(f[3].equals("N") && m.matches() && (m.group(1).isEmpty() != m.group(5).isEmpty()),
                "Invalid breakend alleles");
        long other = number(m.group(4), "breakend position");
        // SVIM-asm clips to the contig length before adding one to the zero-based coordinate.
        require(other > 0 && other - 1 <= contigs.getOrDefault(m.group(3), -1L), "Invalid remote breakend position");
        Side local = new Side(f[0], pos, !m.group(1).isEmpty());
        Side remote = new Side(m.group(3), other, m.group(2).equals("]"));
        var mate = new Junction(remote, local, f[9]);
        Integer previous = pending.get(mate);
        if (previous == null) pending.merge(new Junction(local, remote, f[9]), 1, Integer::sum);
        else if (previous == 1) pending.remove(mate);
        else pending.put(mate, previous - 1);
    }

    private static boolean clean(String text) {
        return text.chars().noneMatch(c -> Character.isISOControl(c) || Character.isWhitespace(c));
    }

    private static long number(String s, String field) throws IOException {
        try {
            return Long.parseLong(s);
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid " + field, ex);
        }
    }

    private static void require(boolean condition, String message) throws IOException {
        if (!condition) throw new IOException(message);
    }
}
