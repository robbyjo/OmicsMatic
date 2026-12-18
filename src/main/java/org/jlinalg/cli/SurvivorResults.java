/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringJoiner;
import java.util.regex.Pattern;

/** Audit the original SURVIVOR merge VCF without reordering or recomputing its calls. */
final class SurvivorResults {
    private SurvivorResults() {}

    record Summary(long records, List<String> samples) {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String TABLE = "chrom\tpos\tid\tsvtype\tchr2\tend\tlength\tstrands\tsupport"
            + "\tsupport_vector\tsupporting_inputs\n";
    private static final Set<String> TYPES = Set.of("DEL", "DUP", "INV", "INS", "TRA", "BND");
    private static final Pattern STRANDS = Pattern.compile("[+-]{2}");
    private static final Pattern BITS = Pattern.compile("[01]+");
    private static final Pattern AVERAGE = Pattern.compile("-?[0-9]+(?:\\.[0-9]+)?(?:[eE][+-]?[0-9]+)?");

    static Summary audit(Path vcf, Path result, String version, int minSupport, List<String> labels)
            throws IOException {
        boolean legacy = "1.0.3".equals(version);
        require(legacy || "1.0.6".equals(version), "Unsupported SURVIVOR version");
        require(!labels.isEmpty() && minSupport >= 0, "Invalid SURVIVOR input count or support threshold");
        require(Files.isRegularFile(vcf, LinkOption.NOFOLLOW_LINKS), "Missing SURVIVOR merge VCF");
        try (var file = new RandomAccessFile(vcf.toFile(), "r")) {
            require(file.length() > 0, "Empty SURVIVOR merge VCF");
            file.seek(file.length() - 1);
            require(file.read() == '\n', "Unterminated SURVIVOR VCF. Check the merge log for interruption");
        }
        Path pending = Files.createTempFile(result.toAbsolutePath().getParent(), ".survivor-", ".tsv");
        try {
            long records = 0;
            List<String> samples;
            try (var in = Files.newBufferedReader(vcf); var out = Files.newBufferedWriter(pending)) {
                samples = header(in, labels.size());
                out.write(TABLE);
                for (String line; (line = in.readLine()) != null;) {
                    try {
                        out.write(row(line, legacy, minSupport, labels));
                    } catch (IOException e) {
                        throw new IOException("SURVIVOR VCF record " + (records + 1) + ". " + e.getMessage(), e);
                    }
                    records++;
                }
            }
            Files.move(pending, result);
            return new Summary(records, samples);
        } finally {
            Files.deleteIfExists(pending);
        }
    }

    private static List<String> header(BufferedReader in, int count) throws IOException {
        require("##fileformat=VCFv4.1".equals(in.readLine()), "Expected SURVIVOR VCFv4.1");
        require("##source=SURVIVOR".equals(in.readLine()), "Missing SURVIVOR source header");
        String line;
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            require(!line.startsWith("##fileformat=") && !line.startsWith("##source="),
                    "Repeated SURVIVOR VCF metadata");
        }
        require(line != null && line.startsWith(COLUMNS), "Missing SURVIVOR #CHROM header or invalid columns");
        // 1.0.3 can retain duplicate names. Both versions use file order for SUPP_VEC.
        var samples = List.of(line.substring(COLUMNS.length()).split("\t", -1));
        require(samples.size() == count && samples.stream().noneMatch(String::isBlank),
                "Expected one nonempty SURVIVOR sample column per input");
        return samples;
    }

    private static String row(String line, boolean legacy, int minSupport, List<String> labels) throws IOException {
        String[] f = line.split("\t", -1);
        require(f.length == 9 + labels.size() && Arrays.stream(f).noneMatch(String::isBlank),
                "Wrong VCF column count or blank field");
        require(f[8].equals(legacy ? "GT:PSV:LN:DR:ST:TY:CO" : "GT:PSV:LN:DR:ST:QV:TY:ID:RAL:AAL:CO"),
                "Unexpected SURVIVOR FORMAT");
        Map<String, String> info = new HashMap<>();
        for (String pair : f[7].split(";", -1)) {
            int eq = pair.indexOf('=');
            require(eq > 0 && eq < pair.length() - 1
                    && info.putIfAbsent(pair.substring(0, eq), pair.substring(eq + 1)) == null,
                    "Malformed or duplicate INFO field");
        }
        String lengthKey = legacy ? "AVGLEN" : "SVLEN";
        for (String key : List.of("SUPP", "SUPP_VEC", "SVTYPE", "CHR2", "END", "STRANDS", lengthKey)) {
            require(info.containsKey(key), "Missing INFO/" + key);
        }
        String type = info.get("SVTYPE"), chr2 = info.get("CHR2"), end = info.get("END");
        String length = info.get(lengthKey), strands = info.get("STRANDS"), vector = info.get("SUPP_VEC");
        require(TYPES.contains(type), "Invalid INFO/SVTYPE");
        require(!f[0].equals(".") && !chr2.equals(".") && !chr2.isBlank()
                && integer(f[1], true) && integer(end, true), "Invalid CHROM, POS, CHR2 or END");
        require(STRANDS.matcher(strands).matches(), "Invalid INFO/STRANDS");
        // AVGLEN is printed with ostream precision, despite the legacy Integer declaration.
        require(legacy ? AVERAGE.matcher(length).matches() && Double.isFinite(Double.parseDouble(length))
                : integer(length, false), "Invalid INFO/" + lengthKey);
        require(vector.length() == labels.size() && BITS.matcher(vector).matches(),
                "Expected one SUPP_VEC bit per input");
        int support = 0;
        var inputs = new StringJoiner(",");
        for (int i = 0; i < labels.size(); i++) {
            boolean bit = vector.charAt(i) == '1';
            require(bit == supports(f[9 + i], legacy, f[0], chr2),
                    "SUPP_VEC disagrees with GT/CO for input " + (i + 1));
            if (bit) {
                support++;
                inputs.add(labels.get(i));
            }
        }
        require(Integer.toString(support).equals(info.get("SUPP")), "SUPP disagrees with SUPP_VEC");
        require(support >= minSupport, "SUPP below requested minimum");
        return String.join("\t", f[0], f[1], f[2], type, chr2, end, length, strands,
                info.get("SUPP"), vector, inputs.toString()) + "\n";
    }

    private static boolean supports(String sample, boolean legacy, String chrom, String chr2) throws IOException {
        // CO is last. In 1.0.6 an upstream ID can itself contain colons.
        int last = sample.lastIndexOf(':');
        long separators = sample.chars().filter(c -> c == ':').count();
        require(legacy ? separators == 6 : separators >= 10, "Missing SURVIVOR FORMAT fields");
        String co = sample.substring(last + 1);
        if ("NaN".equalsIgnoreCase(co)) return false;
        String prefix = chrom + "_", separator = "-" + chr2 + "_";
        for (String pair : co.split(",", -1)) {
            int split = pair.indexOf(separator, prefix.length());
            require(pair.startsWith(prefix) && split > prefix.length()
                    && integer(pair.substring(prefix.length(), split), true)
                    && integer(pair.substring(split + separator.length()), true), "Invalid FORMAT/CO coordinates");
        }
        // Both tags use strncmp(genotype, "0/0", 3). Phased and missing GTs with CO still count.
        return !sample.startsWith("0/0");
    }

    private static boolean integer(String value, boolean positive) {
        try {
            if (value.startsWith("+")) return false;
            int parsed = Integer.parseInt(value);
            return !positive || parsed > 0;
        } catch (NumberFormatException e) {
            return false;
        }
    }

    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}
