/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** P171 statistical filtering of already called SNPs and short indels. Retain original VCF fields. */
final class WheatVariantFilter {
    private WheatVariantFilter() {}

    record Summary(long records, long retained, long rejected, long unresolved, int samples) {}
    private record Calls(int missing, long total, long observed, long alternate) {}
    private enum Type { SNP, INDEL, OTHER }
    private enum Decision { KEEP, REJECT, UNRESOLVED }

    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String AUDIT = "chrom\tpos\tid\tref\talt\ttype\tmissing_calls\tsamples\tdecision\treasons\n";
    private static final Pattern BASES = Pattern.compile("[ACGTNacgtn]+");
    private static final Pattern KEY = Pattern.compile("[A-Za-z_][A-Za-z0-9_.-]*|1000G");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Set<String> METRICS = Set.of("QD","SOR","FS","MQ","MQRankSum","ReadPosRankSum");

    private record Rule(String name, boolean minimum, BigDecimal limit) {
        Rule(String name, boolean minimum, String value) { this(name, minimum, new BigDecimal(value)); }
        boolean fails(BigDecimal value) {
            int order = value.compareTo(limit);
            return minimum ? order < 0 : order > 0;
        }
    }

    private static final Rule QD = new Rule("QD",true,"2");
    private static final Rule MQR = new Rule("MQRankSum",true,"-12.5");
    private static final Rule POSR = new Rule("ReadPosRankSum",true,"-8");
    private static final List<Rule> SNP_RULES = List.of(QD, new Rule("SOR",false,"3"), new Rule("FS",false,"60"),
            new Rule("MQ",true,"40"), MQR, POSR);
    private static final List<Rule> INDEL_RULES = List.of(QD, new Rule("SOR",false,"10"),
            new Rule("FS",false,"200"), MQR, POSR);

    static Summary apply(Path input, Path out, String missing) throws IOException {
        return apply(input,out,missing,false);
    }

    /** The published script applies a chromosome call-rate threshold and a folded MAF floor. */
    static Summary apply(Path input, Path out, String missing, boolean author) throws IOException {
        require("unresolved".equals(missing) || "ignore".equals(missing), "Use unresolved or ignore for missing metrics");
        Path retained = out.resolve("retained.vcf"), decisions = out.resolve("decisions.tsv");
        long keep = 0, reject = 0, unresolved = 0;
        int samples;
        boolean createdVcf = false, createdAudit = false, complete = false;
        try {
            try (var in = FollowupSupport.textReader(input);
                 var vcf = Files.newBufferedWriter(retained, StandardOpenOption.CREATE_NEW)) {
                createdVcf = true;
                try (var audit = Files.newBufferedWriter(decisions, StandardOpenOption.CREATE_NEW)) {
                    createdAudit = true;
                    samples = header(in, vcf);
                    audit.write(AUDIT);
                    for (String line; (line = in.readLine()) != null;) {
                        try {
                            switch (decide(line, samples, missing.equals("ignore"), author, audit)) {
                                case KEEP -> { vcf.write(line); vcf.write('\n'); keep++; }
                                case REJECT -> reject++;
                                case UNRESOLVED -> unresolved++;
                            }
                        } catch (IOException ex) {
                            throw new IOException("VCF record " + (keep+reject+unresolved+1) + ". " + ex.getMessage(), ex);
                        }
                    }
                }
            }
            complete = true;
            return new Summary(keep+reject+unresolved, keep, reject, unresolved, samples);
        } finally {
            if (!complete) {
                if (createdVcf) Files.deleteIfExists(retained);
                if (createdAudit) Files.deleteIfExists(decisions);
            }
        }
    }

    private static int header(BufferedReader in, BufferedWriter out) throws IOException {
        String line = in.readLine();
        require(line != null && line.matches("##fileformat=VCFv4\\.[0-9]+"), "Expected a VCFv4.x fileformat header");
        out.write(line + "\n");
        Set<String> definitions = new HashSet<>();
        while ((line = in.readLine()) != null && line.startsWith("##")) {
            require(line.indexOf('=') > 2 && !line.startsWith("##fileformat=") && line.indexOf('\ufffd') < 0
                    && line.chars().noneMatch(Character::isISOControl), "Malformed or repeated VCF metadata");
            if (line.startsWith("##INFO=<ID=") || line.startsWith("##FORMAT=<ID=") || line.startsWith("##FILTER=<ID=")) {
                int end = line.indexOf(',');
                require(end > line.indexOf("<ID=")+4 && line.endsWith(">") && definitions.add(line.substring(0,end)),
                        "Malformed or duplicate field declaration");
            }
            out.write(line + "\n");
        }
        require(line != null && line.startsWith(HEADER), "Expected nine VCF columns through FORMAT and samples");
        String[] ids = line.substring(HEADER.length()).split("\t",-1);
        Set<String> seen = new HashSet<>();
        for (String id : ids) require(token(id) && !id.equals(".") && seen.add(id), "Invalid or duplicate sample ID");
        out.write(line + "\n");
        return ids.length;
    }

    private static Decision decide(String line, int samples, boolean ignore, boolean author, BufferedWriter audit) throws IOException {
        String[] f = new String[9];
        int offset = 0;
        for (int i = 0; i < f.length; i++) {
            int end = line.indexOf('\t',offset);
            require(end > offset, "Missing VCF column or empty field");
            f[i] = line.substring(offset,end);
            require(token(f[i]), "Unexpected whitespace or invalid UTF-8 in VCF field");
            offset = end+1;
        }
        require(!f[0].startsWith("#") && !f[0].equals("."), "Invalid chromosome or repeated header");
        try {
            require(f[1].matches("[0-9]+") && Long.parseLong(f[1]) > 0, "Expected positive POS");
        } catch (NumberFormatException ex) {
            throw new IOException("POS exceeds integer range", ex);
        }
        if (!f[5].equals(".")) require(decimal(f[5],"QUAL").signum() >= 0, "Negative QUAL");
        var reasons = new ArrayList<String>();
        String[] alts = f[4].split(",", -1);
        Type type = classify(f[3],alts,reasons);
        if (!f[6].equals("PASS") && !f[6].equals(".")) {
            Set<String> filters = new HashSet<>();
            for (String label : f[6].split(";",-1))
                require(!label.isEmpty() && !label.equals(".") && !label.equals("PASS") && !label.equals("0")
                        && filters.add(label), "Invalid or repeated FILTER label");
            reasons.add("PRIOR_FILTER");
        }
        Map<String,BigDecimal> info = metrics(f[7]);
        String[] keys = f[8].split(":",-1);
        Set<String> format = new HashSet<>();
        for (String key : keys)
            require(KEY.matcher(key).matches() && format.add(key), "Invalid or duplicate FORMAT key");
        require(keys[0].equals("GT"), "Expected GT as the first FORMAT key");
        Calls calls = countCalls(line,offset,samples,keys.length,f[4].equals(".") ? 0 : alts.length,author);
        if (author) {
            // VCFtools counts each observed chromosome, including the called allele in a partial GT.
            if (5L*calls.observed < 4L*calls.total) reasons.add("CALL_RATE_LT_0.8");
            if (type != Type.OTHER && calls.observed > 0) {
                long minor = Math.min(calls.alternate,calls.observed-calls.alternate);
                if (20L*minor < calls.observed) reasons.add("MAF_LT_0.05");
            }
        } else if (5L*calls.missing > samples) reasons.add("MISSING_CALLS_GT_20_PERCENT");
        boolean fail = !reasons.isEmpty(), unavailable = false;
        if (type != Type.OTHER) {
            for (Rule r : type == Type.SNP ? SNP_RULES : INDEL_RULES) {
                BigDecimal value = info.get(r.name);
                if (value == null) {
                    unavailable = true;
                    reasons.add((ignore ? "IGNORED_" : "MISSING_") + r.name);
                } else if (r.fails(value)) {
                    fail = true;
                    reasons.add(r.name + (r.minimum ? "_LT_" : "_GT_") + r.limit.toPlainString());
                }
            }
        }
        Decision result = fail ? Decision.REJECT : unavailable && !ignore ? Decision.UNRESOLVED : Decision.KEEP;
        audit.write(String.join("\t", f[0],f[1],f[2],f[3],f[4],type.name(),Integer.toString(calls.missing),
                Integer.toString(samples),result.name(),reasons.isEmpty() ? "PASS" : String.join(";",reasons)));
        audit.write('\n');
        return result;
    }

    private static Type classify(String ref, String[] alts, List<String> reasons) throws IOException {
        require(BASES.matcher(ref).matches(), "Invalid REF allele");
        boolean symbolic = false;
        Set<String> seen = new HashSet<>();
        for (String alt : alts) {
            require(!alt.isEmpty() && seen.add(alt.toUpperCase(Locale.ROOT)), "Empty or repeated ALT");
            if (alt.equals(".")) require(alts.length == 1, "Absent ALT in an allele list");
            else if (!BASES.matcher(alt).matches()) {
                require(alt.equals("*") || alt.matches("<[^<>]+>") || alt.contains("[") || alt.contains("]")
                        || alt.matches("[.][ACGTNacgtn]+|[ACGTNacgtn]+[.]"), "Invalid ALT allele");
                symbolic = true;
            }
        }
        String a = ref.toUpperCase(Locale.ROOT), b = alts[0].toUpperCase(Locale.ROOT);
        if (alts.length != 1) reasons.add("MULTIALLELIC");
        else if (b.equals(".") || a.equals(b)) reasons.add("NONVARIANT");
        else if (symbolic) reasons.add("SYMBOLIC");
        else if (a.indexOf('N') >= 0 || b.indexOf('N') >= 0) reasons.add("AMBIGUOUS_ALLELE");
        else if (a.length() == 1 && b.length() == 1) return Type.SNP;
        else if (a.length() == b.length()) reasons.add("MNV_OR_COMPLEX");
        else {
            // Remove shared context only for classification. Never rewrite coordinates or alleles.
            int shorter = Math.min(a.length(),b.length());
            int prefix = 0, suffix = 0;
            while (prefix < shorter && a.charAt(prefix) == b.charAt(prefix)) prefix++;
            while (prefix+suffix < shorter && a.charAt(a.length()-1-suffix) == b.charAt(b.length()-1-suffix)) suffix++;
            if (prefix+suffix != shorter) reasons.add("MNV_OR_COMPLEX");
            else {
                if (Math.abs(a.length()-b.length()) >= 50) reasons.add("INDEL_LENGTH_GE_50");
                return Type.INDEL;
            }
        }
        return Type.OTHER;
    }

    private static Map<String,BigDecimal> metrics(String field) throws IOException {
        Map<String,BigDecimal> result = new HashMap<>();
        if (field.equals(".")) return result;
        Set<String> seen = new HashSet<>();
        for (String item : field.split(";",-1)) {
            int eq = item.indexOf('=');
            String name = eq < 0 ? item : item.substring(0,eq);
            require(KEY.matcher(name).matches() && seen.add(name) && eq != item.length()-1,
                    "Invalid or duplicate INFO key " + name);
            if (METRICS.contains(name)) {
                require(eq > 0, "Expected a numeric value for " + name);
                String value = item.substring(eq+1);
                if (!value.equals(".")) result.put(name, decimal(value,name));
            }
        }
        return result;
    }

    private static BigDecimal decimal(String value, String name) throws IOException {
        try {
            require(NUMBER.matcher(value).matches() && Double.isFinite(Double.parseDouble(value)),
                    "Invalid numeric " + name);
            return new BigDecimal(value);
        } catch (NumberFormatException ex) {
            throw new IOException("Invalid numeric " + name,ex);
        }
    }

    // Walk the genotype columns in the original line. A large cohort needs no per-sample arrays.
    private static Calls countCalls(String row, int i, int samples, int fields, int alternatives, boolean author)
            throws IOException {
        int absent = 0;
        long total = 0, observed = 0, alternate = 0;
        for (int sample = 0; sample < samples; sample++) {
            boolean unknown = false;
            int ploidy = 0;
            while (true) {
                ploidy++;
                require(i < row.length(), "Truncated genotype or sample list");
                if (row.charAt(i) == '.') {
                    unknown = true;
                    i++;
                } else {
                    int start = i;
                    long allele = 0;
                    while (i < row.length() && row.charAt(i) >= '0' && row.charAt(i) <= '9') {
                        allele = 10*allele + row.charAt(i++) - '0';
                        require(allele <= alternatives, "GT allele index exceeds ALT count");
                    }
                    require(i > start, "Missing or malformed GT allele");
                    observed++;
                    if (allele == 1) alternate++;
                }
                if (i == row.length() || row.charAt(i) == ':' || row.charAt(i) == '\t') break;
                char separator = row.charAt(i++);
                require(separator == '|' || separator == '/', "Expected a phased or unphased GT separator");
            }
            // VCFtools v0.1.16 counts one chromosome for a lone dot and two for ./.
            if (author) require(ploidy == 2 || (unknown && ploidy == 1), "Author profile requires diploid GT calls or a lone dot");
            total += ploidy;
            if (unknown) absent++;
            int values = 1;
            while (i < row.length() && row.charAt(i) == ':') {
                require(++values <= fields, "More sample values than FORMAT keys");
                int start = ++i;
                while (i < row.length() && row.charAt(i) != ':' && row.charAt(i) != '\t') {
                    require(valid(row.charAt(i++)), "Invalid FORMAT value");
                }
                require(i > start, "Empty FORMAT value");
            }
            // VCF permits trailing FORMAT entries to be omitted. Count all sample columns.
            if (sample+1 == samples) require(i == row.length(), "Too many sample columns");
            else require(i < row.length() && row.charAt(i++) == '\t', "Too few sample columns");
        }
        return new Calls(absent,total,observed,alternate);
    }

    private static boolean token(String value) {
        if (value.isEmpty()) return false;
        for (int i = 0; i < value.length(); i++) if (!valid(value.charAt(i))) return false;
        return true;
    }
    private static boolean valid(char c) {
        return c != '\ufffd' && !Character.isWhitespace(c) && !Character.isISOControl(c);
    }
    private static void require(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }
}
