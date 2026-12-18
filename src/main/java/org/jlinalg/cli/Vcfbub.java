/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;

/** P109 graph VCF filtering with vcfbub 0.1.0 semantics, including nonlocal parent rescue. */
final class Vcfbub {
    private Vcfbub() {}

    private static final String COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
    private static final Pattern LEVEL = Pattern.compile("[+-]?[0-9]+");
    private static final Pattern POSITION = Pattern.compile("[0-9]+");
    private static final Pattern QUALITY = Pattern.compile("[0-9]+(?:\\.[0-9]*)?(?:[Ee][+-]?[0-9]+)?");

    static long filter(Path input, Path output, String stage) throws IOException {
        // P109 Supplementary Method 6 uses -r 100000 alone for population genotyping.
        int maxRef = "population".equals(stage) ? 100_000 : 10_000_000;
        return filter(input, output, stage, maxRef, 100_000);
    }

    // Package-local overload for exercising boundary cases without multi-megabyte fixtures.
    static long filter(Path input, Path output, String stage, int maxRef, int maxAllele) throws IOException {
        if (stage == null || !Set.of("reference","alleles","both","population").contains(stage))
            throw new IOException("Choose reference, alleles, both or population");
        if (maxRef < 0 || maxAllele < 0) throw new IOException("Invalid maximum allele length");
        if (!Files.isRegularFile(input)) throw new IOException("Expected an existing graph VCF");
        if (Files.exists(output,LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(output.toString());

        boolean checkAlleles = stage.equals("alleles") || stage.equals("both");
        var selection = new Selection(!stage.equals("alleles"), checkAlleles, maxRef, maxAllele);
        Scan first = scan(input,selection,null);
        selection.finish();
        boolean created = false, complete = false;
        try {
            Scan second;
            try (var writer = Files.newBufferedWriter(output,StandardOpenOption.CREATE_NEW)) {
                created = true;
                second = scan(input,selection,writer);
            }
            if (!Arrays.equals(first.digest(),second.digest())) throw new IOException("Graph VCF changed between passes");
            complete = true;
            return second.written();
        } finally {
            if (created && !complete) Files.deleteIfExists(output);
        }
    }

    private record Site(String id, String parent, int level, int reference, int longest) {
        boolean kept(Set<String> popped, boolean tooLong) {
            if (level <= 0 && !tooLong) return true;
            return popped.contains(parent) && !popped.contains(id);
        }
    }

    private static final class Selection {
        final boolean reference, alleles;
        final int maxRef, maxAllele;
        // The release tracks ID strings globally, without chromosome or position.
        final Set<String> refPopped = new HashSet<>(), allelePopped = new HashSet<>();
        final List<Site> pending = new ArrayList<>();

        Selection(boolean reference, boolean alleles, int maxRef, int maxAllele) {
            this.reference = reference;
            this.alleles = alleles;
            this.maxRef = maxRef;
            this.maxAllele = maxAllele;
        }

        void observe(Site s) {
            if (reference && s.reference > maxRef) {
                refPopped.add(s.id);
            } else if (alleles && s.longest > maxAllele) {
                // In "both", only survivors of the reference step may pop in the next step.
                // A nested site's parent may occur later. Keep just its metadata until EOF.
                if (reference && s.level > 0) pending.add(s);
                else allelePopped.add(s.id);
            }
        }

        void finish() {
            for (Site s : pending) if (s.kept(refPopped,false)) allelePopped.add(s.id);
            pending.clear();
        }

        boolean retain(Site s) {
            return (!reference || s.kept(refPopped,s.reference > maxRef))
                    && (!alleles || s.kept(allelePopped,s.longest > maxAllele));
        }
    }

    private record Scan(byte[] digest, long written) {}

    private static Scan scan(Path input, Selection selection, BufferedWriter writer) throws IOException {
        MessageDigest digest;
        try { digest = MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
        String name = input.getFileName().toString();
        long written = 0;
        try (InputStream file = Files.newInputStream(input);
             InputStream decoded = name.endsWith(".gz") || name.endsWith(".bgz") ? new GZIPInputStream(file) : file;
             var reader = new BufferedReader(new InputStreamReader(
                     new DigestInputStream(decoded,digest),StandardCharsets.UTF_8.newDecoder()))) {
            int columns = header(reader,writer);
            long row = 0;
            for (String line; (line = reader.readLine()) != null;) {
                row++;
                try {
                    String[] fields = line.split("\t",-1);
                    Site site = parse(fields,columns);
                    if (writer == null) {
                        selection.observe(site);
                    } else if (selection.retain(site)) {
                        for (int i = 0; i < fields.length; i++) {
                            if (i > 0) writer.write('\t');
                            writer.write(fields[i]);
                        }
                        writer.write('\n');
                        written++;
                    }
                } catch (IOException e) {
                    throw new IOException("Graph VCF record "+row+". "+e.getMessage(),e);
                }
            }
        }
        return new Scan(digest.digest(),written);
    }

    private static int header(BufferedReader reader, BufferedWriter writer) throws IOException {
        boolean version = false;
        var declarations = new HashSet<String>();
        while (true) {
            // vcf 0.6.0 preserves the raw ## lines but regenerates the column line with LF.
            StringBuilder raw = new StringBuilder();
            for (int c; (c=reader.read()) != '\n';) {
                if (c == -1) throw new IOException("Missing or truncated #CHROM line");
                raw.append((char)c);
            }
            int n = raw.length();
            String line = raw.substring(0,n > 0 && raw.charAt(n-1) == '\r' ? n-1 : n);
            if (line.indexOf('\r') >= 0 || line.indexOf('\0') >= 0)
                throw new IOException("Invalid VCF header text");
            if (!version) {
                if (!line.matches("##fileformat=VCFv4\\.[0-9]+")) throw new IOException("Expected VCF v4 header");
                version = true;
            } else if (line.startsWith("##")) {
                if (line.indexOf('=') <= 2 || line.startsWith("##fileformat="))
                    throw new IOException("Malformed VCF metadata");
                if (line.startsWith("##INFO=")) {
                    String id = declaration(line);
                    if (!declarations.add(id)) throw new IOException("Repeated INFO declaration for "+id);
                }
            } else {
                if (!declarations.containsAll(List.of("LV","PS")))
                    throw new IOException("Expected vg deconstruct VCF with INFO/LV and INFO/PS declarations");
                if (!line.equals(COLUMNS) && !line.startsWith(COLUMNS+"\tFORMAT\t"))
                    throw new IOException("Invalid graph VCF column header");
                String[] fields = line.split("\t",-1);
                var samples = new HashSet<String>();
                for (int i = 9; i < fields.length; i++)
                    if (fields[i].isBlank() || !samples.add(fields[i]))
                        throw new IOException("Missing or duplicate VCF sample name");
                if (writer != null) writer.write(line+"\n");
                return fields.length;
            }
            if (writer != null) writer.write(raw+"\n");
        }
    }

    // Commas and text such as "ID=LV" inside quoted descriptions are not attributes.
    private static String declaration(String line) throws IOException {
        if (!line.startsWith("##INFO=<") || !line.endsWith(">")) throw new IOException("Malformed INFO header");
        Map<String,String> attributes = new HashMap<>();
        boolean quoted = false;
        int from = "##INFO=<".length();
        for (int i = from; i < line.length(); i++) {
            char c = line.charAt(i);
            if (quoted && c == '\\') { i++; continue; }
            if (c == '"') quoted = !quoted;
            if (!quoted && (c == ',' || i == line.length()-1)) {
                String part = line.substring(from,i);
                int eq = part.indexOf('=');
                if (eq <= 0 || eq == part.length()-1 || attributes.put(part.substring(0,eq),part.substring(eq+1)) != null)
                    throw new IOException("Malformed INFO attributes");
                from = i+1;
            }
        }
        if (quoted || !attributes.keySet().containsAll(List.of("ID","Number","Type","Description")))
            throw new IOException("Incomplete INFO declaration");
        return attributes.get("ID");
    }

    private static Site parse(String[] f, int columns) throws IOException {
        if (f.length != columns || f[0].startsWith("#")) throw new IOException("Unexpected VCF columns");
        for (String s : f) if (s.isEmpty() || s.indexOf('\0') >= 0) throw new IOException("Empty or invalid VCF field");
        if (f[2].equals(".") || f[2].startsWith(",")) throw new IOException("Missing snarl ID");
        if (columns > 8 && (f[8].equals(".") || columns == 10 && f[9].equals(".")))
            throw new IOException("The original writer would omit FORMAT or a sample. Check missing genotypes");
        if (f[7].endsWith(";")) f[7] = f[7].substring(0,f[7].length()-1);
        String level = null, parent = null;
        for (String item : f[7].split(";",-1)) {
            int eq = item.indexOf('=');
            if (item.isEmpty() || eq == 0 || eq == item.length()-1)
                throw new IOException("Malformed INFO field");
            if (item.equals("LV") || item.equals("PS")) throw new IOException("Missing LV or PS value");
            if (item.startsWith("LV=")) {
                if (level != null) throw new IOException("Repeated LV");
                level = first(item.substring(3));
            } else if (item.startsWith("PS=")) {
                if (parent != null) throw new IOException("Repeated PS");
                parent = first(item.substring(3));
            }
        }
        if (level == null || !LEVEL.matcher(level).matches()) throw new IOException("Expected integer INFO/LV");
        if (parent != null && parent.isBlank()) throw new IOException("Empty INFO/PS");
        int lv;
        try {
            lv = Integer.parseInt(level);
            if (!POSITION.matcher(f[1]).matches()) throw new NumberFormatException();
            f[1] = Long.toUnsignedString(Long.parseUnsignedLong(f[1]));
        } catch (NumberFormatException e) {
            throw new IOException("Invalid POS or out-of-range LV",e);
        }
        if (!f[5].equals(".")) f[5] = quality(f[5]);
        // Compare literal allele byte lengths, including anchor bases. SVLEN is unrelated.
        int ref = f[3].getBytes(StandardCharsets.UTF_8).length, longest = ref;
        for (String allele : f[4].split(",",-1)) {
            if (allele.isEmpty()) throw new IOException("Missing ALT allele");
            longest = Math.max(longest,allele.getBytes(StandardCharsets.UTF_8).length);
        }
        return new Site(first(f[2]),parent == null ? "" : parent,lv,ref,longest);
    }

    private static String first(String text) {
        int comma = text.indexOf(',');
        return comma < 0 ? text : text.substring(0,comma);
    }

    private static String quality(String text) throws IOException {
        if (!QUALITY.matcher(text).matches()) throw new IOException("Invalid QUAL");
        double value = Double.parseDouble(text);
        if (!Double.isFinite(value)) throw new IOException("Nonfinite QUAL");
        if (Math.abs(value - Math.rint(value)) < 1e-8)
            return new BigDecimal(value).setScale(1,RoundingMode.HALF_EVEN).toPlainString();
        return BigDecimal.valueOf(value).stripTrailingZeros().toPlainString();
    }
}
