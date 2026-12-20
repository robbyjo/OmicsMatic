/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** HECA Endometriosis_fGWAS2_prepare_summary.ipynb through its corrected TSV export. */
final class HecaGwas {
    private HecaGwas() {}

    private static final String NOTEBOOK = "acfa5861d5da426127bc3bec651f35a24bfd0dfa93ff93881706d59680a0990b";
    private static final String OUTPUT = "GCST90205183_buildGRCh38_corrected.tsv";
    // Despite the preceding notebook comment, to_csv(index=False) does write a header.
    static final String HEADER = "hm_chrom\thm_pos\thm_pos\thm_other_allele\thm_effect_allele\thm_beta\tstandard_error\n";
    private static final Pattern SPACES = Pattern.compile(" +");
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final int MAX_PAYLOAD = 1 << 20;
    private static final int FAN_IN = 32;

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        if (!"GRCh38".equals(options.get("build")))
            throw new IOException("Declare --build GRCh38 for the HECA summary statistics. No liftover is performed");
        int chunk = FollowupSupport.integer(options, "chunk-rows", 200_000, 1, 500_000);
        Path source = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (Files.isSymbolicLink(source) || Files.isSymbolicLink(dir) || !Files.isDirectory(dir))
            throw new IOException("Supply a regular summary file and a private output directory without symbolic links");
        Impute5Original.Pin input = Impute5Original.Pin.read(source);
        Path result = dir.resolve(OUTPUT);
        long read = 0, excluded = 0;
        long duplicates;
        try (Sorter sorter = new Sorter(dir, chunk)) {
            try (BufferedReader in = VisiumInputs.reader(source)) {
                Layout layout = Layout.read(in.readLine());
                for (String line; (line = in.readLine()) != null; ) {
                    if (line.isBlank()) continue;
                    read++;
                    Row row = layout.parse(line, read);
                    if (row == null) excluded++;
                    else sorter.add(row);
                }
            }
            if (read == excluded)
                throw new IOException("No retained GWAS rows. Check the chromosome column and GRCh38 input");
            input.check();
            if (!input.sha256().equals(FollowupSupport.hash(source)))
                throw new IOException("GWAS input changed while reading. Restore an immutable copy and retry");
            duplicates = sorter.finish(result, read - excluded);
            input.check();
        }
        manifest.put("build", "GRCh38");
        manifest.put("input_sha256", input.sha256());
        manifest.put("input_bytes", input.initial().size());
        manifest.put("notebook_sha256", NOTEBOOK);
        manifest.put("input_rows", read);
        manifest.put("excluded_underscore", excluded);
        manifest.put("output_rows", read - excluded);
        manifest.put("duplicate_positions", duplicates);
        manifest.put("chunk_rows", chunk);
        manifest.put("corrected_sha256", FollowupSupport.hash(result));
        if (excluded > 0)
            warnings.add("HECA excluded " + excluded + " rows with '_' in chromosome. Review the source contigs before using the corrected table.");
        if (duplicates > 0)
            warnings.add("Retained " + duplicates + " additional rows at repeated coordinates in input order. Use both alleles when identifying variants.");
    }

    private static String[] fields(String line) {
        // Match the notebook's sed step exactly. Do not collapse adjacent tabs.
        return (line.indexOf(' ') < 0 ? line : SPACES.matcher(line).replaceAll("\t")).split("\t", -1);
    }

    private record Layout(int width, int chrom, int pos, int other, int effect, int beta, int se) {
        static Layout read(String header) throws IOException {
            if (header == null) throw new IOException("Missing HECA GWAS header");
            List<String> names = Arrays.asList(fields(header));
            if (names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size() != names.size())
                throw new IOException("Use unique, nonempty GWAS column names");
            for (String name : List.of("chromosome", "base_pair_location", "other_allele", "effect_allele",
                    "beta", "standard_error", "effect_allele_frequency", "p_value"))
                if (!names.contains(name)) throw new IOException("Missing GWAS column " + name);
            return new Layout(names.size(), names.indexOf("chromosome"), names.indexOf("base_pair_location"),
                    names.indexOf("other_allele"), names.indexOf("effect_allele"),
                    names.indexOf("beta"), names.indexOf("standard_error"));
        }

        Row parse(String line, long number) throws IOException {
            String[] f = fields(line);
            if (f.length != width) throw invalid(number, "inconsistent column count after ASCII space conversion");
            if (f[chrom].indexOf('_') >= 0) return null;
            int chromosome = positive(f[chrom], "chromosome", number);
            int position = positive(f[pos], "base_pair_location", number);
            allele(f[other], "other_allele", number);
            allele(f[effect], "effect_allele", number);
            decimal(f[beta], "beta", number);
            if (!(decimal(f[se], "standard_error", number) > 0))
                throw invalid(number, "expected positive standard_error");
            // Avoid a binary float round trip. Preserve the source precision and allele direction.
            byte[] payload = (chromosome + "\t" + position + "\t" + position + "\t" + f[other]
                    + "\t" + f[effect] + "\t" + f[beta] + "\t" + f[se] + "\n").getBytes(StandardCharsets.UTF_8);
            if (payload.length > MAX_PAYLOAD) throw invalid(number, "corrected record exceeds 1 MiB");
            return new Row(((long) chromosome << 32) | position, number, payload);
        }
    }

    private static IOException invalid(long number, String message) {
        return new IOException("HECA GWAS data row " + number + " has " + message);
    }

    private static int positive(String text, String field, long row) throws IOException {
        try {
            int value = Integer.parseInt(text);
            if (value > 0) return value;
        } catch (NumberFormatException ignored) { }
        throw invalid(row, "invalid " + field + ". Supply a positive integer");
    }

    private static void allele(String text, String field, long row) throws IOException {
        if (text.isEmpty() || text.equals(".") || text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("NaN"))
            throw invalid(row, "missing " + field);
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (Character.isISOControl(c) || Character.isWhitespace(c) || c == '"')
                throw invalid(row, "invalid " + field);
        }
    }

    private static double decimal(String text, String field, long row) throws IOException {
        if (DECIMAL.matcher(text).matches()) {
            try {
                double x = Double.parseDouble(text);
                if (Double.isFinite(x) && (x != 0 || new BigDecimal(text).signum() == 0)) return x;
            } catch (NumberFormatException ignored) { }
        }
        throw invalid(row, "missing or invalid " + field + ". Supply a finite decimal");
    }

    private record Row(long coordinate, long source, byte[] payload) {
        void write(DataOutputStream out) throws IOException {
            out.writeLong(coordinate);
            out.writeLong(source);
            out.writeInt(payload.length);
            out.write(payload);
        }
    }
    private static final Comparator<Row> ORDER = Comparator.comparingLong(Row::coordinate).thenComparingLong(Row::source);
    private record Run(Path path, long rows) {}

    /** Each level retains at most FAN_IN - 1 runs, even with --chunk-rows 1. */
    private static final class Sorter implements AutoCloseable {
        private final Path dir;
        private final int chunk;
        private final List<Row> pending = new ArrayList<>();
        private final List<List<Run>> levels = new ArrayList<>();
        private final Set<Path> scratch = new HashSet<>();
        private long payloadBytes;

        Sorter(Path dir, int chunk) {
            this.dir = dir;
            this.chunk = chunk;
        }

        void add(Row row) throws IOException {
            pending.add(row);
            payloadBytes += row.payload.length;
            if (pending.size() == chunk || payloadBytes >= (32L << 20)) spill();
        }

        private Path temporary() throws IOException {
            Path file = Files.createTempFile(dir, ".heca-", ".run");
            scratch.add(file);
            return file;
        }

        private void spill() throws IOException {
            pending.sort(ORDER);
            Path path = temporary();
            try (DataOutputStream out = binary(path)) {
                for (Row row : pending) row.write(out);
            }
            Run run = new Run(path, pending.size());
            pending.clear();
            payloadBytes = 0;
            for (int i = 0; ; i++) {
                if (levels.size() == i) levels.add(new ArrayList<>());
                List<Run> level = levels.get(i);
                level.add(run);
                if (level.size() < FAN_IN) return;
                run = merge(level);
                level.clear();
            }
        }

        private static DataOutputStream binary(Path path) throws IOException {
            return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path,
                    StandardOpenOption.WRITE, LinkOption.NOFOLLOW_LINKS), 65536));
        }

        private Run merge(List<Run> runs) throws IOException {
            Path path = temporary();
            long count = 0;
            try (DataOutputStream out = binary(path); Merge sources = new Merge()) {
                sources.open(runs);
                for (Row row; (row = sources.next()) != null; ) {
                    row.write(out);
                    count++;
                }
            }
            for (Run run : runs) {
                Files.delete(run.path);
                scratch.remove(run.path);
            }
            return new Run(path, count);
        }

        long finish(Path result, long expected) throws IOException {
            if (!pending.isEmpty()) spill();
            List<Run> runs = new ArrayList<>();
            for (List<Run> level : levels) {
                if (runs.size() + level.size() > FAN_IN) runs = new ArrayList<>(List.of(merge(runs)));
                runs.addAll(level);
            }
            long previous = -1, seen = 0, duplicates = 0;
            try (Merge sources = new Merge(); OutputStream out = new BufferedOutputStream(
                    Files.newOutputStream(result, StandardOpenOption.CREATE_NEW), 65536)) {
                sources.open(runs);
                out.write(HEADER.getBytes(StandardCharsets.UTF_8));
                for (Row row; (row = sources.next()) != null; ) {
                    if (row.coordinate == previous) duplicates++;
                    previous = row.coordinate;
                    out.write(row.payload);
                    seen++;
                }
            }
            if (seen != expected) throw new IOException("GWAS sort row count differs from the retained population");
            return duplicates;
        }

        @Override public void close() throws IOException {
            IOException errors = null;
            for (Path file : scratch) {
                try { Files.deleteIfExists(file); }
                catch (IOException ex) {
                    if (errors == null) errors = ex;
                    else errors.addSuppressed(ex);
                }
            }
            if (errors != null) throw errors;
        }
    }

    private static final class Cursor implements Closeable {
        private final DataInputStream in;
        private long remaining;
        private Row row;

        Cursor(Run run) throws IOException {
            in = new DataInputStream(new BufferedInputStream(Files.newInputStream(run.path,
                    LinkOption.NOFOLLOW_LINKS), 65536));
            remaining = run.rows;
        }

        boolean advance() throws IOException {
            if (remaining == 0) {
                if (in.read() != -1) throw new IOException("Unexpected trailing bytes in a GWAS sort run");
                return false;
            }
            long coordinate = in.readLong(), source = in.readLong();
            int n = in.readInt();
            if (n < 1 || n > MAX_PAYLOAD) throw new IOException("Invalid HECA sort record size");
            byte[] payload = new byte[n];
            in.readFully(payload);
            row = new Row(coordinate, source, payload);
            remaining--;
            return true;
        }

        @Override public void close() throws IOException { in.close(); }
    }

    private static final class Merge implements AutoCloseable {
        private final List<Cursor> inputs = new ArrayList<>();
        private final PriorityQueue<Cursor> queue = new PriorityQueue<>(Comparator.comparing(c -> c.row, ORDER));

        void open(List<Run> runs) throws IOException {
            for (Run run : runs) {
                Cursor c = new Cursor(run);
                inputs.add(c);
                if (c.advance()) queue.add(c);
            }
        }

        Row next() throws IOException {
            if (queue.isEmpty()) return null;
            Cursor cursor = queue.remove();
            Row row = cursor.row;
            if (cursor.advance()) queue.add(cursor);
            return row;
        }

        @Override public void close() throws IOException {
            IOException errors = null;
            for (Cursor cursor : inputs) {
                try { cursor.close(); }
                catch (IOException ex) {
                    if (errors == null) errors = ex;
                    else errors.addSuppressed(ex);
                }
            }
            if (errors != null) throw errors;
        }
    }
}
