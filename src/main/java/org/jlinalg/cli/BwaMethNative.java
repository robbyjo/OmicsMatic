/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.sequence.FastqIO;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

final class BwaMethNative {
    private BwaMethNative() {}
    static final String HELP = """
        bwa-meth prepare-reference --reference FASTA[.gz] --out NEW
            Write reference.fa.bwameth.c2t in BWA-meth 0.2.2 format for subsequent indexing.
        bwa-meth convert-reads --read1 READS[.gz] [--read2 MATES[.gz] | --interleaved true] --out NEW
            Write converted.fastq with original sequence tags; single-end input is converted C-to-T.
        """;
    static boolean supports(String operation) {
        return operation.equals("prepare-reference") || operation.equals("convert-reads");
    }
    static int run(String[] args, PrintStream out, PrintStream err) {
        String operation = args[0];
        boolean reference = operation.equals("prepare-reference");
        Set<String> keys = reference ? Set.of("reference", "out") : Set.of("read1", "read2", "interleaved", "out");
        int[] exit = {0};
        List<String> warnings = new ArrayList<>();
        try {
            Map<String,String> opts = options(Arrays.copyOfRange(args, 1, args.length), keys);
            externalTransaction(opts, "bwa-meth " + operation, (directory, manifest) -> {
                manifest.put("scientific_source", "brentp/bwa-meth v0.2.2 eb91baf0ebccf7a5b1ef17b6aae3c560a5776829");
                Path product = directory.resolve(reference ? "reference.fa.bwameth.c2t" : "converted.fastq");
                try {
                    Map<String,String> hashes = new LinkedHashMap<>();
                    for (String key : reference ? List.of("reference") : List.of("read1", "read2")) {
                        if (opts.containsKey(key)) hashes.put(key, hash(Path.of(opts.get(key))));
                    }
                    manifest.put("input_sha256", hashes);
                    if (reference) reference(Path.of(required(opts, "reference")), product, manifest);
                    else reads(opts, product, manifest, warnings);
                } catch (NoSuchFileException failure) {
                    exit[0] = 3;
                    warnings.add("SKIP3. Missing input " + failure.getFile() + ". Restore it and rerun in a new output directory.");
                } catch (IOException | IllegalArgumentException failure) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Correct the input and rerun in a new output directory.");
                }
                if (exit[0] != 0) Files.deleteIfExists(product);
                String status = switch (exit[0]) {
                    case 2 -> "failed";
                    case 3 -> "skipped";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                Files.writeString(directory.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(directory.resolve("WARNINGS.md"),
                        "# BWA-meth " + status + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (exit[0] == 0) out.println("Wrote " + operation + " to " + opts.get("out"));
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See bwa-meth --help.");
            return 2;
        }
        return exit[0];
    }

    private static void reference(Path source, Path product, Map<String,Object> manifest) throws IOException {
        Set<String> names = new HashSet<>();
        long total = 0;
        Path spool = Files.createTempFile(product.getParent(), "forward-", ".tmp");
        try (BufferedReader in = textReader(source); BufferedWriter out = Files.newBufferedWriter(product)) {
            FastaInput fasta = new FastaInput(in);
            int next;
            do { next = fasta.next(); } while (next == '\r' || next == '\n');
            if (next != '>' && next != -1) throw new IOException("Expected a FASTA header beginning with >");
            while (next == '>') {
                StringBuilder header = new StringBuilder();
                while ((next = fasta.next()) != -1 && next != '\n' && next != '\r') header.append((char)next);
                String description = header.toString().strip();
                String name = description.split("\\s+", 2)[0];
                if (name.isEmpty() || !names.add(name)) throw new IOException("Empty or duplicate FASTA contig ID " + name);
                out.write(">r" + description + "\n");
                long contigBases = 0;
                try (BufferedWriter forward = Files.newBufferedWriter(spool)) {
                    // Each strand is emitted in original coordinates, with 100 reference bases per line.
                    char[] reverseLine = new char[100], forwardLine = new char[100];
                    int column = 0;
                    boolean startOfLine = true, trailingSpace = false;
                    while ((next = fasta.next()) != -1) {
                        if (next == '>' && startOfLine) break;
                        if (next == '\n' || next == '\r') {
                            startOfLine = true;
                            trailingSpace = false;
                            continue;
                        }
                        if (next == ' ' || next == '\t') {
                            if (!startOfLine) trailingSpace = true;
                            continue;
                        }
                        if (trailingSpace || next < 33 || next > 126 || next == '>') {
                            throw new IOException("Invalid embedded whitespace or sequence character on contig " + name);
                        }
                        startOfLine = false;
                        char base = Character.toUpperCase((char)next);
                        reverseLine[column] = base == 'G' ? 'A' : base;
                        forwardLine[column++] = base == 'C' ? 'T' : base;
                        contigBases++;
                        if (column == 100) {
                            out.write(reverseLine); out.write('\n');
                            forward.write(forwardLine); forward.write('\n');
                            column = 0;
                        }
                    }
                    if (contigBases == 0) throw new IOException("No reference bases on contig " + name);
                    if (column != 0) {
                        out.write(reverseLine, 0, column); out.write('\n');
                        forward.write(forwardLine, 0, column); forward.write('\n');
                    }
                }
                out.write(">f" + description + "\n");
                try (Reader forward = Files.newBufferedReader(spool, StandardCharsets.UTF_8)) {
                    forward.transferTo(out);
                }
                total += contigBases;
            }
        } finally {
            Files.deleteIfExists(spool);
        }
        if (names.isEmpty()) throw new IOException("Reference contains no FASTA contigs");
        manifest.put("reference_contigs", names.size());
        manifest.put("reference_bases", total);
    }

    /** Bounded memory even when a chromosome is supplied as one unwrapped line. */
    private static final class FastaInput {
        private final Reader input;
        private final char[] block = new char[65536];
        private int at, length;
        FastaInput(Reader input) { this.input = input; }
        int next() throws IOException {
            if (length < 0) return -1;
            if (at == length) {
                length = input.read(block);
                if (length == -1) return -1;
                at = 0;
            }
            return block[at++];
        }
    }

    private static void reads(Map<String,String> opts, Path product, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        Path r1 = Path.of(required(opts, "read1"));
        Path r2 = opts.containsKey("read2") ? Path.of(required(opts, "read2")) : null;
        boolean interleaved = bool(opts, "interleaved", false);
        if (r2 != null && (interleaved || Files.isSameFile(r1, r2))) {
            throw new IOException("Use two distinct FASTQ mate files or one interleaved file");
        }
        long templates = 0, shortReads = 0;
        try (FastqIO.Reader first = new FastqIO.Reader(r1);
             FastqIO.Reader second = r2 == null ? null : new FastqIO.Reader(r2);
             BufferedWriter out = Files.newBufferedWriter(product)) {
            FastqIO.Reader mate = interleaved ? first : second;
            FastqIO.Read a;
            while ((a = first.next()) != null) {
                templates++;
                String name = readName(a);
                shortReads += convertRead(out, a, name, false);
                if (mate != null) {
                    FastqIO.Read b = mate.next();
                    if (b == null || !name.equals(readName(b))) {
                        throw new IOException("Missing or mismatched mate at pair " + templates);
                    }
                    checkMate(a, 1, templates);
                    checkMate(b, 2, templates);
                    shortReads += convertRead(out, b, name, true);
                }
            }
            if (second != null && second.next() != null) throw new IOException("Read 2 has extra FASTQ records");
        }
        if (templates == 0) throw new IOException("FASTQ contains no reads");
        boolean paired = interleaved || r2 != null;
        if (shortReads > 50) warnings.add("BWA-meth was designed for long reads. " + shortReads
                + " reads are shorter than 80 bases. Check alignment quality for this library.");
        manifest.put("layout", interleaved ? "interleaved" : paired ? "paired" : "single");
        manifest.put("templates", templates);
        manifest.put("reads", paired ? 2 * templates : templates);
        manifest.put("reads_shorter_than_80_bases", shortReads);
    }
    private static String token(FastqIO.Read read) throws IOException {
        String header = read.header();
        int space = header.indexOf(' ');
        String token = space < 0 ? header : header.substring(0, space);
        if (token.indexOf('\t') >= 0) throw new IOException("Tab in FASTQ read name conflicts with alignment tags");
        return token;
    }
    private static String readName(FastqIO.Read read) throws IOException {
        String name = token(read);
        if (name.endsWith("_R1") || name.endsWith("_R2")) name = name.substring(0, name.length() - 3);
        else if (name.endsWith("/1") || name.endsWith("/2")) name = name.substring(0, name.length() - 2);
        if (name.length() == 1) throw new IOException("Empty read name after removing mate suffix");
        return name;
    }
    private static void checkMate(FastqIO.Read read, int mate, long pair) throws IOException {
        String name = token(read);
        int other = 3 - mate;
        if (name.endsWith("/" + other) || name.endsWith("_R" + other)
                || read.header().startsWith(name + " " + other + ":")) {
            throw new IOException("Unexpected mate orientation at FASTQ pair " + pair);
        }
    }
    private static int convertRead(BufferedWriter out, FastqIO.Read read, String name, boolean second) throws IOException {
        String seq = read.sequence().toUpperCase(Locale.ROOT);
        if (seq.isEmpty()) throw new IOException("Empty FASTQ sequence for " + name);
        out.write(name);
        out.write(" YS:Z:");
        out.write(seq);
        out.write(second ? "\tYC:Z:GA\n" : "\tYC:Z:CT\n");
        out.write(second ? seq.replace('G', 'A') : seq.replace('C', 'T'));
        out.write("\n+\n");
        out.write(read.quality());
        out.write('\n');
        return seq.length() < 80 ? 1 : 0;
    }
}
