/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;
import java.util.zip.Deflater;
import java.util.zip.GZIPOutputStream;

import static java.nio.file.StandardOpenOption.CREATE_NEW;

/** Strict paired-end inputs for the archived ChIP_Zwart mapping and peak-calling rules. */
final class ChipZwartSamples {
    private ChipZwartSamples() {}

    record Pair(String target, String input, String mode) {}
    record Prepared(List<Pair> pairs, List<String> samples, long readPairs) {}

    private static final String HEADER = "target_id\tinput_id\tmode\ttarget_r1\ttarget_r2\tinput_r1\tinput_r2";
    private static final int BUFFER = 65536;

    private record Source(Path file, BasicFileAttributes before) {
        static Source resolve(Path base, String value) throws IOException {
            Path file;
            try {
                file = base.resolve(value).toRealPath();
            } catch (InvalidPathException e) {
                throw new IOException("Invalid FASTQ path", e);
            }
            var before = Files.readAttributes(file, BasicFileAttributes.class);
            if (!before.isRegularFile() || !Files.isReadable(file))
                throw new IOException("Supply a readable regular FASTQ file: " + file);
            return new Source(file, before);
        }

        void check() throws IOException {
            var now = Files.readAttributes(file, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
            if (!now.isRegularFile() || before.size() != now.size()
                    || !before.lastModifiedTime().equals(now.lastModifiedTime())
                    || !Objects.equals(before.fileKey(), now.fileKey()))
                throw new IOException("FASTQ changed during staging: " + file);
        }
    }

    private record Sample(String id, String alias, String role, Source r1, Source r2) {}

    private static final class Sheet {
        final List<Pair> pairs = new ArrayList<>();
        final Map<String, Sample> samples = new LinkedHashMap<>();
        final Map<Object, String> owners = new HashMap<>();
        int controls;

        void claim(Source read, String id) throws IOException {
            Object key = read.before.fileKey();
            if (key == null) {
                for (Object candidate : owners.keySet()) {
                    if (candidate instanceof Path path && Files.isSameFile(path, read.file)) {
                        key = path;
                        break;
                    }
                }
            }
            String owner = owners.putIfAbsent(key == null ? read.file : key, id);
            if (owner != null) throw new IOException("Reused FASTQ for " + owner + " and " + id
                    + ". For a shared input use the same input ID and both original mate files");
        }

        String add(String id, boolean target, Source a, Source b) throws IOException {
            Sample old = samples.get(id);
            if (old != null) {
                if (target || !old.role.equals("input"))
                    throw new IOException("Duplicate target or overlapping target/input ID: " + id);
                if (!Files.isSameFile(old.r1.file, a.file) || !Files.isSameFile(old.r2.file, b.file))
                    throw new IOException("Conflicting mate paths for shared input " + id);
                return old.alias;
            }
            claim(a, id);
            claim(b, id);
            // The upstream workflow greps the whole table for each target without anchoring.
            int index = target ? pairs.size() + 1 : ++controls;
            if (index > 999999) throw new IOException("Too many samples for six-digit aliases");
            String alias = String.format(Locale.ROOT, target ? "T%06d" : "I%06d", index);
            samples.put(id, new Sample(id, alias, target ? "target" : "input", a, b));
            return alias;
        }

        Sheet(Path path) throws IOException {
            Path base = path.toAbsolutePath().getParent();
            try (var reader = Files.newBufferedReader(path)) {
                if (!HEADER.equals(reader.readLine()))
                    throw new IOException("Expected tab-separated header: " + HEADER);
                String line;
                while ((line = reader.readLine()) != null) {
                    int row = pairs.size() + 2;
                    String[] v = line.split("\t", -1);
                    if (v.length != 7) throw new IOException("Expected seven TSV fields on line " + row);
                    for (String value : v)
                        if (value.isBlank() || !value.equals(value.strip())
                                || value.chars().anyMatch(Character::isISOControl))
                            throw new IOException("Blank field, padding or control character on line " + row);
                    if (!v[2].equals("narrow") && !v[2].equals("broad"))
                        throw new IOException("Use narrow or broad on line " + row);
                    String t = add(v[0], true, Source.resolve(base, v[3]), Source.resolve(base, v[4]));
                    String i = add(v[1], false, Source.resolve(base, v[5]), Source.resolve(base, v[6]));
                    pairs.add(new Pair(t, i, v[2]));
                }
            }
            if (pairs.isEmpty()) throw new IOException("Supply at least one target and its matched input");
        }
    }

    static Prepared prepare(Path samples, String umi, Path stage, List<String> warnings) throws IOException {
        if (!"absent".equals(umi) && !"present".equals(umi) && !"ena".equals(umi))
            throw new IOException("Specify UMI handling explicitly as absent, present or ena");
        var sheet = new Sheet(samples);
        if (umi.equals("ena"))
            warnings.add("WARNING. Restoring original paired Illumina names from the second ENA header token. "
                    + "Verify that the terminal DNA suffix is the experimental UMI before using the results.");
        for (String name : List.of("reads", "pairs.tsv", "id-map.tsv"))
            if (Files.exists(stage.resolve(name), LinkOption.NOFOLLOW_LINKS))
                throw new FileAlreadyExistsException(stage.resolve(name).toString());

        Path scratch = Files.createTempDirectory(stage, ".samples-");
        var aliases = new ArrayList<String>();
        long total = 0;
        boolean wrapped = false;
        try {
            Path reads = Files.createDirectory(scratch.resolve("reads"));
            try (var map = Files.newBufferedWriter(scratch.resolve("id-map.tsv"), CREATE_NEW)) {
                map.write("original_id\talias\trole\tread_pairs\tr1_sha256\tr2_sha256\n");
                for (Sample sample : sheet.samples.values()) {
                    aliases.add(sample.alias);
                    long n = 0;
                    try (var a = new Fastq(sample.r1, reads.resolve(sample.alias + "_R1.fastq.gz"), 1, umi);
                         var b = new Fastq(sample.r2, reads.resolve(sample.alias + "_R2.fastq.gz"), 2, umi)) {
                        for (;;) {
                            boolean more = a.next();
                            if (more != b.next()) throw new IOException("Unequal mate counts");
                            if (!more) break;
                            if (!a.matches(b)) throw new IOException("Paired FASTQ names or mate designations differ");
                            n++;
                        }
                        if (n == 0) throw new IOException("Empty FASTQ pair");
                        wrapped |= a.wrapperSeen || b.wrapperSeen;
                        map.write(String.join("\t", sample.id, sample.alias, sample.role,
                                Long.toString(n), a.hash(), b.hash()) + "\n");
                    } catch (NoSuchFileException | AccessDeniedException unavailable) {
                        throw unavailable;
                    } catch (IOException ex) {
                        throw new IOException("Sample " + sample.id + ", read pair " + (n + 1)
                                + ": " + ex.getMessage(), ex);
                    }
                    total = Math.addExact(total, n);
                }
            }
            if (wrapped)
                warnings.add("WARNING. ENA/SRA run.spot names detected with --umi absent. BWA sees only the first token. "
                        + "Any Illumina coordinates or UMIs in the second token are ignored. Verify the naming and "
                        + "optical duplicate assumptions. Use --umi ena only for confirmed paired Illumina UMI names.");
            try (var pairs = Files.newBufferedWriter(scratch.resolve("pairs.tsv"), CREATE_NEW)) {
                pairs.write("target_id\tinput_id\tbroad\n");
                for (Pair pair : sheet.pairs)
                    pairs.write(pair.target + "\t" + pair.input + "\t" + (pair.mode.equals("broad") ? "TRUE" : "FALSE") + "\n");
            }
            for (Sample sample : sheet.samples.values()) {
                sample.r1.check();
                sample.r2.check();
            }
            for (String name : List.of("reads", "id-map.tsv", "pairs.tsv"))
                Files.move(scratch.resolve(name), stage.resolve(name));
            return new Prepared(List.copyOf(sheet.pairs), List.copyOf(aliases), total);
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    /** One pass over compressed bytes. Reuse byte buffers instead of allocating strings per read. */
    private static final class Fastq implements Closeable {
        private final int mate;
        private final boolean withUmi, ena;
        private final MessageDigest digest;
        private final RepeatGzip input;
        private final OutputStream restored;
        private final byte[] buffer = new byte[BUFFER];
        private int cursor, limit;
        private byte[] row = new byte[256], header = new byte[256];
        private int length, headerLength, firstEnd, firstIdEnd, nameStart, nameEnd, idEnd;
        private boolean casava, wrapperSeen;

        Fastq(Source source, Path dest, int mate, String umi) throws IOException {
            this.mate = mate;
            withUmi = !umi.equals("absent");
            ena = umi.equals("ena");
            try {
                digest = MessageDigest.getInstance("SHA-256");
            } catch (NoSuchAlgorithmException e) {
                throw new AssertionError(e);
            }
            // Validate the same private copy the workflow will consume.
            // Source FASTQs may otherwise change after the header check but before BWA starts.
            if (!ena) Files.copy(source.file, dest);
            var raw = new BufferedInputStream(Files.newInputStream(ena ? source.file : dest), BUFFER);
            input = new RepeatGzip(new DigestInputStream(raw, digest), () -> {});
            try {
                restored = ena ? new BufferedOutputStream(new FastGzip(dest), BUFFER) : null;
            } catch (IOException | RuntimeException ex) {
                input.close();
                throw ex;
            }
        }

        private static final class FastGzip extends GZIPOutputStream {
            FastGzip(Path dest) throws IOException {
                super(Files.newOutputStream(dest, CREATE_NEW), BUFFER);
                def.setLevel(Deflater.BEST_SPEED);
            }
        }

        @Override public void close() throws IOException {
            try (input) {
                if (restored != null) restored.close();
            }
        }

        String hash() {
            return HexFormat.of().formatHex(digest.digest());
        }

        boolean matches(Fastq other) {
            return casava == other.casava
                    && firstEnd - firstIdEnd == other.firstEnd - other.firstIdEnd
                    && Arrays.equals(header, 1, firstIdEnd, other.header, 1, other.firstIdEnd)
                    && (!ena || Arrays.equals(header, nameStart, idEnd, other.header, other.nameStart, other.idEnd));
        }

        boolean next() throws IOException {
            if (!line()) return false;
            if (length < 2 || row[0] != '@') throw new IOException("Expected FASTQ header starting with @");
            byte[] swap = header;
            header = row;
            row = swap;
            headerLength = length;
            parseHeader();
            if (ena) writeName('@');

            if (!line() || length == 0) throw new IOException("Missing FASTQ sequence");
            int bases = length;
            for (int i = 0; i < bases; i++)
                if ("ACGTRYKMSWBDHVNacgtrykmswbdhvn".indexOf(row[i]) < 0)
                    throw new IOException("Invalid FASTQ DNA base at position " + (i + 1));
            if (ena) writeLine();

            if (!line() || length == 0 || row[0] != '+') throw new IOException("Expected FASTQ + separator");
            if (length != 1 && !Arrays.equals(row, 1, length, header, 1, firstEnd)
                    && !Arrays.equals(row, 1, length, header, 1, headerLength))
                throw new IOException("Repeated FASTQ identifier after + differs from header");
            if (ena) {
                if (length == 1) writeLine();
                else writeName('+');
            }
            if (!line() || length != bases) throw new IOException("FASTQ quality length differs from sequence length");
            for (int i = 0; i < length; i++)
                if (row[i] < 33 || row[i] > 126)
                    throw new IOException("Invalid FASTQ quality at position " + (i + 1));
            if (ena) writeLine();
            return true;
        }

        private void writeName(int marker) throws IOException {
            restored.write(marker);
            restored.write(header, nameStart, nameEnd - nameStart);
            restored.write('\n');
        }

        private void writeLine() throws IOException {
            restored.write(row, 0, length);
            restored.write('\n');
        }

        private void parseHeader() throws IOException {
            firstEnd = 1;
            while (firstEnd < headerLength && header[firstEnd] > ' ') firstEnd++;
            for (int i = 1; i < headerLength; i++)
                if ((header[i] < ' ' && header[i] != '\t') || header[i] > 126)
                    throw new IOException("Nonprintable FASTQ header");
            firstIdEnd = identifierEnd(1, firstEnd, false);
            if (!withUmi && !wrapperSeen) wrapperSeen = accession();
            int second = firstEnd;
            while (second < headerLength && header[second] <= ' ') second++;
            casava = !ena && second + 1 < headerLength && header[second + 1] == ':'
                    && (header[second] == '1' || header[second] == '2');
            if (casava && header[second] != '0' + mate)
                throw new IOException("Wrong Illumina CASAVA mate, expected R" + mate);
            if (ena) {
                if (!accession() || second == headerLength)
                    throw new IOException("Expected an ENA run.spot and original paired Illumina identifier");
                nameStart = second;
                nameEnd = headerLength;
                idEnd = identifierEnd(nameStart, nameEnd, true);
            } else {
                nameStart = 1;
                nameEnd = firstEnd;
                idEnd = firstIdEnd;
            }
            // ChIP_Zwart 0.1.2 scans the BWA query name backwards until it finds a colon.
            // A missing colon can leave the original mawk loop running indefinitely.
            if (withUmi) {
                int colon = idEnd - 1;
                while (colon >= nameStart && "ACGTN".indexOf(header[colon]) >= 0) colon--;
                if (colon <= nameStart || colon == idEnd - 1 || header[colon] != ':')
                    throw new IOException("Require an explicit terminal :UMI of ACGTN before the optional mate suffix");
                if (ena && !illuminaCoordinates(colon))
                    throw new IOException("Expected ENA second token instrument:run:flowcell:lane:tile:x:y:UMI/1 or /2 "
                            + "with decimal run, lane, tile, x and y");
            }
        }

        // A CASAVA comment or sample barcode ending in DNA is not an Illumina read name.
        private boolean illuminaCoordinates(int umiSeparator) {
            int field = 0, start = nameStart;
            for (int i = nameStart; i <= umiSeparator; i++) {
                int c = header[i];
                if (c == ':') {
                    if (i == start) return false;
                    field++;
                    start = i + 1;
                } else if (c == '/' || (field != 0 && field != 2 && (c < '0' || c > '9'))) {
                    return false;
                }
            }
            return field == 7;
        }

        private int identifierEnd(int start, int end, boolean pairedSuffix) throws IOException {
            if (end - start >= 2 && header[end - 2] == '/') {
                if (header[end - 1] != '0' + mate) throw new IOException("Wrong mate suffix, expected /" + mate);
                end -= 2;
            } else if (pairedSuffix) throw new IOException("Require paired ENA Illumina names ending /1 and /2");
            if (start >= end || end - start > 254) throw new IOException("Empty or overlong FASTQ identifier");
            for (int i = start; i < end; i++)
                if (header[i] <= ' ' || header[i] == '@')
                    throw new IOException("Invalid FASTQ identifier. Check the read-name tokens");
            return end;
        }

        private boolean accession() {
            if (firstIdEnd < 7 || "SED".indexOf(header[1]) < 0 || header[2] != 'R' || header[3] != 'R') return false;
            int i = 4;
            while (i < firstIdEnd && header[i] >= '0' && header[i] <= '9') i++;
            if (i == 4 || i >= firstIdEnd || header[i++] != '.' || i == firstIdEnd) return false;
            while (i < firstIdEnd) {
                if (header[i] < '0' || header[i] > '9') return false;
                i++;
            }
            return true;
        }

        private boolean line() throws IOException {
            length = 0;
            for (;;) {
                if (cursor >= limit) {
                    if (Thread.currentThread().isInterrupted()) throw new InterruptedIOException("Interrupted FASTQ staging");
                    limit = input.read(buffer);
                    cursor = 0;
                    if (limit < 0) return length != 0;
                }
                int start = cursor;
                while (cursor < limit && buffer[cursor] != '\n') cursor++;
                int bytes = cursor - start;
                if (length + bytes > 1_048_576) throw new IOException("ChIP-seq FASTQ line exceeds 1 MiB");
                if (length + bytes > row.length)
                    row = Arrays.copyOf(row, Math.max(length + bytes, row.length * 2));
                System.arraycopy(buffer, start, row, length, bytes);
                length += bytes;
                if (cursor < limit) {
                    cursor++;
                    if (length > 0 && row[length - 1] == '\r') length--;
                    return true;
                }
            }
        }
    }
}
